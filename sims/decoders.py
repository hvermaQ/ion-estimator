"""Decoders beyond plain matching.

`OrderedMatching` decodes two patches joined by transversal CNOTs with two matching passes.

Why plain matching fails here: a CNOT copies X errors from the control patch A to the target B (and Z
errors from B to A), so one fault can fire checks in both patches: more than the two a matching graph
allows per fault. But the copying goes one way. For X errors (the ones that flip a Z-basis logical
value), nothing done to B ever reaches A's checks, so:

    pass 1   decode A alone, on its own checks: an ordinary matching problem
    then     every fault chosen in pass 1 that was copied to B is removed from B's checks
    pass 2   decode what is left on B alone: again an ordinary matching problem

With more patches the same is done along the chain: each patch in turn, after removing what the
faults chosen in the earlier passes copied onto it.

For Z errors (X-basis experiments) the order is B first, then A. This is "ordered decoding" (Sahay et
al., arXiv:2408.01393). Its approximation: a fault on A just before a CNOT and one just after look the
same on A's checks but differ on B; pass 1 takes the likelier one, and a wrong guess leaves a single
extra fault for pass 2 to correct.

The detectors must carry coordinates (x, y, round, patch, kind) as written by `cnot.cnot_circuit`:
patch 0 = control, 1 = target; kind 0 = Z check, 1 = X check. The basis of the experiment is read from
round 0, where only the checks of the prepared basis are compared.

`CorrelatedMatching` (v1.9, design decisions 74b, d) is PyMatching's two-pass correlated matching, for
one patch: a fault that fires checks of both kinds (a Y error) comes split into an X edge and a Z edge,
pass 1 matches, pass 2 raises the likelihood of every edge that shares a fault with an edge pass 1
chose, and matches again. The decoder of record for the in-place Y state.

Not across transversal CNOTs (decision 74d, found 2026-11-23). A measurement error on patch A in the
round before a CNOT fires three checks: A's check in two rounds and B's same check after the CNOT (which
is compared with A's earlier measurement). Three checks never split into pairs: one is left alone and
can only be an edge to the boundary, while its true partner is A's history. Matching may then route it
across the logical operator: split per patch, correlated matching gets 30 of 901 single faults wrong at
d = 3 and 2 of 5267 at d = 5 (Stim cannot split 593 of them at all at d = 5). Ordered matching gets none
wrong, so it stays the CNOT's decoder of record, and `CorrelatedMatching` refuses a model of several
patches.

`Bp` reads a fault whole even where it comes split (`whole_faults`), so it decodes the same error models.

Heralded decoding (v1.7, design decision 72.2, settled 2026-11-24). An erasure leaves a herald detector
(coordinates (−1, qubit, n), `surface.Builder.erase`) and a random Pauli on its qubit. Given the herald,
the edges of that qubit's Pauli should cost nothing: weight 0 (probability 1/2) for that shot only.
`HeraldedExact` does exactly that, edge by edge, per shot; PyMatching rebuilds its graph after every change,
so it costs ~1 ms per shot at d = 5 and ~6 ms at d = 9: a reference for tests and small checks. At scale
the decoder named "heralded" is `CorrelatedMatching` on the herald-split model: Stim writes each erasure
outcome as one fault split into (herald) and (its check edges), the herald's only edges go to the
boundary, so pass 1 always picks the herald's edge and pass 2 lowers the weight of the edges that share a
fault with it, using the conditional probabilities of the model (a little better than weight 0, since it
keeps X/Z correlations of the Y outcome). Checked 2026-11-24 on 20,000 shots each at d = 3, 5,
x = p_e/p_2q = 0.3 to 3: logical errors within counting noise of `HeraldedExact` (254/253, 154/141, 93/81,
42/40), 100 times faster; matching that ignores the heralds made 2 to 17 times more errors.
"""

from __future__ import annotations

import math

import numpy as np
import pymatching
import scipy.sparse as sp
import sinter
import stim


def _faults(dem: stim.DetectorErrorModel):
    """(probability, detectors, observables) of every fault of a flattened error model. A fault written
    with separators (a suggested decomposition) is taken whole."""
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        yield inst.args_copy()[0], frozenset(dets), frozenset(obs)


class _Pass:
    """One matching problem over a subset of detectors. Faults with the same detectors are merged into
    one edge; the edge remembers what its likeliest fault does elsewhere (its "consequence")."""

    def __init__(self, detectors: list[int], n_consequence: int):
        self.index = {det: i for i, det in enumerate(detectors)}
        self.n_consequence = n_consequence
        self.groups: dict[frozenset, list] = {}       # local detectors -> [prob of an odd number, rank, consequence]

    def add(self, p: float, dets, consequence: frozenset, priority: int = 0) -> None:
        """`priority`: the consequence kept for an edge is that of its highest-priority, then likeliest, fault."""
        key = frozenset(self.index[x] for x in dets)
        if not key:
            return
        if len(key) > 2:
            if priority < 0:
                return
            raise ValueError(f"a fault fires {len(key)} checks of one kind in one patch; not a matching problem")
        g = self.groups.setdefault(key, [0.0, (-2, 0.0), frozenset()])
        g[0] = g[0] * (1 - p) + p * (1 - g[0])
        if (priority, p) > g[1]:
            g[1], g[2] = (priority, p), consequence

    def compile(self) -> None:
        self.matching = pymatching.Matching()
        rows, cols = [], []
        n = len(self.index)
        for fid, (key, (p, _, cons)) in enumerate(self.groups.items()):
            p = min(max(p, 1e-15), 0.5 - 1e-9)
            w = math.log((1 - p) / p)
            nodes = sorted(key)
            if len(nodes) == 1:
                self.matching.add_boundary_edge(nodes[0], fault_ids={fid}, weight=w, error_probability=p)
            else:
                self.matching.add_edge(nodes[0], nodes[1], fault_ids={fid}, weight=w, error_probability=p)
            rows += [fid] * len(cons)
            cols += list(cons)
        touched = {i for key in self.groups for i in key}
        for node in range(n):                           # a check no fault fires still needs its node
            if node not in touched:
                self.matching.add_boundary_edge(node, weight=1e6)
        self.n_faults = len(self.groups)
        self.consequence = sp.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, cols)),
                                         shape=(self.n_faults, self.n_consequence))

    def decode(self, syndrome: np.ndarray) -> np.ndarray:
        """Consequences (mod 2) of the faults chosen for each shot: shape (shots, n_consequence)."""
        chosen = self.matching.decode_batch(syndrome)[:, :self.n_faults]
        return np.asarray((sp.csr_matrix(chosen.astype(np.int32)) @ self.consequence).todense()) & 1


class _CompiledOrdered(sinter.CompiledDecoder):
    """Any number of patches, decoded one after another in the order errors are copied."""

    def __init__(self, dem: stim.DetectorErrorModel, links=None):
        coords = dem.get_detector_coordinates()
        if any(len(c) < 5 for c in coords.values()) or len(coords) < dem.num_detectors:
            raise ValueError("ordered decoding needs detector coordinates (x, y, round, patch, kind)")
        kinds = {int(c[4]) for c in coords.values() if c[2] == 0}
        if len(kinds) != 1:
            raise ValueError("cannot read the basis: round 0 should compare the checks of one kind only")
        kind = kinds.pop()
        patches = sorted({int(c[3]) for c in coords.values()})
        # X errors (seen by Z checks) are copied from control to target: earlier patches first.
        # Z errors (seen by X checks) are copied from target to control: later patches first.
        self.order = patches if kind == 0 else patches[::-1]
        rank = {p: i for i, p in enumerate(self.order)}
        self.n_det, self.n_obs = dem.num_detectors, dem.num_observables
        self.dets = [sorted(k for k, c in coords.items() if int(c[4]) == kind and int(c[3]) == p) for p in self.order]
        where = {det: (i, n) for i, ds in enumerate(self.dets) for n, det in enumerate(ds)}
        # consequence columns of every pass: the detectors of all patches (in order), then the observables
        self.offset = [0]
        for ds in self.dets:
            self.offset.append(self.offset[-1] + len(ds))
        n_cols = self.offset[-1] + self.n_obs
        self.passes = [_Pass(ds, n_cols) for ds in self.dets]
        # `links`: pairs of patch indices decoded together. A fault's copies reach only the patches
        # linked to the one it is assigned to; None = every later patch (all decoded together).
        allowed = None if links is None else {(rank[a], rank[b]) for a, b in links} | {(rank[b], rank[a]) for a, b in links}
        copied = []
        for prob, dets, obs in _faults(dem):
            parts: dict[int, list[int]] = {}
            for det in dets:
                if det in where:
                    parts.setdefault(where[det][0], []).append(det)
            if not parts:
                continue
            first = min(parts)
            cons = {self.offset[-1] + o for o in obs}
            for i, ds in parts.items():
                if i != first and (allowed is None or (first, i) in allowed):
                    cons |= {self.offset[i] + where[det][1] for det in ds}
            self.passes[first].add(prob, parts[first], frozenset(cons), priority=1)
            copied += [(prob, i, ds) for i, ds in parts.items() if i != first]
        # A pass is its patch's own matching problem: its edges are the faults that start there. A fault
        # copied in from an earlier patch is settled in that patch's pass; when that pass takes the wrong
        # one of two look-alikes, what is left looks like one of this patch's own faults, so a copied
        # fault only adds its probability to such an edge. It never creates an edge: a readout error of an
        # earlier patch fires a single check here, and as an edge it would let any check be paired off alone.
        for prob, i, ds in copied:
            key = frozenset(self.passes[i].index[x] for x in ds)
            if key in self.passes[i].groups:
                self.passes[i].add(prob, ds, frozenset(), priority=-1)
        for ps in self.passes:
            ps.compile()

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        dets = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, :self.n_det]
        carried = np.zeros((len(dets), self.offset[-1] + self.n_obs), dtype=np.uint8)
        for i, ps in enumerate(self.passes):
            lo, hi = self.offset[i], self.offset[i + 1]
            carried ^= ps.decode(dets[:, self.dets[i]] ^ carried[:, lo:hi]).astype(np.uint8)
        return np.packbits(carried[:, self.offset[-1]:], axis=1, bitorder="little")


class OrderedMatching(sinter.Decoder):
    """Matching passes, one per patch, in the order errors are copied by transversal CNOTs (see the
    module docstring). `links`: pairs of patch indices decoded together; a fault's copies are then
    followed only between linked patches (decoding in pairs). Default: all patches together."""

    def __init__(self, links=None):
        self.links = None if links is None else [tuple(x) for x in links]

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return _CompiledOrdered(dem, self.links)

    def decode_via_files(self, **kwargs):
        raise NotImplementedError("ordered matching decodes in memory only")


def whole_faults(dem: stim.DetectorErrorModel) -> stim.DetectorErrorModel:
    """The error model with every fault taken whole: split components XORed together, and faults with the
    same detectors and observables merged (independent: p = p1(1 - p2) + p2(1 - p1)). An unsplit model
    comes back with the same faults."""
    merged: dict = {}
    for prob, dets, obs in _faults(dem):
        if not dets and not obs:
            continue
        key = (dets, obs)
        q = merged.get(key, 0.0)
        merged[key] = q * (1 - prob) + prob * (1 - q)
    out = stim.DetectorErrorModel()
    for (dets, obs), prob in merged.items():
        targets = [stim.target_relative_detector_id(x) for x in sorted(dets)]
        targets += [stim.target_logical_observable_id(o) for o in sorted(obs)]
        out.append("error", [prob], targets)
    flat = dem.flattened()
    for inst in flat:
        if inst.type == "detector":
            out.append(inst)
    if out.num_detectors < dem.num_detectors:
        out.append("detector", [], [stim.target_relative_detector_id(dem.num_detectors - 1)])
    if out.num_observables < dem.num_observables:
        out.append("logical_observable", [], [stim.target_logical_observable_id(dem.num_observables - 1)])
    return out


def is_split(dem: stim.DetectorErrorModel) -> bool:
    """Whether any fault of the model comes split into components."""
    return any(t.is_separator() for inst in dem.flattened() if inst.type == "error" for t in inst.targets_copy())


def unsplit_faults(dem: stim.DetectorErrorModel) -> tuple[int, float]:
    """(count, total probability) of the faults with a component of more than two checks: matching
    leaves them out."""
    n, total = 0, 0.0
    for inst in dem.flattened():
        if inst.type == "error" and max(len(dets) for dets, _ in _pieces(inst)) > 2:
            n += 1
            total += inst.args_copy()[0]
    return n, total


def _pieces(inst) -> list[tuple[frozenset, frozenset]]:
    """(detectors, observables) of each component of one error instruction."""
    out, dets, obs = [], set(), set()
    for t in inst.targets_copy():
        if t.is_separator():
            out.append((frozenset(dets), frozenset(obs)))
            dets, obs = set(), set()
        elif t.is_relative_detector_id():
            dets ^= {t.val}
        elif t.is_logical_observable_id():
            obs ^= {t.val}
    out.append((frozenset(dets), frozenset(obs)))
    return out


def _error(prob: float, pieces) -> tuple:
    targets = []
    for dets, obs in pieces:
        if targets:
            targets.append(stim.target_separator())
        targets += [stim.target_relative_detector_id(x) for x in sorted(dets)]
        targets += [stim.target_logical_observable_id(k) for k in sorted(obs)]
    return "error", [prob], targets


def clean_for_matching(dem: stim.DetectorErrorModel) -> stim.DetectorErrorModel:
    """The error model with Stim's splits made usable by PyMatching: a component without checks (Stim
    sometimes leaves an observable alone) is folded into the first component with checks, and faults
    that fire no check are dropped. Everything else is kept as it is."""
    out = stim.DetectorErrorModel()
    for inst in dem.flattened():
        if inst.type != "error":
            out.append(inst)
            continue
        pieces = _pieces(inst)
        if all(dets for dets, _ in pieces):
            out.append(inst)
            continue
        kept = [[dets, obs] for dets, obs in pieces if dets]
        if not kept:
            continue
        for dets, obs in pieces:
            if not dets:
                kept[0][1] = kept[0][1] ^ obs
        out.append(*_error(inst.args_copy()[0], [tuple(x) for x in kept]))
    return out


def patch_count(dem: stim.DetectorErrorModel) -> int:
    """Patches named by the detector coordinates (x, y, round, patch, kind); 1 without them."""
    coords = dem.get_detector_coordinates()
    return len({int(c[3]) for c in coords.values() if len(c) >= 5}) or 1


class _CompiledCorrelated(sinter.CompiledDecoder):
    def __init__(self, dem: stim.DetectorErrorModel):
        if patch_count(dem) > 1:
            raise ValueError("correlated matching loses distance across transversal CNOTs (design decision 74d): "
                             "decode patches joined by CNOTs with ordered matching or belief propagation")
        dem = clean_for_matching(dem)
        self.matching = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True)
        self.n_obs = dem.num_observables

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        return self.matching.decode_batch(bit_packed_detection_event_data, bit_packed_shots=True,
                                          bit_packed_predictions=True, enable_correlations=True)


class CorrelatedMatching(sinter.Decoder):
    """Two-pass correlated matching on one patch (PyMatching 2.4; see the module docstring). Needs an error
    model with Stim's suggested splits (`sample.task(..., lenient=True)`); refuses several patches."""

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return _CompiledCorrelated(dem)

    def decode_via_files(self, **kwargs):
        raise NotImplementedError("correlated matching decodes in memory only")


class _CompiledBp(sinter.CompiledDecoder):
    def __init__(self, dem: stim.DetectorErrorModel, variant: str, kw: dict):
        from ldpc.ckt_noise.dem_matrices import detector_error_model_to_check_matrices
        if variant == "osd":
            from ldpc.bposd_decoder import BpOsdDecoder as Dec
        elif variant == "lsd":
            from ldpc.bplsd_decoder import BpLsdDecoder as Dec
        else:
            from ldpc.belief_find_decoder import BeliefFindDecoder as Dec
        if is_split(dem):                # a split model (one also decoded by correlated matching) taken whole
            dem = whole_faults(dem)
        m = detector_error_model_to_check_matrices(dem, allow_undecomposed_hyperedges=True)
        self.n_det, self.n_obs = dem.num_detectors, dem.num_observables
        self.observables = m.observables_matrix
        self.dec = Dec(m.check_matrix, error_channel=list(m.priors), **kw)

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        dets = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, :self.n_det]
        out = np.zeros((len(dets), self.n_obs), dtype=np.uint8)
        for i, syndrome in enumerate(dets):
            out[i] = (self.observables @ self.dec.decode(syndrome)) % 2
        return np.packbits(out, axis=1, bitorder="little")


BP_VARIANTS = {
    # belief propagation, then, where it has not settled:
    "osd": dict(osd_method="osd_cs", osd_order=10),        # ordered statistics: accurate, slow
    "lsd": dict(lsd_order=0),                               # localized statistics: the same idea on small clusters, fast
    "find": dict(uf_method="inversion"),                    # union-find on the clusters belief propagation leaves
}


class Bp(sinter.Decoder):
    """Belief propagation followed by a second stage (the `ldpc` package), on whole faults, in memory.

    Belief propagation passes likelihoods between faults and checks; it handles faults that fire any
    number of checks but often fails to settle on surface codes, so a second stage finishes the job.
    The variants differ in that stage: "osd", "lsd" or "find" (see BP_VARIANTS). The package's own
    sinter classes do the same through files, which cannot be timed alone."""

    def __init__(self, variant: str = "osd", max_iter: int = 30, bp_method: str = "ms", **kw):
        if variant not in BP_VARIANTS:
            raise ValueError(f"unknown variant {variant!r}")
        self.variant = variant
        self.kw = dict(max_iter=max_iter, bp_method=bp_method, **{**BP_VARIANTS[variant], **kw})

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return _CompiledBp(dem, self.variant, self.kw)

    def decode_via_files(self, **kwargs):
        raise NotImplementedError("decodes in memory only")


class _CompiledNone(sinter.CompiledDecoder):
    def __init__(self, n_obs: int):
        self.n_bytes = (n_obs + 7) // 8

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        return np.zeros((len(bit_packed_detection_event_data), self.n_bytes), dtype=np.uint8)


class NoCorrection(sinter.Decoder):
    """Predicts that nothing happened. For circuits where every shot with a fired check is thrown
    away: among the kept shots there is nothing to decode, and any flipped logical value is an error."""

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return _CompiledNone(dem.num_observables)

    def decode_via_files(self, **kwargs):
        raise NotImplementedError("decodes in memory only")


def herald_detectors(dem: stim.DetectorErrorModel) -> list[int]:
    """Detectors marked as erasure heralds (coordinates (−1, qubit, n), `surface.Builder.erase`)."""
    from .surface import is_herald
    return sorted(k for k, c in dem.get_detector_coordinates().items() if is_herald(c))


class _CompiledHeraldedExact(sinter.CompiledDecoder):
    def __init__(self, dem: stim.DetectorErrorModel):
        heralds = set(herald_detectors(dem))
        base: dict[frozenset, list] = {}            # check edge -> [probability without erasures, observables]
        erased: dict[int, set] = {}                 # herald -> check edges its erasure outcomes fire
        for inst in dem.flattened():
            if inst.type != "error":
                continue
            p = inst.args_copy()[0]
            pieces = _pieces(inst)
            hs = [x for dets, _ in pieces for x in dets if x in heralds]
            edges = [(dets, obs) for dets, obs in pieces if dets and not dets & heralds]
            if any(dets & heralds and dets - heralds for dets, _ in pieces):
                raise ValueError("a component mixes a herald with checks: give the model with Stim's splits")
            for dets, obs in edges:
                if len(dets) > 2:
                    raise ValueError(f"a fault component fires {len(dets)} checks: not a matching problem")
                if hs:
                    erased.setdefault(hs[0], set()).add(dets)
                    base.setdefault(dets, [0.0, obs])
                else:
                    e = base.setdefault(dets, [0.0, obs])
                    e[0] = e[0] * (1 - p) + p * (1 - e[0])
        self.m = pymatching.Matching()
        self.edge = {}
        for dets, (p, obs) in base.items():
            p = min(max(p, 1e-15), 0.5 - 1e-9)
            self.edge[dets] = (sorted(dets), set(obs), math.log((1 - p) / p), p)
            self._put(dets, False)
        self.m.ensure_num_fault_ids(dem.num_observables)
        touched = {x for dets in base for x in dets}
        for k in range(dem.num_detectors):
            if k not in touched and k not in heralds:
                self.m.add_boundary_edge(k, weight=1e6)
        self.heralds = sorted(heralds)
        self.erased = {h: sorted(es, key=sorted) for h, es in erased.items()}
        self.checks = [k for k in range(dem.num_detectors) if k not in heralds]
        self.n_det, self.n_obs = dem.num_detectors, dem.num_observables

    def _put(self, dets: frozenset, zero: bool) -> None:
        nodes, obs, w, p = self.edge[dets]
        w, p = (0.0, 0.5) if zero else (w, p)
        if len(nodes) == 1:
            self.m.add_boundary_edge(nodes[0], fault_ids=obs, weight=w, error_probability=p, merge_strategy="replace")
        else:
            self.m.add_edge(nodes[0], nodes[1], fault_ids=obs, weight=w, error_probability=p, merge_strategy="replace")

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        dets = np.unpackbits(bit_packed_detection_event_data, axis=1, bitorder="little")[:, :self.n_det]
        out = np.zeros((len(dets), self.n_obs), dtype=np.uint8)
        full = np.zeros(self.m.num_detectors, dtype=np.uint8)
        for i, shot in enumerate(dets):
            zeroed = {e for h in self.heralds if shot[h] for e in self.erased.get(h, ())}
            for e in zeroed:
                self._put(e, True)
            full[:] = 0
            full[self.checks] = shot[self.checks]
            out[i] = self.m.decode(full)[:self.n_obs]
            for e in zeroed:
                self._put(e, False)
        return np.packbits(out, axis=1, bitorder="little")


class HeraldedExact(sinter.Decoder):
    """Matching with the erased qubits' edges at weight 0, shot by shot (see the module docstring). Slow:
    the reference that the decoder of record ("heralded", correlated matching) is checked against."""

    def compile_decoder_for_dem(self, *, dem: stim.DetectorErrorModel) -> sinter.CompiledDecoder:
        return _CompiledHeraldedExact(dem)

    def decode_via_files(self, **kwargs):
        raise NotImplementedError("decodes in memory only")
