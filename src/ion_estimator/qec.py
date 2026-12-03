"""The rotated surface code: patch size, stabilizers, the round's gate schedule, logical error.

A distance-d rotated patch has d² data qubits on a d×d grid and d²−1 ancillas, one per stabilizer,
so 2d²−1 ions. Weight-4 checks fill the bulk; weight-2 checks sit on the boundaries.
"""

from __future__ import annotations

from dataclasses import dataclass


def ions_per_patch(d: int) -> int:
    return 2 * d * d - 1


def data_qubits(d: int) -> int:
    return d * d


@dataclass(frozen=True)
class Stabilizer:
    kind: str                                   # "X" or "Z"
    plaquette: tuple[int, int]                  # corner coordinates (i, j), 0 <= i, j <= d
    data: tuple[tuple[int, int] | None, ...]    # (NW, NE, SW, SE) data qubits; None off the patch


def stabilizers(d: int) -> list[Stabilizer]:
    """All d²−1 stabilizers of the rotated code.

    Plaquette (i, j) touches data qubits (i−1, j−1)=NW, (i−1, j)=NE, (i, j−1)=SW, (i, j)=SE.
    Type alternates as a checkerboard. Bulk plaquettes (1 <= i, j <= d−1) are all kept; on the top
    and bottom boundaries only X-type weight-2 checks are kept, on the left and right only Z-type.
    """
    if d < 2:
        raise ValueError("distance must be at least 2")
    out: list[Stabilizer] = []
    for i in range(d + 1):
        for j in range(d + 1):
            kind = "X" if (i + j) % 2 == 0 else "Z"
            corners = [(i - 1, j - 1), (i - 1, j), (i, j - 1), (i, j)]
            data = tuple(q if 0 <= q[0] < d and 0 <= q[1] < d else None for q in corners)
            weight = sum(q is not None for q in data)
            bulk = 1 <= i <= d - 1 and 1 <= j <= d - 1
            top_bottom = (i in (0, d)) and 1 <= j <= d - 1
            left_right = (j in (0, d)) and 1 <= i <= d - 1
            if bulk or (top_bottom and kind == "X" and weight == 2) or (
                    left_right and kind == "Z" and weight == 2):
                out.append(Stabilizer(kind, (i, j), data))
    return out


# Gate order within each check, chosen so that a fault on the ancilla ("hook" error) spreads along a
# direction that does not shorten the code distance: X checks go NW, NE, SW, SE ("Z" shape) and
# Z checks go NW, SW, NE, SE ("N" shape). Indices refer to the (NW, NE, SW, SE) tuple.
_ORDER = {"X": (0, 1, 2, 3), "Z": (0, 2, 1, 3)}


def round_schedule(d: int) -> list[list[tuple[int, tuple[int, int]]]]:
    """The CNOT layers of one round: 4 layers of (stabilizer index, data qubit) pairs.

    Raises if a data qubit would be used twice in one layer (the schedule is then invalid).
    """
    stabs = stabilizers(d)
    layers: list[list[tuple[int, tuple[int, int]]]] = [[] for _ in range(4)]
    for s_idx, s in enumerate(stabs):
        for step, corner in enumerate(_ORDER[s.kind]):
            q = s.data[corner]
            if q is not None:
                layers[step].append((s_idx, q))
    for step, layer in enumerate(layers):
        used = [q for _, q in layer]
        if len(used) != len(set(used)):
            raise RuntimeError(f"data qubit used twice in layer {step} at d={d}")
    return layers


def round_gate_count(d: int) -> int:
    """Two-qubit gates in one round. Equals 4d(d−1)."""
    return sum(len(layer) for layer in round_schedule(d))


def p_th_eff(p_th: float, alpha_th: float, n_cnots: int) -> float:
    """Effective threshold for a round containing ``n_cnots`` transversal CNOTs (Zhou et al.):
    the extra gate adds noise, which lowers the threshold. At α = 1/6, x = 1: 1% → ~0.86%."""
    return p_th / (1.0 + alpha_th * n_cnots)


def p_logical(p: float, d: int, A: float, p_th: float) -> float:
    """Logical error per patch per round: A·(p/p_th)^((d+1)/2), capped at 1/2."""
    return min(0.5, A * (p / p_th) ** ((d + 1) / 2))
