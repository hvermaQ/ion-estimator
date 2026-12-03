#!/usr/bin/env python3
"""The test map (v1.8, docs/testing.md): tests per level and file, and the decisions → tests table built from
the `@pytest.mark.decision(...)` tags. Reads the test files only; runs nothing.

    .venv/bin/python scripts/test_map.py            # markdown to stdout
"""

from __future__ import annotations

import ast
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SUITES = {"estimator": ROOT / "tests", "simulations": ROOT / "sims" / "tests"}
LEVELS = ("unit", "component", "invariants", "e2e", "external")


def tests_in(path: Path):
    """(test name, [decision tags]) for every test function of a file."""
    tree = ast.parse(path.read_text())
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name.startswith("test_"):
            tags = []
            for dec in node.decorator_list:
                if isinstance(dec, ast.Call) and ast.unparse(dec.func).endswith("mark.decision"):
                    tags += [ast.literal_eval(a) for a in dec.args]
            yield node.name, tags


def main() -> int:
    by_decision: dict = defaultdict(list)
    out = ["# Test map", ""]
    for suite, root in SUITES.items():
        out += [f"## {suite} (`{root.relative_to(ROOT)}`)", "", "| level | file | tests |", "|---|---|---|"]
        total = 0
        for level in LEVELS:
            for f in sorted((root / level).glob("test_*.py")):
                names = list(tests_in(f))
                total += len(names)
                out.append(f"| {level} | `{f.name}` | {len(names)} |")
                for name, tags in names:
                    for t in tags:
                        by_decision[str(t)].append(f"{f.relative_to(ROOT)}::{name}")
        out += ["", f"{total} test functions (parametrized cases count once).", ""]
    out += ["## Decisions → tests", ""]

    def key(t):
        head = t.split("-")[0]
        return (int(head) if head.isdigit() else 10**6, t)
    for t in sorted(by_decision, key=key):
        out.append(f"- **{t}**: " + ", ".join(f"`{x}`" for x in by_decision[t]))
    print("\n".join(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
