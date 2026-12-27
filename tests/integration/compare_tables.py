"""Compare two DEG tables produced on different operating systems.

Iterative statistics (edgeR QL, DESeq2 dispersion fits, limma) pass through each OS's math library,
which differs in the last bits; a few values then differ around the 10th significant digit. That is
not a different result. Two tables count as the same when the header, every gene, the row order and
every non-numeric cell are identical and every number agrees to a relative 1e-6.

usage: compare_tables.py A.tsv B.tsv      exit 0 = same, 1 = different (reason printed)
"""
from __future__ import annotations

import math
import sys

REL = 1e-6


def _num(s: str):
    try:
        return float(s)
    except ValueError:
        return None


def same(a_path: str, b_path: str, rel: float = REL) -> tuple[bool, str]:
    with open(a_path, encoding="utf-8") as fa, open(b_path, encoding="utf-8") as fb:
        a = [l.rstrip("\n").split("\t") for l in fa]
        b = [l.rstrip("\n").split("\t") for l in fb]
    if len(a) != len(b):
        return False, f"{len(a)} vs {len(b)} rows"
    worst = 0.0
    for i, (ra, rb) in enumerate(zip(a, b)):
        if len(ra) != len(rb):
            return False, f"row {i + 1}: {len(ra)} vs {len(rb)} columns"
        for j, (x, y) in enumerate(zip(ra, rb)):
            if x == y:
                continue
            u, v = _num(x), _num(y)
            if u is None or v is None or i == 0:
                return False, f"row {i + 1} col {j + 1}: {x!r} vs {y!r}"
            if math.isnan(u) or math.isnan(v):
                if not (math.isnan(u) and math.isnan(v)):
                    return False, f"row {i + 1} col {j + 1}: {x} vs {y}"
                continue
            d = abs(u - v) / max(abs(u), abs(v))
            if d > rel:
                return False, f"row {i + 1} col {j + 1}: {x} vs {y} (relative {d:.1e})"
            worst = max(worst, d)
    return True, f"same genes and order; largest relative difference {worst:.1e}"


if __name__ == "__main__":
    ok, why = same(sys.argv[1], sys.argv[2])
    print(("SAME " if ok else "DIFFERENT ") + why)
    raise SystemExit(0 if ok else 1)
