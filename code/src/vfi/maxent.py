"""MaxEntScan (Yeo & Burge 2004) donor and acceptor scores, from the published lookup tables.

Implemented directly rather than installed: the reference implementation is a pair of Perl
scripts plus two plain-text probability tables, and the only Python packaging of it builds a
Cython extension. The tables are the published ones; `self_test()` reproduces the canonical
reference values to within 1e-12.

Conventions, which matter and are easy to get wrong:

  donor / 5' splice site -- 9 bases: 3 exonic then 6 intronic, so positions -3,-2,-1,+1..+6,
      with the invariant GT at 0-based indices 3 and 4.
  acceptor / 3' splice site -- 23 bases: 20 intronic then 3 exonic, with the invariant AG at
      0-based indices 18 and 19.

Both are oriented so that HIGHER means a stronger splice site, roughly in bits; real sites
score about 8-11 and abolished sites go negative. A variant is therefore scored as
dMES = MES(alt) - MES(ref), whose DELETERIOUS direction is negative.
"""
from __future__ import annotations

import math
from functools import lru_cache
from pathlib import Path

BASES = "ACGT"
IDX = {b: i for i, b in enumerate(BASES)}

BGD = {"A": 0.27, "C": 0.23, "G": 0.23, "T": 0.27}
# donor: the G of GT, then the T
CONS5_1 = {"A": 0.004, "C": 0.0032, "G": 0.9896, "T": 0.0032}
CONS5_2 = {"A": 0.0034, "C": 0.0039, "G": 0.0042, "T": 0.9884}
# acceptor: the A of AG, then the G
CONS3_1 = {"A": 0.9903, "C": 0.0032, "G": 0.0034, "T": 0.0030}
CONS3_2 = {"A": 0.0027, "C": 0.0037, "G": 0.9905, "T": 0.0030}

# the nine overlapping sub-models of the acceptor maximum-entropy model, as (offset, length)
ACCEPTOR_SLICES = [(0, 7), (7, 7), (14, 7), (4, 7), (11, 7),
                   (4, 3), (7, 4), (11, 3), (14, 4)]


def _hash(seq: str) -> int:
    h = 0
    for ch in seq:
        h = h * 4 + IDX[ch]
    return h


@lru_cache(maxsize=1)
def _tables(dirpath: str):
    d = Path(dirpath)
    me5: dict[int, float] = {}
    with open(d / "score5_matrix.txt") as fh:
        for line in fh:
            f = line.split()
            if len(f) == 2:
                me5[_hash(f[0])] = float(f[1])
    me3: dict[tuple[int, int], float] = {}
    with open(d / "score3_matrix.txt") as fh:
        for line in fh:
            f = line.split()
            if len(f) == 3:
                me3[(int(f[0]), int(f[1]))] = float(f[2])
    return me5, me3


def score5(seq: str, tables_dir: str) -> float:
    """Donor score for a 9-mer (3 exonic + 6 intronic)."""
    s = seq.upper()
    if len(s) != 9 or any(c not in IDX for c in s):
        return float("nan")
    me5, _ = _tables(tables_dir)
    v = me5.get(_hash(s[0:3] + s[5:9]))
    if v is None or v <= 0:
        return float("nan")
    cons = (CONS5_1[s[3]] * CONS5_2[s[4]]) / (BGD[s[3]] * BGD[s[4]])
    return math.log2(cons * v)


def score3(seq: str, tables_dir: str) -> float:
    """Acceptor score for a 23-mer (20 intronic + 3 exonic)."""
    s = seq.upper()
    if len(s) != 23 or any(c not in IDX for c in s):
        return float("nan")
    _, me3 = _tables(tables_dir)
    rest = s[0:18] + s[20:23]
    vals = []
    for t, (off, ln) in enumerate(ACCEPTOR_SLICES):
        v = me3.get((t, _hash(rest[off:off + ln])))
        if v is None or v <= 0:
            return float("nan")
        vals.append(v)
    me = (vals[0] * vals[1] * vals[2] * vals[3] * vals[4]) / (
        vals[5] * vals[6] * vals[7] * vals[8])
    cons = (CONS3_1[s[18]] * CONS3_2[s[19]]) / (BGD[s[18]] * BGD[s[19]])
    return math.log2(cons * me)


REF5 = ("cagGTAAGT", 10.858313101356437)
REF3 = ("ttccaaacgaacttttgtAGgga", 2.8867730651152104)


def self_test(tables_dir: str) -> None:
    """Reproduce the canonical reference values; raises if the tables are wrong."""
    for fn, (seq, want) in ((score5, REF5), (score3, REF3)):
        got = fn(seq, tables_dir)
        if not abs(got - want) < 1e-12:
            raise AssertionError(f"{fn.__name__}({seq}) = {got!r}, expected {want!r}")


if __name__ == "__main__":
    import sys
    td = sys.argv[1] if len(sys.argv) > 1 else str(
        Path(__file__).resolve().parents[2] / "data" / "splice_scoping" / "maxentpy")
    self_test(td)
    print(f"score5{REF5[0]!r} = {score5(REF5[0], td)!r}")
    print(f"score3{REF3[0]!r} = {score3(REF3[0], td)!r}")
    print("MaxEntScan self-test passed")
