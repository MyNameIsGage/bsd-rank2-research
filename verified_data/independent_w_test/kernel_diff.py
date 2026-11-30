"""Kernel provenance check.  q7_389a1_part1.csv was produced with hsum.py summing both signs
explicitly (before the plus-symmetry path existed); q7_389a1_extension.csv with hsum.py using
M+(-a/r) = M+(a/r); q7_2045.csv with hsum_general.py.  This recomputes chosen rows of a CSV
with hsum_general.py in both modes (symmetric and explicit +-a) and compares H and all bins.
Usage: python kernel_diff.py ROWS.csv TABLE.json q r1 r2 ...
"""
import csv, json, sys
from hsum_general import load_table, ray_bins

rows = {int(d["r"]): d for d in csv.DictReader(open(sys.argv[1]))}
ps, T2, inv = load_table(sys.argv[2])
q = int(sys.argv[3])
for r in map(int, sys.argv[4:]):
    d = rows[r]
    g = int(d["g"])
    a = ray_bins(q, r, g, ps, T2, inv, True)
    b = ray_bins(q, r, g, ps, T2, inv, False)
    same = a == b and a[0] == int(d["H"]) and a[1] == json.loads(d["bins"])
    print(r, g, a[0], d["H"], "identical" if same else "DIFFERENT")
