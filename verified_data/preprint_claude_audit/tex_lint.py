"""Structural checks of the manuscript source when no TeX engine is available (Claude, 2026-12-01).
usage: python tex_lint.py paper/rank2_bsd_389a1.tex"""
import re, sys
from collections import Counter

BS = "\\"
s = open(sys.argv[1], encoding="utf-8").read()
body = s.replace(BS + "{", "").replace(BS + "}", "")
out = {}
out["braces"] = (body.count("{"), body.count("}"))
b = re.findall(r"\\begin\{(\w+\*?)\}", s)
e = re.findall(r"\\end\{(\w+\*?)\}", s)
out["environments_balanced"] = Counter(b) == Counter(e)
out["inline_math"] = (s.count(BS + "("), s.count(BS + ")"))
nolb = s.replace(BS + BS + "[", "")  # drop line-break spacing such as \\[-2pt]
out["display_math"] = (nolb.count(BS + "["), nolb.count(BS + "]"))
refs = set(re.findall(r"\\(?:ref|eqref)\{([^}]+)\}", s))
labels = re.findall(r"\\label\{([^}]+)\}", s)
out["undefined_refs"] = sorted(refs - set(labels))
out["duplicate_labels"] = sorted(k for k, v in Counter(labels).items() if v > 1)
cites = set(c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", s) for c in g.split(","))
bib = set(re.findall(r"\\bibitem\{([^}]+)\}", s))
out["undefined_cites"] = sorted(cites - bib)
out["unused_bibitems"] = sorted(bib - cites)
for k, v in out.items():
    print(k, v)
ok = (out["braces"][0] == out["braces"][1] and out["environments_balanced"]
      and out["inline_math"][0] == out["inline_math"][1] and out["display_math"][0] == out["display_math"][1]
      and not out["undefined_refs"] and not out["duplicate_labels"] and not out["undefined_cites"])
print("LINT", "PASS" if ok else "FAIL")
