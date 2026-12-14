"""Structural lint of the v2 manuscript (no TeX engine available on the authoring host).

Checks: brace balance per paragraph, \\begin/\\end nesting, math-delimiter pairing
(\\( \\) and \\[ \\]), every \\ref has a \\label, every \\cite has a \\bibitem and vice
versa, every \\input file exists, and every table row of the generated tables has
the column count of its tabular.
"""
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DIR = os.path.join(ROOT, "paper", "v2")
main = open(os.path.join(DIR, "sha_hecke_rows_v2.tex"), encoding="utf-8").read()
errors = []

src = re.sub(r"(?<!\\)%.*", "", main)

# \input files and their contents
inputs = re.findall(r"\\(?:input|tablerows)\{([^}]*)\}", src)
for f in inputs:
    if not os.path.exists(os.path.join(DIR, f)):
        errors.append(f"missing input {f}")

# braces
depth = 0
for i, ch in enumerate(src):
    if ch == "{" and src[i - 1] != "\\":
        depth += 1
    elif ch == "}" and src[i - 1] != "\\":
        depth -= 1
        if depth < 0:
            errors.append(f"unbalanced }} at line {src.count(chr(10), 0, i) + 1}")
            depth = 0
if depth:
    errors.append(f"{depth} unclosed braces")

# environments
stack = []
for m in re.finditer(r"\\(begin|end)\{([^}]*)\}", src):
    kind, env = m.groups()
    line = src.count("\n", 0, m.start()) + 1
    if kind == "begin":
        stack.append((env, line))
    elif not stack or stack[-1][0] != env:
        errors.append(f"\\end{{{env}}} at line {line} does not match {stack[-1] if stack else None}")
    else:
        stack.pop()
if stack:
    errors.append(f"unclosed environments {stack}")

# math delimiters
for o, c in ((r"\(", r"\)"), (r"\[", r"\]")):
    pos = [(m.start(), o) for m in re.finditer(re.escape(o), src)] + \
          [(m.start(), c) for m in re.finditer(re.escape(c), src)]
    open_at = None
    for p, tok in sorted(pos):
        line = src.count("\n", 0, p) + 1
        if tok == o:
            if open_at is not None:
                errors.append(f"nested {o} at line {line} (open since {open_at})")
            open_at = line
        else:
            if open_at is None:
                errors.append(f"stray {c} at line {line}")
            open_at = None
    if open_at is not None:
        errors.append(f"unclosed {o} from line {open_at}")

# refs and labels
labels = set(re.findall(r"\\label\{([^}]*)\}", src))
for r in set(re.findall(r"\\(?:ref|eqref)\{([^}]*)\}", src)):
    if r not in labels:
        errors.append(f"undefined ref {r}")
unused = labels - set(re.findall(r"\\(?:ref|eqref)\{([^}]*)\}", src))

# cites and bibitems
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", src))
cited = set()
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", src):
    cited.update(k.strip() for k in m.group(1).split(","))
for k in cited - bib:
    errors.append(f"undefined citation {k}")
for k in bib - cited:
    errors.append(f"uncited bibitem {k}")

# tabular column counts for generated tables
for m in re.finditer(r"\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})*)\}(.*?)\\end\{tabular\}", src, re.S):
    spec, content = m.groups()
    ncols = len(re.findall(r"[lcrp]", re.sub(r"p\{[^}]*\}", "c", re.sub(r"@\{(?:[^{}]|\{[^{}]*\})*\}|>\{[^}]*\}", "", spec))))
    for inc in re.findall(r"\\(?:input|tablerows)\{([^}]*)\}", content):
        for ln in open(os.path.join(DIR, inc), encoding="utf-8"):
            if ln.startswith("%") or not ln.strip():
                continue
            cells = ln.count("&") + 1
            if cells != ncols:
                errors.append(f"{inc}: {cells} cells, tabular has {ncols}: {ln.strip()[:60]}")

# repository paths quoted in the appendix must exist (relative to the repository root)
for rel in re.findall(r"\\arch\{([^}]*)\}", src):
    cand = [os.path.join(ROOT, rel), os.path.join(ROOT, "experiments", "supersingular_389a1", rel),
            os.path.join(ROOT, "verified_data", "determinant_and_sw_claude_audit", rel)]
    if not any(os.path.exists(c) for c in cand):
        errors.append(f"appendix path does not exist: {rel}")

# forbidden meta-commentary in the mathematical text
body = src.split(r"\section*{Acknowledgements")[0]
for w in ("Claude", "Codex", "Gemini", "agent", "RC-", "BOARD", "ledger", "TODO", "XXX"):
    if re.search(r"\b" + re.escape(w), body):
        errors.append(f"meta-commentary word '{w}' before the acknowledgements")

print(f"labels: {len(labels)} (unreferenced: {sorted(unused)})")
print(f"citations: {len(cited)}; bibitems: {len(bib)}; inputs: {len(inputs)}")
for e in errors:
    print("ERROR", e)
print("lint: OK" if not errors else f"lint: {len(errors)} problems")
sys.exit(1 if errors else 0)
