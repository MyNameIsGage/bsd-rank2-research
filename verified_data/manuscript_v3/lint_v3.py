"""Structural, BibTeX, ASCII/pdflatex-compatibility, and zero-preprint lint for Paper 1 (v3).

Run from the repository root:

    python -B verified_data/manuscript_v3/lint_v3.py
"""
from __future__ import annotations

import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DIR = os.path.join(ROOT, "paper", "v3")
TEX = os.path.join(DIR, "sha_hecke_rows_v3.tex")
BIB = os.path.join(ROOT, "paper", "v3_references.bib")

FORBIDDEN_PREPRINTS = {
    "BullachHonnor2025",
    "BullachBurns2025",
    "CastellaSano2026",
    "MaciasCastilloSano2026",
    "BarreraSalazarLlerenaCordova2026",
    "CalongeFabregat2026",
}

FORBIDDEN_SCOPE_PATTERNS = [
    r"RankTwoBSD",
    r"BullachHonnor",
    r"Bullach--Honnor",
    r"Bullach--Burns",
    r"Castella--Sano",
    r"Calonge",
    r"etale_isogeny",
    r"fontspec",
    r"\\usepackage\{polyglossia\}",
    r"\\setmainfont",
]


def main() -> None:
    if not os.path.exists(TEX):
        sys.exit(f"ERROR: missing {TEX}")

    raw = open(TEX, encoding="utf-8").read()
    errors: list[str] = []

    # 1. Strict 7-bit ASCII check (guarantees pdflatex portability)
    for idx, ch in enumerate(raw):
        if ord(ch) > 127:
            line = raw.count("\n", 0, idx) + 1
            errors.append(f"non-ASCII char U+{ord(ch):04X} ({ch!r}) at line {line}")
            if len(errors) > 20:
                break

    src = re.sub(r"(?<!\\)%.*", "", raw)

    # 2. Forbidden preprints and Paper-2 scope terms
    for pat in FORBIDDEN_SCOPE_PATTERNS:
        m = re.search(pat, src)
        if m:
            line = src.count("\n", 0, m.start()) + 1
            errors.append(f"forbidden Paper-2/XeTeX pattern {pat!r} at line {line}")

    # 3. \input / \tablerows files exist
    inputs = re.findall(r"\\(?:input|tablerows)\{([^}]*)\}", src)
    for f in inputs:
        if not os.path.exists(os.path.join(DIR, f)):
            errors.append(f"missing input {f}")

    # 4. \includegraphics files exist
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}", src)
    for f in figs:
        if not os.path.exists(os.path.join(DIR, f)):
            errors.append(f"missing figure {f}")

    # 5. Brace balance
    depth = 0
    for i, ch in enumerate(src):
        if ch == "{" and (i == 0 or src[i - 1] != "\\"):
            depth += 1
        elif ch == "}" and (i == 0 or src[i - 1] != "\\"):
            depth -= 1
            if depth < 0:
                errors.append(f"unbalanced }} at line {src.count(chr(10), 0, i) + 1}")
                depth = 0
    if depth:
        errors.append(f"{depth} unclosed braces")

    # 6. Environment nesting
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

    # 7. Math delimiters \( \) and \[ \]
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

    # 8. Labels and references
    labels = set(re.findall(r"\\label\{([^}]*)\}", src))
    refs = set(re.findall(r"\\(?:ref|eqref)\{([^}]*)\}", src))
    for r in sorted(refs - labels):
        errors.append(f"undefined ref {r}")

    # 9. Citations against v3_references.bib + zero preprint enforcement
    bib_raw = open(BIB, encoding="utf-8").read()
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib_raw))
    cited = set()
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", src):
        for k in m.group(1).split(","):
            k = k.strip()
            if k:
                cited.add(k)
    for k in sorted(cited - bib_keys):
        errors.append(f"undefined citation {k} (not in v3_references.bib)")
    for k in sorted(cited & FORBIDDEN_PREPRINTS):
        errors.append(f"FORBIDDEN preprint cited: {k}")

    # 10. Tabular column counts for generated tables
    for m in re.finditer(r"\\begin\{tabular\}\{((?:[^{}]|\{[^{}]*\})*)\}(.*?)\\end\{tabular\}", src, re.S):
        spec, content = m.groups()
        cleaned = re.sub(r"@\{(?:[^{}]|\{[^{}]*\})*\}|>\{[^}]*\}", "", spec)
        cleaned = re.sub(r"p\{[^}]*\}", "c", cleaned)
        ncols = len(re.findall(r"[lcrp]", cleaned))
        for inc in re.findall(r"\\(?:input|tablerows)\{([^}]*)\}", content):
            fpath = os.path.join(DIR, inc)
            if not os.path.exists(fpath):
                continue
            for ln in open(fpath, encoding="ascii"):
                s = ln.strip()
                if not s or s.startswith("%") or s.startswith("\\midrule"):
                    continue
                cells = s.count("&") + 1
                if cells != ncols:
                    errors.append(f"{inc}: {cells} cells, tabular has {ncols}: {s[:60]}")

    # 11. Repository paths quoted via \arch{...}
    for rel in re.findall(r"\\arch\{([^}]*)\}", src):
        if not os.path.exists(os.path.join(ROOT, rel)):
            errors.append(f"\\arch path does not exist: {rel}")

    # 12. Meta-commentary words before Acknowledgements
    body = src.split(r"\section*{Acknowledgements")[0]
    for w in ("Claude", "Codex", "Gemini", "agent", "RC-", "BOARD", "ledger", "TODO", "XXX"):
        if re.search(r"\b" + re.escape(w), body):
            errors.append(f"meta-commentary word {w!r} before acknowledgements")

    # 13. Check .bbl if it exists for leaked preprints
    bbl = os.path.join(DIR, "sha_hecke_rows_v3.bbl")
    if os.path.exists(bbl):
        bbl_txt = open(bbl, encoding="utf-8", errors="ignore").read()
        for k in FORBIDDEN_PREPRINTS:
            if k in bbl_txt:
                errors.append(f"FORBIDDEN preprint leaked into .bbl: {k}")

    print(f"labels: {len(labels)}; refs: {len(refs)}; citations: {len(cited)}; inputs: {len(inputs)}; figs: {len(figs)}")
    print(f"cited keys: {sorted(cited)}")
    for e in errors:
        print("ERROR:", e)
    print("lint_v3: OK" if not errors else f"lint_v3: {len(errors)} problem(s)")
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
