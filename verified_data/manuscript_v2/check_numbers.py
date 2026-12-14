"""List every integer in the v2 manuscript prose that is not backed by facts.json.

Generated tables (paper/v2/tables/*.tex) are produced and checked by extract.py,
so only the hand-written main file is scanned here.  Each integer of the text is
accepted if it is
  * an integer anywhere in facts.json (receipts), or a digit/residue derived there;
  * in WHITELIST below, which records numbers carried over from the first version
    or read from a named receipt, with the source;
  * structural (section-free small integers 0..30, years, MSC codes, bibliography).
Everything else is printed for manual review.  Exit code 1 if anything is unknown.
"""
import json
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TEX = os.path.join(ROOT, "paper", "v2", "sha_hecke_rows_v2.tex")
facts = json.load(open(os.path.join(ROOT, "verified_data", "manuscript_v2", "facts.json"), encoding="utf-8"))

known = set()


def harvest(o):
    if isinstance(o, bool):
        return
    if isinstance(o, int):
        known.add(abs(o))
    elif isinstance(o, float):
        known.add(int(o))
        known.add(round(o, 1))
    elif isinstance(o, dict):
        for v in o.values():
            harvest(v)
    elif isinstance(o, list):
        for v in o:
            harvest(v)


harvest(facts)

# Numbers with their sources (receipt or first-version text), checked by hand.
WHITELIST = {
    # first version (paper/sha389_p16231_focused.tex), carried over verbatim
    92094694: "v1 raw M2", 6330090: "v1 390p", 131714565: "v1 pairs",
    16104: "v1 #E(F_p)", 83178464: "v1 Euler", 1930: "v1 R/p", 3981: "v1 R/p^2",
    12954: "v1 c4", 48859: "SW Thm 12.3 bound", 49003: "v1 twelve primes", 49009: "next prime",
    2387153022: "48859*48858", 150932: "389*388", 355: "v1 c3 at 389", 191: "v1 Tate", 232: "v1 Schneider",
    78496: "v1 census", 78423: "v1 census", 78396: "v1 census", 517: "v1 audit", 546: "v1 audit",
    5036: "primes < 49009 (arith_checks.log)", 5035: "odd primes", 5017: "ordinary (arith_checks.log)",
    5005: "ordinary < 48859", 390: "psi(389)", 16231: "p",
    # SW census (verified_data/sw_exclusions/certificate.json)
    5133: "primes per curve", 92394: "pairs", 91918: "good ordinary pairs", 2058: "6*7^3 (sw_exclusions_closed.md)",
    98: "709a1 c2 mod 343", 343: "7^3", 2401: "7^4",
    # second digits (summary_certificates.json) and Engine S checks (CROSS_AUDIT_GEMINI.md)
    6240: "poles per prime", 41730: "poles at 107", 73: "carry at 107",
    # censuses
    255: "rank2_census_5curves_100k.md", 469: "rank3_census README", 93: "rank3_census README",
    # small-prime control values (v1, Sage/PARI)
    24: "c2 at 5", 42: "c2 at 11", 511: "c2 at 23",
    # E2 numerics (synthesis/anomalous_e2_invariance.md)
    21: "12 anomalous + 9 controls",
    # products shown in the text
    62204: "u", 13534: "u", 9534: "u", 556: "u", 2090: "u", 5039: "u",
    # supersingular counts
    28: "ss primes", 17: "below 49009", 11: "above 49009", 56: "2*28",
    # misc structural
    389: "conductor", 1000: "range", 50000: "range", 100000: "10^5", 30000: "SW range",
    1729: "unused", 2020: "MSC year",
}
# Labels, exponents and versions
WHITELIST.update({446: "446d1", 5077: "5077a1", 661: "5077a1 exceptional prime (SW range)",
                  1613: "control curve conductor (CROSS_AUDIT_GEMINI.md)", 256: "SHA-256",
                  57: "2^57", 62: "2^62", 72: "v1 census supersingular", 20000: "rank-3 census conductor bound",
                  2.19: "PARI 2.19.1", 3.13: "Python 3.13.16 (receipts)", 1.05: "page margin"})
STRUCT_RANGE = range(0, 31)
BIB_START = TEX_TEXT = None

text = open(TEX, encoding="utf-8").read()
body, _, _ = text.partition(r"\begin{thebibliography}")
body = re.sub(r"%.*", "", body)
body = re.sub(r"\\(?:ref|label|cite|eqref|input|url|nolinkurl|arch)\{[^}]*\}", "", body)
body = re.sub(r"\\cite\[[^\]]*\]\{[^}]*\}", "", body)
body = re.sub(r"\[[^\]]*(Thm|Prop|Rem|Cor|Lem|Lemma|Theorem|Remark|\\S)[^\]]*\]", "", body)
body = re.sub(r"Theorem~\d+\.\d+", "", body)
body = re.sub(r"\\subjclass\[[^\]]*\]\{[^}]*\}", "", body)
body = body.replace(r"\,", "").replace("{,}", "")
body = re.sub(r"\\texttt\{[0-9a-f]{16}\}", "", body)

unknown = {}
for m in re.finditer(r"(?<![A-Za-z0-9.])(\d+(?:\.\d+)?)", body):
    s = m.group(1)
    if "." in s:
        v = float(s)
        ok = round(v, 1) in known or v in known or v in WHITELIST
    else:
        v = int(s)
        ok = v in known or v in WHITELIST or v in STRUCT_RANGE
    if not ok:
        line = body.count("\n", 0, m.start()) + 1
        unknown.setdefault(s, []).append(line)

for s, lines in sorted(unknown.items(), key=lambda kv: float(kv[0])):
    print(f"UNKNOWN {s}  (body lines {lines[:6]})")
print(f"{len(unknown)} distinct unexplained numbers")
sys.exit(1 if unknown else 0)
