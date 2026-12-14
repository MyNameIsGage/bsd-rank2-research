"""Extract every number printed in the v2 manuscript tables from the repository receipts.

Run from the repository root:

    python -B verified_data/manuscript_v2/extract.py

Writes
  verified_data/manuscript_v2/facts.json   flat record of every value used
  paper/v2/tables/*.tex                     LaTeX table bodies (\\input by the manuscript)

Nothing here is computed from scratch except elementary arithmetic on the
receipt values (residues c/p^v mod p, products u*p, counts over census CSVs).
Every derived value is cross-checked against the value the receipt itself
records, and the script stops on the first disagreement.
"""
from __future__ import annotations

import csv
import glob
import hashlib
import json
import re
import os
import sys
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT = os.path.join(ROOT, "verified_data", "manuscript_v2")
TABLES = os.path.join(ROOT, "paper", "v2", "tables")


def path(*parts: str) -> str:
    return os.path.join(ROOT, *parts)


def load(*parts: str):
    with open(path(*parts), encoding="utf-8") as fh:
        return json.load(fh)


def check(cond: bool, msg: str) -> None:
    if not cond:
        sys.exit(f"CHECK FAILED: {msg}")


def sha256_file(*parts: str) -> str:
    h = hashlib.sha256()
    with open(path(*parts), "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def num(n: int) -> str:
    """Group digits with thin spaces as in the manuscript (5 digits or more)."""
    s = str(abs(n))
    if len(s) >= 5:
        groups = []
        while s:
            groups.append(s[-3:])
            s = s[:-3]
        s = "\\,".join(reversed(groups))
    return ("-" if n < 0 else "") + s


def signed(n: int) -> str:
    return f"\\(-{num(-n)}\\)" if n < 0 else num(n)


def vp(n: int, p: int) -> int:
    if n == 0:
        return 10**9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


facts: dict = {}

# ---------------------------------------------------------------------------
# 1. Ordinary rank two: the 24 exclusions with N <= 1000, p < 50000
#    (independent evaluator A, verified_data/sw_exclusions/) and the
#    generalized Hecke-row engine B (experiments/hecke_row_general/).
# ---------------------------------------------------------------------------
sw = load("verified_data", "sw_exclusions", "certificate.json")
arith = {(r["curve"], r["p"]): r for r in load("verified_data", "sw_exclusions", "arithmetic.json")}
check(len(sw["qualified_pairs"]) == 24, "24 qualified pairs")
facts["sw_census"] = {k: sw[k] for k in ("conductor_max", "prime_bound_exclusive", "curves",
                                        "primes_per_curve", "enumerated_pairs", "good_ordinary_pairs")}

engine_b = {}
for f in sorted(glob.glob(path("experiments", "hecke_row_general", "results", "*", "certificate_*.json"))):
    d = json.load(open(f, encoding="utf-8"))
    engine_b[(d["curve"], d["p"])] = d

rank2_rows = []
for q in sw["qualified_pairs"]:
    curve, p = q["curve"], q["p"]
    ev = load("verified_data", "sw_exclusions", "evaluator", f"{curve}_{p}.json")
    a = arith[(curve, p)]
    v = q["v_c2"]
    check(v == q["v_reg_gamma"], f"{curve}/{p}: v(c2)=v(R)")
    c = q["c2_mod_p_to_precision"]
    u = (c // p**v) % p
    check(c % p**v == 0 and u != 0, f"{curve}/{p}: unit part")
    check(ev["a_p"] == a["a_p"], f"{curve}/{p}: a_p evaluator vs arithmetic")
    inert = a["inertia_prime_delta_valuation_kodaira"]
    frob = a["frobenius_prime_trace_discriminant"]
    check(inert[1] % p != 0, f"{curve}/{p}: p does not divide ord_ell(Delta)")
    check(pow(frob[2] % p, (p - 1) // 2, p) == p - 1, f"{curve}/{p}: Frobenius discriminant nonsquare")
    check(a["torsion_order"] == 1 and a["tamagawa_valuation"] == 0 and a["euler_factor_valuation"] == 0,
          f"{curve}/{p}: torsion/Tamagawa/Euler units")
    row = dict(curve=curve, p=p, a_p=a["a_p"], v=v, u=u, ell=inert[0], ell_prime=frob[0],
               ell_prime_disc=frob[2], sw11=(p < 1000), engine_b=False)
    b = engine_b.get((curve, p))
    if b is not None:
        cb = b["section_3_4_paired"]["c2_full_mod_p2"]
        check(cb == b["section_3_5_raw_moments"]["c2_full_mod_p2"], f"{curve}/{p}: B paired = B raw")
        check(cb == q["c2_mod_p2"], f"{curve}/{p}: engine A = engine B mod p^2")
        row["engine_b"] = True
    rank2_rows.append(row)

for key in [("433a1", 78467), ("643a1", 91513)]:
    b = engine_b[key]
    curve, p = key
    c = b["section_3_4_paired"]["c2_full_mod_p2"]
    check(c == b["section_3_5_raw_moments"]["c2_full_mod_p2"], f"{key}: paired = raw")
    check(b["section_3_5_raw_moments"]["moment_j_mod_p2"] == 0, f"{key}: M1 = 0")
    pc = b["pari_certificate"]
    check(pc["v_R_gamma"] == 1 and vp(c, p) == 1, f"{key}: valuations")
    check(pc["Tam_eul_R_mod_p2"] == c, f"{key}: Tam*eps*R = c2 mod p^2")
    u = (c // p) % p
    wit = pc["lemma22_nonsplit_frobenius_witness"]
    mult = [w for w in pc["lemma22_multiplicative_witnesses"] if w["ord_ell_Delta"] % p != 0]
    check(wit["legendre_mod_p"] == -1 and pow(wit["disc"] % p, (p - 1) // 2, p) == p - 1, f"{key}: witness")
    rank2_rows.append(dict(curve=curve, p=p, a_p=b["rows_cache"]["a_p"], v=1, u=u,
                           ell=mult[0]["ell"], ell_prime=wit["ell"], ell_prime_disc=wit["disc"],
                           sw11=False, engine_b=True, engine_a=False))
for r in rank2_rows:
    r.setdefault("engine_a", True)
facts["rank2_exceptional"] = rank2_rows

# Full receipts for the two large primes (quoted in the text).
facts["rank2_large"] = {}
for key in [("433a1", 78467), ("643a1", 91513), ("446d1", 3001), ("563a1", 4723), ("563a1", 15773),
            ("571b1", 4211)]:
    b = engine_b[key]
    facts["rank2_large"][f"{key[0]}/{key[1]}"] = dict(
        c2_full_mod_p2=b["section_3_4_paired"]["c2_full_mod_p2"],
        paired_discs=b["section_3_4_paired"]["paired_unit_discs"],
        raw_discs=b["section_3_5_raw_moments"]["full_unit_discs"],
        paired_sec=b["section_3_4_paired"]["integration_sec"],
        raw_sec=b["section_3_5_raw_moments"]["integration_sec"],
        total_sec=b["total_elapsed_sec"],
        rows_verified=b["rows_cache"]["hecke_rows_verified"],
        psi_N=b["psi_N"],
        gp_paths=b["rows_cache"]["gp_path_spotchecks"],
        cache_bytes=b["rows_cache"]["cache_bytes"],
        cache_sha256=b["rows_cache"]["cache_sha256"],
        R_gamma_mod_p3=b["pari_certificate"]["R_gamma_mod_p3"],
        euler_sq_mod_p2=b["pari_certificate"]["euler_sq_mod_p2"],
        alpha_mod_p2=b["pari_certificate"]["alpha_mod_p2"],
        bsd_quotient_mod_p=b["proposition_2_1_verdict"]["bsd_quotient_mod_p"],
        c_source_sha256=b.get("c_source_sha256"),
    )

# ---------------------------------------------------------------------------
# 2. Rank three
# ---------------------------------------------------------------------------
rank3_rows = []
for key in [("18562c1", 1553), ("16811a1", 2909), ("18745a1", 21433)]:
    b = engine_b[key]
    curve, p = key
    c = b["section_3_4_paired"]["c3_full_mod_p2"]
    raw = b["section_3_5_raw_moments"]
    check(c == raw["c3_full_mod_p2"], f"{key}: paired = raw")
    check(raw["moment_j_mod_p2"] == 0 and raw["moment_j2_mod_p2"] == 0, f"{key}: M1 = M2 = 0")
    pc = b["pari_certificate"]
    check(pc["v_R_gamma"] == 1 and vp(c, p) == 1, f"{key}: valuations")
    check(pc["Tam_eul_R_mod_p2"] == c, f"{key}: Tam*eps*R = c3 mod p^2")
    check(b["proposition_2_1_verdict"]["bsd_quotient_mod_p"] == 1, f"{key}: BSD quotient")
    wit = pc["lemma22_nonsplit_frobenius_witness"]
    check(pow(wit["disc"] % p, (p - 1) // 2, p) == p - 1, f"{key}: witness nonsquare")
    mult = [w for w in pc["lemma22_multiplicative_witnesses"] if w["ord_ell_Delta"] == 1]
    tab = load("experiments", "hecke_row_general", "tables", f"manin_table_{curve}.json")
    check(tab["c_inf"] == b["c_inf"] and tab["tamagawa"] == b["tamagawa"], f"{key}: table metadata")
    rank3_rows.append(dict(
        curve=curve, N=b["level"], p=p, a_p=b["rows_cache"]["a_p"], c_inf=b["c_inf"], tam=b["tamagawa"],
        den=tab["common_denominator"], psi_N=b["psi_N"], u=(c // p) % p, c3_full_mod_p2=c,
        R_unit_mod_p=(pc["R_gamma_mod_p3"] // p) % p, euler_mod_p=pc["euler_sq_mod_p2"] % p,
        ell=mult[0]["ell"], ell_prime=wit["ell"], ell_prime_disc=wit["disc"],
        paired_discs=b["section_3_4_paired"]["paired_unit_discs"],
        raw_discs=raw["full_unit_discs"], total_sec=b["total_elapsed_sec"],
        cache_bytes=b["rows_cache"]["cache_bytes"], cache_sha256=b["rows_cache"]["cache_sha256"],
        rows_verified=b["rows_cache"]["hecke_rows_verified"], gp_paths=b["rows_cache"]["gp_path_spotchecks"],
        disc=b["discriminant"], basis=b["basis"], model=b["model"]))
    # BSD prediction: c3 = Tam * eps * R mod p^2  =>  u = Tam*eps*(R/p) mod p
    r = rank3_rows[-1]
    check(r["u"] == (r["tam"] * r["euler_mod_p"] * r["R_unit_mod_p"]) % p, f"{key}: u = Tam eps R/p")
facts["rank3"] = rank3_rows

# Small-prime audits (all methods agree mod p^2)
audits = {}
for f in sorted(glob.glob(path("experiments", "hecke_row_general", "results", "audit", "audit_*_small_primes.json"))):
    d = json.load(open(f, encoding="utf-8"))
    rows = {}
    for p, r in d["results"].items():
        check(r.get("all_methods_exact_match_mod_p2", False), f"audit {d['curve']}/{p}")
        key = "c3_full_mod_p2" if "c3_full_mod_p2" in r["paired"] else "c2_full_mod_p2"
        rows[int(p)] = r["paired"][key]
    audits[d["curve"]] = rows
facts["small_prime_audits"] = audits

# ---------------------------------------------------------------------------
# 3. Supersingular 389a1
# ---------------------------------------------------------------------------
ss = load("experiments", "supersingular_389a1", "gemini_results", "summary_certificates.json")
check(ss["total_primes_certified"] == 28 and len(ss["certificates"]) == 28, "28 ss primes")
ss_rows = []
for c in ss["certificates"]:
    p = c["p"]
    check(c["c2_plus_mod_p"] % p != 0 and c["c2_minus_mod_p"] % p != 0, f"ss {p}: units")
    if c["c2_plus_mod_p2"] is not None:
        check(c["c2_plus_mod_p2"] % p == c["c2_plus_mod_p"], f"ss {p}: plus digits")
    if c["c2_minus_mod_p2"] is not None:
        check(c["c2_minus_mod_p2"] % p == c["c2_minus_mod_p"], f"ss {p}: minus digits")
    check(pow(c["witness_disc"] % p, (p - 1) // 2, p) == p - 1, f"ss {p}: witness")
    check(all(c["bsd_diagnostic_check"].values()), f"ss {p}: diagnostic")
    per = load("experiments", "supersingular_389a1", "gemini_results", f"cert_389a1_p{p}.json")
    ss_rows.append(dict(p=p, plus=c["c2_plus_mod_p"], minus=c["c2_minus_mod_p"],
                        plus2=c["c2_plus_mod_p2"], minus2=c["c2_minus_mod_p2"],
                        ell_prime=c["witness_q"], disc=c["witness_disc"],
                        wall=c["total_wall_sec"], receipt=c["receipt_sha256"],
                        below=c["below_49009"]))
facts["supersingular"] = dict(rows=ss_rows, manin_sha256=ss["manin_sha256"],
                              total_wall_sec=ss["total_wall_sec_sum"], summary_sha256=ss["summary_sha256"],
                              summary_file_sha256=sha256_file("experiments", "supersingular_389a1",
                                                              "gemini_results", "summary_certificates.json"))
census_ss = load("experiments", "supersingular_389a1", "gemini_results", "census_ss_primes_389a1.json")
facts["supersingular"]["census_keys"] = list(census_ss.keys()) if isinstance(census_ss, dict) else len(census_ss)

# ---------------------------------------------------------------------------
# 4. Regulator censuses
# ---------------------------------------------------------------------------
cs = load("experiments", "rank2_census", "results", "census_summary.json")
r2c = []
for curve in ["433a1", "446d1", "563a1", "571b1", "643a1"]:
    d = cs[curve]
    vc = d["valuation_counts"]
    anom = d["anomalous_primes"]
    r2c.append(dict(curve=curve, good_ordinary=d["good_ordinary_total"], supersingular=d["supersingular_count"],
                    anomalous=d["good_ordinary_anomalous"],
                    anom_vm1=sum(1 for a in anom if a["valuation"] == -1),
                    anom_vm2=sum(1 for a in anom if a["valuation"] == -2),
                    v0=vc.get("0", 0), v1=vc.get("1", 0),
                    exceptional=[e["q"] for e in d["exceptional_primes"]]))
    check(d["good_ordinary_total"] == d["good_ordinary_nonanomalous"] + d["good_ordinary_anomalous"],
          f"{curve}: ordinary split")
    check(sum(vc.values()) == d["good_ordinary_total"], f"{curve}: valuation counts sum")
facts["rank2_census_100k"] = r2c

r3c = []
for curve in ["11197a1", "11642a1", "12279a1", "13766a1", "16811a1", "18097b1", "18562c1", "18745a1"]:
    rows = list(csv.DictReader(open(path("verified_data", "rank3_census", f"census_{curve}.csv"), encoding="utf-8")))
    cls = Counter(r["class"] for r in rows)
    hits = [int(r["q"]) for r in rows if r["class"] == "ordinary" and r["v_R"] not in ("", "None")
            and int(r["v_R"]) >= 1]
    anom = [r for r in rows if r["class"] == "anomalous"]
    r3c.append(dict(curve=curve, classes=dict(cls), exceptional=hits,
                    anomalous_v=dict(Counter(r["v_R"] for r in anom))))
facts["rank3_census_100k"] = r3c


# ---------------------------------------------------------------------------
# 5. LaTeX tables
# ---------------------------------------------------------------------------
os.makedirs(TABLES, exist_ok=True)


def write(name: str, body: str) -> None:
    with open(os.path.join(TABLES, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("% Generated by verified_data/manuscript_v2/extract.py -- do not edit by hand.\n")
        fh.write(body)


# Rank two exceptional pairs, two columns.
lines = []
rows = sorted(rank2_rows, key=lambda r: (int(r["curve"][:-2]), r["curve"], r["p"]))
for r in rows:
    mark = ""
    if r["engine_a"] and r["engine_b"]:
        mark = "A, B"
    elif r["engine_b"]:
        mark = "B"
    else:
        mark = "A"
    if r["sw11"]:
        mark += "$^\\ast$"
    lines.append(f"{r['curve']} & {num(r['p'])} & {signed(r['a_p'])} & {r['v']} & {num(r['u'])} & "
                 f"{r['ell']} & {r['ell_prime']} & {mark}\\\\")
write("rank2_exceptional.tex", "\n".join(lines) + "\n")
facts_count_rank2 = len(rows)

# Rank three
lines = []
for r in rank3_rows:
    lines.append(f"{r['curve']} & {num(r['N'])} & {num(r['p'])} & {signed(r['a_p'])} & {r['c_inf']} & "
                 f"{r['tam']} & {r['den']} & {num(r['u'])} & {num(r['R_unit_mod_p'])} & 1 & "
                 f"{r['ell']} & {r['ell_prime']}\\\\")
write("rank3.tex", "\n".join(lines) + "\n")

# Supersingular, two half-width blocks of 14 rows side by side.
def ss_cell(r):
    p2 = ""
    if r["plus2"] is not None or r["minus2"] is not None:
        p2 = "$^\\dagger$"
    return (f"{num(r['p'])}{p2} & {num(r['plus'])} & {num(r['minus'])} & {r['ell_prime']}")


half = len(ss_rows) // 2
lines = []
for i in range(half):
    lines.append(ss_cell(ss_rows[i]) + " & " + ss_cell(ss_rows[i + half]) + "\\\\")
write("supersingular.tex", "\n".join(lines) + "\n")

# Rank two census (five curves)
lines = []
for r in r2c:
    exc = ", ".join(num(q) for q in r["exceptional"])
    anom = f"{r['anomalous']} ({r['anom_vm2']}, {r['anom_vm1']})"
    lines.append(f"{r['curve']} & {num(r['good_ordinary'])} & {r['supersingular']} & {anom} & {exc}\\\\")
write("rank2_census.tex", "\n".join(lines) + "\n")

# Rank three census
lines = []
for r in r3c:
    cl = r["classes"]
    exc = ", ".join(num(q) for q in r["exceptional"]) or "--"
    lines.append(f"{r['curve']} & {num(cl.get('ordinary', 0))} & {cl.get('anomalous', 0)} & "
                 f"{cl.get('supersingular', 0)} & {exc}\\\\")
write("rank3_census.tex", "\n".join(lines) + "\n")

# Small-prime audits
lines = []
order = ["433a1", "446d1", "563a1", "571b1", "643a1", "5077a1", "16811a1", "18562c1", "18745a1"]
for curve in order:
    rows_a = audits[curve]
    cells = ", ".join(f"{rows_a[p]}" for p in sorted(rows_a))
    ps = ", ".join(str(p) for p in sorted(rows_a))
    rank = 3 if curve in ("5077a1", "16811a1", "18562c1", "18745a1") else 2
    lines.append(f"{curve} & {rank} & {ps} & {cells}\\\\")
write("audits.tex", "\n".join(lines) + "\n")

# Twelve primes 48859..49003 for 389a1: c2 and a_q from the c2_mod_q receipts;
# R_gamma, Euler factor and witness recomputed from the curve by twelve_check.gp
# (whose log must report zero failures).  The row list in twelve_check.gp is
# compared with the receipts here, so a typo in either place fails.
twelve = {}
for rel in (("verified_data", "determinant_and_sw_claude_audit", "c2_mod_q.json"),
            ("verified_data", "length4_and_sw_claude_audit", "c2_mod_q.json"),
            ("verified_data", "frontier_heegner_and_twists", "c2_mod_q.json")):
    for r in load(*rel):
        if 48859 <= r["q"] <= 49003:
            check(r["terms"] == r["q"] * (r["q"] - 1), f"term count at {r['q']}")
            check(r["sum_bins"] == 0, f"bin sum at {r['q']}")
            twelve[r["q"]] = r
check(sorted(twelve) == [48859, 48869, 48871, 48883, 48889, 48907, 48947, 48953, 48973, 48989, 48991, 49003],
      "twelve receipts")
gp_src = open(path("verified_data", "manuscript_v2", "twelve_check.gp"), encoding="utf-8").read()
gp_rows = re.findall(r"\[(\d+),(-?\d+),(\d+),(\d+),(\d+),(\d+)\]", re.search(r"T = (\[\[.*?\]\]);", gp_src).group(1))
log_text = open(path("verified_data", "manuscript_v2", "twelve_check.log"), encoding="utf-8").read()
check("failures = 0" in log_text, "twelve_check.log does not report zero failures")
lines = []
facts["twelve"] = []
for q, a, c2, R, eps, l2 in (tuple(map(int, r)) for r in gp_rows):
    rec = twelve[q]
    check(rec["a_q"] == a and rec["c2_mod_q"] == c2, f"twelve-prime receipt mismatch at {q}")
    check(c2 % q == (eps * R) % q, f"BSD quotient at {q}")
    facts["twelve"].append(dict(q=q, a_q=a, c2=c2, R=R, eps=eps, ell_prime=l2, terms=rec["terms"]))
    lines.append(f"{num(q)} & {signed(a)} & {c2} & {R} & {eps} & 1 & {l2}\\\\")
check(len(lines) == 12, "twelve rows")
write("twelve.tex", "\n".join(lines) + "\n")

# The prime 16231 (first version), from its certificate
c16 = load("verified_data", "prime16231", "certificate_16231.json")
check(c16["weighted_sum_mod_p2"] == 9534 * 16231, "16231 c2")
check((c16["coarse"] + 16231 * c16["correction_mod_p"]) % 16231**2 == c16["weighted_sum_mod_p2"], "16231 split")
facts["prime16231"] = {k: c16[k] for k in ("alpha_mod_p2", "coarse", "correction_mod_p", "weighted_sum_mod_p2")}

# Row-table digests and run times of Engine B
lines = []
for key, r in facts["rank2_large"].items():
    curve, p = key.split("/")
    check(r["bsd_quotient_mod_p"] == 1, f"BSD quotient not 1 at {key}")
    lines.append((curve, int(p), r["cache_bytes"], r["cache_sha256"], r["total_sec"]))
for r in rank3_rows:
    lines.append((r["curve"], r["p"], r["cache_bytes"], r["cache_sha256"], r["total_sec"]))
rank3_names = {r["curve"] for r in rank3_rows}
lines.sort(key=lambda x: (x[0] in rank3_names, x[1]))
body = "\n".join(f"{c} & {num(p)} & {num(b)} & \\texttt{{{h[:16]}}} & {s:.1f}\\\\" for c, p, b, h, s in lines)
write("hashes.tex", body + "\n")

# Macros quoted in the appendix
import subprocess
data_rev = subprocess.run(["git", "rev-parse", "16a25d7"], capture_output=True, text=True,
                          cwd=path()).stdout.strip()
check(len(data_rev) == 40, "data revision not found")
write("macros.tex", "\n".join([
    f"\\newcommand{{\\repocommit}}{{{data_rev}}}",
    f"\\newcommand{{\\ssmanin}}{{{ss['manin_sha256'][:16]}\\ldots}}",
]) + "\n")

with open(os.path.join(OUT, "facts.json"), "w", encoding="utf-8", newline="\n") as fh:
    json.dump(facts, fh, indent=1, sort_keys=False)

print(f"rank-2 exceptional rows: {facts_count_rank2}")
print(f"rank-3 rows: {len(rank3_rows)}; supersingular rows: {len(ss_rows)}")
print("all receipt cross-checks passed; facts.json and tables written")
