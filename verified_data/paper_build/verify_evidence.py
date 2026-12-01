"""Reconcile manuscript claims against archived rows, bins and execution transcripts.

Run with Python 3.10+ from any directory. Without --write the result must match
the adjacent evidence.json. Pass --manuscript PATH to also check the LaTeX labels.
No PARI/GP, Lean, modular-symbol evaluations or new prime searches are run here.
"""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
DATA = HERE.parent
ROOT = DATA.parent
BASELINE = "d420391343ceaa8b7249b99f3558dd592682fbab98d3fc501688b70386b1beb6"
# Each entry describes how the manuscript uses the historical result, including
# qualifications where the archived ledger entry made a stronger inference.
COVERAGE = {
    "389a1-ribet-2026-11-30": ("obstructions", "Nine Ribet tests, three exact full levels and the central-involution obstruction."),
    "389a1-ribet-2026-11-30-safe-stop": ("obstructions", "Incomplete level 214033 checkpoint and six undetermined full characteristic-zero ranks."),
    "389a1-16231-coefficient-2026-11-30": ("cyclo", "Full-real-period quadratic coefficient and the fixed-prime Stein–Wuthrich bound."),
    "389a1-adjoint-and-mixed-derivative-2026-11-30": ("obstructions", "Adjoint cups land in degree two. Two bare singular images vanish in the tested characteristics."),
    "389a1-lifting-and-single-second-derivative-2026-11-30": ("obstructions", "Local lifting obstruction and failure of the single quadratic derivative to be finite at q in three rows."),
    "389a1-paired-q-cancellation-2026-11-30": ("witness", "Paired local cancellation and the role of the full Euler-system comparison in a fixed-prime deduction."),
    "ota-rubin-reciprocity-and-sha9-audit-2026-11-30": ("witness", "Nonzero tame moment implication and the four zero controls on the Sha[3] benchmark."),
    "389a1-split-prime-mt-converse-2026-11-30": ("witness", "Fixed-prime witness converse with its hypotheses, and Kummer-pairing interpretation of the weighted discriminant."),
    "389a1-adjoint-direct-division-and-bare-two-prime-2026-11-30": ("obstructions", "Direct division checks and the strengthened vanishing argument for two bare first derivatives."),
    "389a1-mt-converse-independent-audit-2026-11-30": ("witness", "Independent finite replays and the distinction between positive witness density and an exact leading coefficient."),
    "sw-rank2-regulator-exclusions-N1000-p50000-2026-11-30": ("census", "The 18-curve census and precision of the 24 positive-valuation exclusions."),
    "refined-mt-good-split-three-curves-2026-11-30": ("curves", "Three component-period normalizations and failure of the bare factor on the Sha_an=9 curve."),
    "independent-w-test-389a1-q7-and-2045c1-2026-11-30": ("curves", "The extended 389a1 census at 7 and the pre-registered 2045c1 experiment."),
    "gemini-equation-star-audit-and-sha4-sha9-extension-2026-11-30": ("unit", "The 201 finite congruences, the oriented scalar at five primes on 389a1 and the open general comparison."),
    "claude-uniformity-lemma-audit-and-blind-rank2-split-prime-test-2026-11-30": ("wall", "Independent sample coverage, two blind curve summaries and the distinction between length-two nonvanishing and singleton normalization."),
    "split-prime-lean-witness-audit-2026-11-30": ("lean", "Conditional witness implication, determinant algebra and archived axiom/build receipts."),
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def load_json(name):
    return json.loads((DATA / name).read_bytes())


def csv_rows(name):
    with (DATA / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream)


def json_lines(name):
    return [json.loads(line) for line in (DATA / name).read_bytes().splitlines()]


def primes_through(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = b"\x00\x00"
    for d in range(2, isqrt(n) + 1):
        if sieve[d]:
            sieve[d*d::d] = bytes(len(range(d*d, n + 1, d)))
    return [p for p in range(2, n + 1) if sieve[p]]


def valuation(x, p):
    require(x > 0, f"valuation needs a nonzero known digit at {p}")
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def ledger_coverage(manuscript):
    # Pin the baseline prefix while allowing later work to append ledger entries.
    lines = (ROOT / "ledger.jsonl").read_bytes().replace(b"\r\n", b"\n").splitlines(keepends=True)[:16]
    digest = hashlib.sha256(b"".join(lines)).hexdigest()
    require(digest == BASELINE, "16-entry ledger baseline digest changed")
    ledger = {r["id"]: r for r in map(json.loads, lines)}
    require(len(ledger) == 16 and ledger.keys() == COVERAGE.keys(), "ledger coverage")
    sections = {s for s, _ in COVERAGE.values()}
    require(sections == set("obstructions cyclo census witness unit curves lean wall".split()), "section mapping")
    if manuscript is not None:
        labels = re.findall(r"\\label\{(sec:[^}]+)\}", manuscript.read_text(encoding="utf8"))
        wrong = sorted(s for s in sections if labels.count("sec:" + s) != 1)
        require(not wrong, f"missing or duplicate manuscript sections: {wrong}")
    return ledger, {"entries": 16, "sha256_first_16_lines_lf": digest, "crosswalk": {
        key: {"section": "sec:" + section, "claim": claim} for key, (section, claim) in COVERAGE.items()}}


def fixed_prime(ledger):
    p = 16231
    m = p*p
    cert = load_json("prime16231/certificate_16231.json")
    require((cert["p"], cert["generator"], cert["precision_modulus"], cert["full"]) == (p, 1+p, m, True),
            "fixed-prime normalization")
    parts = cert["pieces"]
    end = 1
    for first, last, coarse, correction, total in parts:
        require(first == end < last and (coarse + p*correction) % m == total, f"quadrature block {first}")
        end = last
    residue = sum(row[4] for row in parts) % m
    require(end == cert["half_range_end_exclusive"] == (m+1)//2, "quadrature interval")
    require(sum(row[2] for row in parts) % m == cert["coarse"] == 34442182, "coarse moment")
    require(sum(row[3] for row in parts) % p == cert["correction_mod_p"] == 7412, "moment correction")
    require(residue == cert["weighted_sum_mod_p2"] == ledger["residue"] == 9534*p and
            ledger["absolute_modulus"] == m and valuation(residue, p) == 1, "fixed-prime residue")
    cache = (DATA / "prime16231/rows_16231.bin").read_bytes()
    require(hashlib.sha256(cache).hexdigest() == cert["cache_sha256"], "Hecke cache digest")
    return {"p": p, "modulus": m, "blocks": len(parts), "residue": residue, "unit_mod_p": residue // p,
            "valuation": 1, "archived_cache_sha256": cert["cache_sha256"]}


def regulator_census(primes):
    name = "uniformity_lemma/census/"
    anomalous = {r["q"]: r for r in load_json(name + "anomalous.json")}
    reductions, valuations = Counter(), Counter()
    positive = []
    for p, row in zip(primes[2:], csv_rows(name + "regulators.csv"), strict=True):
        a = int(row["a_q"])
        kind = "bad" if p == 389 else "supersingular" if a % p == 0 else "anomalous" if (1-a) % p == 0 else "ordinary"
        require(int(row["q"]) == p and row["reduction"] == kind, f"census prime or reduction {p}")
        reductions[kind] += 1
        if kind in ("supersingular", "bad"):
            require(row["valuation"] == "", f"ordinary valuation at {p}")
            continue
        modulus = p**int(row["modulus_exponent"])
        if kind == "anomalous":
            heights = anomalous[p]["scaled_gram_at_lift_0"]
        else:
            heights = [int(row[col]) for col in ("height_P", "height_Q", "height_PplusQ")]
        x, y, z = heights
        det = (x*y - ((z-x-y)*pow(2, -1, modulus))**2) % modulus
        v = valuation(det, p) - int(row["scale_exponent"])
        require(det == int(row["R_scaled"]) and v == int(row["valuation"]), f"Gram determinant {p}")
        valuations[v] += 1
        if v > 0:
            positive.append({"q": p, "a_q": a, "valuation": v, "det_mod_q2": det})
    require(reductions == {"ordinary": 78397, "anomalous": 26, "supersingular": 72, "bad": 1}
            and valuations == {0: 78396, -2: 26, 1: 1}, "million-prime counts")
    require(positive == [{"q": 16231, "a_q": 128, "valuation": 1, "det_mod_q2": 1930*16231}], "positive set")
    return {"prime_rows": sum(reductions.values()), "reductions": dict(reductions),
            "ordinary_including_anomalous": sum(valuations.values()), "valuations": dict(valuations), "positive": positive}


def exclusions(primes):
    name = "sw_exclusions/"
    curves = load_json(name + "curves.json")
    small = [p for p in primes if p < 50000]
    keys = ((curve, p) for curve in curves for p in small)
    cert = load_json(name + "certificate.json")
    targets = {(r["curve"], r["p"]): r for r in cert["qualified_pairs"]}
    arithmetic = {(r["curve"], r["p"]): r for r in load_json(name + "arithmetic.json")}
    seen = set()
    ordinary = 0
    values = Counter()
    for (curve, p), row in zip(keys, csv_rows(name + "scan/regulators.csv"), strict=True):
        require((row["curve"], int(row["p"])) == (curve, p), "incomplete curve/prime scan")
        bad = curves[curve]["conductor"] % p == 0
        ss = not bad and int(row["ap"]) % p == 0
        require((row["method"] == "bad") == bad and (row["method"] == "supersingular") == ss, "reduction label")
        if bad or ss:
            continue
        ordinary += 1
        if row["method"] == "ordinary_two_adic":
            require(p == 2 and cert["ordinary_two_adic_valuations"][curve] < 0, "two-adic row")
            continue
        v = int(row["valuation"])
        if v <= 0:
            continue
        key = (curve, p)
        seen.add(key)
        out = targets[key]
        loc = arithmetic[key]
        y = load_json(name + f"evaluator/{curve}_{p}.json")
        scale = 2 * pow(y["component_count"]*y["classical_symbol_denominator"], -1, p*p)
        blocks = y["blocks_first_end_coarse_correction_units"]
        c2 = scale * sum(b[2] + p*b[3] for b in blocks) % (p*p)
        require(c2 == y["c2_mod_p2"] == out["c2_mod_p2"] and y["p"] == p, f"coefficient {key}")
        direct = loc.get("direct_integral")
        k = direct["precision"] if direct else 2
        digit = direct["coefficients_mod_p_to_precision"][2] if direct else c2
        require(0 < digit < p**k and digit % (p*p) == c2 and digit == out["c2_mod_p_to_precision"]
                and k == out["precision"] and valuation(digit, p) == v == out["v_reg_gamma"] == out["v_c2"]
                and loc["euler_factor_valuation"] == loc["tamagawa_valuation"] == out["sha_order_v_upper_bound"] == 0,
                f"Stein–Wuthrich valuation inputs {key}")
        values[v] += 1
    require(len(curves) == 18 and len(small) == 5133 and ordinary == cert["good_ordinary_pairs"] == 91918
            and seen == set(targets) == set(arithmetic) and len(cert["qualified_pairs"]) == 24
            and values == {1: 23, 2: 1}, "24 exclusions")
    hard = targets["709a1", 7]
    require((hard["precision"], hard["c2_mod_p_to_precision"]) == (3, 98), "709a1 precision")
    return {"curves": len(curves), "curve_prime_rows": len(curves)*len(small), "good_ordinary": ordinary,
            "positive": len(seen), "valuation_counts": dict(values), "709a1_at_7": {"precision": 3, "residue": 98}}

def inverse_quadratic(bins, q):
    require(len(bins) == q and sum(bins) % q == 0, f"constant moment at q={q}")
    require(sum((-i % q)*x for i, x in enumerate(bins)) % q == 0, f"linear moment at q={q}")
    return sum(comb(-i % q, 2)*x for i, x in enumerate(bins))


def three_curves():
    # The factors are period components, analytic Sha order, Tamagawa product
    # and torsion order. The rows test a numerical prediction using these inputs.
    inputs = {"389a1": (2, 1, 1, 1), "194040.cu1": (2, 4, 4, 2), "53295337.a1": (1, 9, 1, 1)}
    bins = {}
    for q in (5, 7, 11, 13):
        for row in json_lines(f"refined_mt/389/moments-{q}.jsonl"):
            bins["389a1", q, row["r"]] = row["bins"]
    for curve, path in [("194040.cu1", "194040/bins"), ("53295337.a1", "53295337/moments")]:
        for row in load_json(f"refined_mt/{path}.json")["rows"]:
            if row["q"] in (5, 7):
                bins[curve, row["q"], row["r"]] = row["bins"]
    audit = load_json("equation_star_audit/audit_receipt.json")["rows"]
    independent, dependent, bare_fails = Counter(), Counter(), Counter()
    seen = set()
    for row in audit:
        curve, q, r = key = (row["curve"], row["q"], row["r"])
        require(key not in seen and (r-1) % (q*q) == 0, f"duplicate or ineligible row {key}")
        seen.add(key)
        h = inverse_quadratic(bins[key], q) % q
        w2 = row["w"]**2 % q
        c_inf, s, c, tors = inputs[curve]
        require(h == row["h"] and (h*tors**2 + c_inf*s*c*w2) % q == 0, f"component-period prediction {key}")
        require((row["J"]*row["d"] == row["card"]) and ((w2 == 0) == (row["J"] % q == 0)), f"index {key}")
        if w2:
            (a, b), (d, e) = row["H"]
            det = (a*e-b*d) % q
            require(det == row["detH"] and row["J"]*det % q == w2, f"strict determinant {key}")
            independent[curve] += 1
            bare_fails[curve] += (h + 2*s*w2) % q != 0
        else:
            dependent[curve] += 1
    require(seen == set(bins) and independent == {"389a1": 80, "194040.cu1": 40, "53295337.a1": 40}
            and dependent == {"389a1": 25, "194040.cu1": 8, "53295337.a1": 8}
            and bare_fails == {"389a1": 0, "194040.cu1": 0, "53295337.a1": 40}, "three-curve totals")
    return {"rows": len(seen), "independent": dict(independent), "dependent": dict(dependent),
            "independent_counterexamples_to_bare_minus_twice_Sha_an": dict(bare_fails)}


def q7_rows(stem, row_files, scan_files, bound, unit, expected):
    directory = "independent_w_test/"
    eligible = [r for f in scan_files for r in load_json(directory + f)["eligible"] if r <= bound]
    observed = set()
    independent = 0
    for f in row_files:
        for row in csv_rows(directory + f):
            r, w = int(row["r"]), int(row["w"])
            require(r not in observed and r <= bound and (r-1) % 49 == 0, f"{stem} row {r}")
            observed.add(r)
            h = inverse_quadratic(json.loads(row["bins"]), 7)
            require(h == int(row["H"]) and h % 7 == int(row["h"]) == unit*w*w % 7
                    and int(row["w2"]) == w*w % 7 and bool(w % 7) == bool(int(row["independent_by_group_dlog"])),
                    f"{stem} quadratic moment or pairing at {r}")
            require(row["ratio"] == (str(unit) if w % 7 else ""), f"{stem} ratio at {r}")
            independent += bool(w % 7)
    counts = (len(observed), independent, len(observed)-independent)
    require(counts == expected and len(eligible) == len(observed) and set(eligible) == observed, f"{stem} census")
    return {"through": bound, "eligible": counts[0], "independent": counts[1], "dependent": counts[2], "unit_mod_7": unit}


def witnesses(primes):
    certs = load_json("mt_sweep/certificates.json")["rows"]
    moments = load_json("mt_sweep/moment_receipt.json")
    digits = {(a["q"], a["r"]): inverse_quadratic(a["plus_bins"], a["q"]) % a["q"] for a in moments}
    require(len(moments) == len(digits) == 25 and all(a["inverse_moments"] == [0, 0, digits[a["q"], a["r"]]]
                                                       for a in moments), "single-prime bins")
    expected_q = [p for p in primes if 5 <= p <= 97] + [107]
    require([a["q"] for a in certs] == expected_q, "missing tame witness prime")
    attempts = set()
    for row in certs:
        q, r = row["q"], row["smallest_r"]
        for a in row["eligible_attempts"]:
            pair = (q, a["r"])
            attempts.add(pair)
            require(digits[pair] == a["h"], f"attempt residue {pair}")
        require(digits[q, r] == row["h"] != 0 and (r-1) % (q*q) == 0 and row["smaller_factor"] % q == 0,
                f"single-prime witness {q}")
        supersingular = row["a_q"] % q == 0
        require(supersingular == (q == 107) and row["reduction"] == ("supersingular" if supersingular else "ordinary"),
                f"witness reduction {q}")
    require(attempts == set(digits) and digits[107, 354132545293] == 13, "tame witness sweep controls")
    return {"ordinary_primes": expected_q[:-1], "supersingular": {"q": 107, "r": 354132545293, "h": 13},
            "positive_rows": len(certs), "zero_controls": sum(h == 0 for h in digits.values())}


def mixed_residues():
    result = []
    for group in load_json("uniformity_lemma/kurihara/mixed.json")["rows"]:
        q = group["q"]
        for row in group["attempts"]:
            matrix = row["bins"]
            require(len(matrix) == q and all(len(line) == q for line in matrix), "mixed bin shape")
            value = sum(i*j*x for i, line in enumerate(matrix) for j, x in enumerate(line))
            require(row["l1"]*row["l2"] == row["n"] and (row["l1"]-1) % q == (row["l2"]-1) % q == 0
                    and value == row["mixed_integer"] and value % q == row["delta_mod_q"], f"mixed moment {row['n']}")
            result.append([q, row["l1"], row["l2"], value, value % q])
    require(result == [[5,41,61,-6,4], [7,113,281,-2730,0], [7,113,673,1668,2],
                       [11,397,991,37852,1], [13,131,911,3256,6]], "five mixed moments")
    return {"period": "real identity component", "columns": ["q", "l1", "l2", "mixed_integer", "mod_q"], "rows": result}


def lean_receipt():
    build = (DATA / "lean_witness_audit/build.log").read_text(encoding="utf-8")
    audit = (DATA / "lean_witness_audit/audit.log").read_text(encoding="utf-8")
    require("Lean (version 4.36.0" in build and "fc4f59e577feb1a4956671bc04ac18aaaf8cd842" in build
            and "Build completed successfully (5620 jobs)." in build and "Build completed successfully (5609 jobs)." in build
            and "-DwarningAsError=true Audit.lean" in audit, "archived Lean targets")
    require(re.findall(r"\[exit (-?\d+)\]", build) == ["0"]*14 and re.findall(r"\[exit (-?\d+)\]", audit) == ["0"],
            "archived Lean exit codes")
    new = {name: set(re.findall(r"[\w.]+", ax)) for name, ax in
           re.findall(r"'(RankTwoBSD\.(?:TameWitness|SplitHeight)\.[^']+)' depends on axioms:\s*\[([^]]*)\]", audit)}
    require(len(new) == 9 and all(ax == {"propext", "Classical.choice", "Quot.sound"} for ax in new.values())
            and "RankTwoBSD.TameWitness.sha_primary_eq_bot" in new and "RankTwoBSD.SplitHeight.splitPrime_height_det" in new,
            "archived theorem/axiom report")
    return {"status": "archived successful library, example and warnings-as-errors audit runs", "version": "4.36.0",
            "new_theorems": sorted(new), "axioms": ["propext", "Classical.choice", "Quot.sound"],
            "scope": "conditional arithmetic and local-identification inputs"}


def blind_metadata(ledger):
    entry = ledger["claude-uniformity-lemma-audit-and-blind-rank2-split-prime-test-2026-11-30"]["blind_test"]
    prediction = "4abd982b95e22a5f6225388bdcd7f0d42713d6bea70fb4189d3eef9305d3f70a"
    require(entry["prediction_sha256"] == prediction and entry["q"] == 7 and entry["r_bound"] == 6000000,
            "ledger pre-registration metadata")
    curves = {}
    for name, expected in [("1325e1", (28, 26, 1)), ("13120[0,0,0,-7,36]", (23, 18, 3))]:
        row = entry["curves"][name]
        unit = -row["c_inf"] * row["sha_an"] * row["c"] * pow(row["T"]**2, -1, 7) % 7
        require((row["eligible"], row["independent"], unit) == expected, f"blind ledger metadata {name}")
        curves[name] = {"eligible": row["eligible"], "independent": row["independent"], "unit_mod_7": unit}
    return {"source": "Ledger metadata only; independent row recomputation is recorded separately.",
            "prediction_sha256_as_recorded": prediction, "curves": curves}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="write evidence.json after all checks pass")
    ap.add_argument("--manuscript", type=Path, help="also validate the labels in this assembled TeX source")
    args = ap.parse_args()
    ledger, coverage = ledger_coverage(args.manuscript)
    primes = primes_through(1000000)
    report = {
        "scope": "Arithmetic on archived row data, bins and block sums; inspection of historical Lean logs. "
                 "These checks do not generate new symbol values, pairings, regulator heights or proof objects.",
        "ledger": coverage,
        "cyclotomic": fixed_prime(ledger["389a1-16231-coefficient-2026-11-30"]),
        "million_prime_census": regulator_census(primes),
        "18_curve_exclusions": exclusions(primes),
        "three_curve_split_prime_sample": three_curves(),
        "389a1_q7": q7_rows("389a1", ["q7_389a1_part1.csv", "q7_389a1_extension.csv"],
                             ["q7_389a1_part1.csv.eligible.json", "q7_389a1_extension.csv.eligible.json"],
                             300702319, 5, (1189, 1003, 186)),
        "2045c1_q7": q7_rows("2045c1", ["q7_2045.csv"], ["q7_2045_scan1.eligible.json", "q7_2045_scan2.eligible.json"],
                              12000000, 4, (41, 31, 10)),
        "fixed_prime_witnesses": witnesses(primes),
        "mixed_kurihara": mixed_residues(),
        "two_blind_curves": blind_metadata(ledger),
        "lean": lean_receipt(),
    }
    text = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    path = HERE / "evidence.json"
    if args.write:
        with path.open("w", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
    else:
        require(path.read_text(encoding="utf-8") == text, "recomputed evidence differs from evidence.json")
    print("Archived evidence checks passed; all 16 baseline entries covered.")


if __name__ == "__main__":
    main()
