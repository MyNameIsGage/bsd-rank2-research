"""Check the uniformity report against its arithmetic receipts using the standard library."""
import csv
import hashlib
import json
from math import isqrt
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
CENSUS = HERE / "census"
LIFTS = HERE / "lifts"
REPORT = HERE.parents[1] / "synthesis" / "uniformity_wall_assault.md"


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def load(path):
    return json.loads(path.read_bytes())


def require(test, context):
    if not test:
        raise ValueError(context)


def curve_primes(bound):
    sieve = bytearray([1]) * (bound + 1)
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1 + (bound-p*p)//p)
    return [p for p in range(5, bound + 1) if sieve[p]]


def determinant(heights, modulus):
    p, q, curr_sum = heights
    mixed = (curr_sum-p-q) * pow(2, -1, modulus)
    return (p*q - mixed*mixed) % modulus


def verify_heights():
    primes = curve_primes(200000)
    census = read_rows(CENSUS / "regulators.csv")
    sigma = read_rows(HERE / "sigma.csv")
    checks = load(CENSUS / "checks.json")
    controls = load(HERE / "sigma_controls.json")
    require([int(z["p"]) for z in census] == [int(z["q"]) for z in sigma] == primes,
            "prime coverage")
    census_bytes = (CENSUS / "regulators.csv").read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(census_bytes).hexdigest() == checks["census_sha256_lf"],
            "census digest")
    require(checks["independent_exact_point_count_primes"] == len(primes), "point counts")
    by_class = {"ordinary": [], "supersingular": [], "anomalous": [], "bad": []}
    by_q = {}
    positives, e2_zeros = [], []
    for q, main, sig in zip(primes, census, sigma, strict=True):
        a = int(main["ap"])
        require(a == int(sig["a_q"]), f"trace at {q}")
        m = q+1-a
        if q == 389:
            reduction = "bad"
        elif a % q == 0:
            reduction = "supersingular"
        elif m % q == 0:
            reduction = "anomalous"
        else:
            reduction = "ordinary"
        by_class[reduction].append(q)
        require(reduction == sig["reduction"], f"reduction at {q}")
        if reduction in ("bad", "supersingular"):
            require(main["method"] == reduction, f"census class at {q}")
            continue
        A, B = int(sig["cartier_omega"]), int(sig["cartier_xomega"])
        E2 = int(sig["E2_mod_q"])
        require(A == a % q and E2 == (4+12*B*pow(A,-1,q)) % q, f"Katz digit at {q}")
        if E2 == 0:
            e2_zeros.append(q)
        v, u = int(main["valuation"]), int(main["leading_digit"])
        require(0 < u < q and int(main["absolute_error_exponent"]) > v, f"precision at {q}")
        by_q[q] = (v, u, sig)
        if reduction == "anomalous":
            require(v == -2, f"anomalous regulator at {q}")
            continue
        hs = [int(sig[f"h_gamma_{point}_mod_q2"]) for point in ("P","Q","PplusQ")]
        R = int(sig["reg_gamma_mod_q2"])
        require(R == determinant(hs, q*q), f"Gram determinant at {q}")
        require(v in (0,1) and R % q**(v+1) == u*q**v, f"leading digit at {q}")
        if v:
            positives.append((q, R))
    require(positives == [(16231, 31325830)] and e2_zeros == [7,2383,18089],
            "positive valuations or zero Katz digits")
    require([len(v) for v in by_class.values()] == [17929,40,12,1], "class totals")
    vector = checks["supersingular_integral_basis_regulator"]
    require([z["q"] for z in vector] == by_class["supersingular"], "supersingular coverage")
    require(all((z["omega"]["v"],z["x_omega"]["v"]) == (0,1) for z in vector), "vector digits")
    anomalous = []
    for z in controls:
        q = z["q"]
        v, u, sig = by_q[q]
        require(z["E2_mod_q2_from_Frobenius"] % q == int(sig["E2_mod_q"]), f"Frobenius at {q}")
        if z["reduction"] == "anomalous":
            anomalous.append(q)
            require(determinant(z["q2_scaled_heights_mod_q3"], q**3) == q*q*u,
                    f"scaled regulator at {q}")
        else:
            require(determinant(z["heights_mod_q2"], q*q) == int(sig["reg_gamma_mod_q2"]),
                    f"control determinant at {q}")
    require(anomalous == by_class["anomalous"] and len(controls) == 23, "height controls")
    summary = load(CENSUS / "summary.json")
    for key, subset in (
        ("all_primes", primes),
        ("ordinary", by_class["ordinary"]+anomalous),
        ("ordinary_nonanomalous", by_class["ordinary"]),
        ("ordinary_above_previous_bound", [q for q in by_class["ordinary"]+anomalous if q>50000]),
    ):
        measured = summary["heuristics"][key]
        den = measured["interval_denominator"]
        low = sum(den//q for q in subset)
        require(measured["reciprocal_sum_interval_numerators"] == [low,low+len(subset)],
                f"prime harmonic sum for {key}")
    analytic = load(CENSUS / "analytic.json")
    q = analytic["q"]
    modulus = q*q
    c2 = analytic["c2_mod_q2"]
    moment1, moment2 = analytic["archived_component_moments"]
    require((analytic["grouped_coarse"]+q*analytic["grouped_correction_over_q_mod_q"]) % modulus
            == (moment2-moment1)*pow(4,-1,modulus) % modulus == c2 == 9534*q, "analytic coefficient")
    require(q == positives[0][0] and analytic["v_c2"] == analytic["v_reg_gamma"] == 1,
            "analytic valuation comparison")


def verify_witnesses(report):
    lifts = read_rows(LIFTS / "lifts.csv")
    full = [json.loads(line) for line in (LIFTS / "full.jsonl").read_bytes().splitlines()]
    ratios = load(HERE / "ratio" / "ratios.json")["rows"]
    require(len(lifts) == len(full) == len(ratios) == 25, "witness set size")
    for projected, integer, pair in zip(lifts, full, ratios, strict=True):
        q, r, g = (int(projected[k]) for k in ("q","r","g"))
        require((q,r,g) == tuple(integer[k] for k in ("q","r","g"))
                == tuple(pair[k] for k in ("q","r","g")), f"witness order at {q},{r}")
        H = int(projected["quadratic_lift"])
        h, w = pair["h"], pair["w"]
        require(H == integer["projected_quadratic"], f"projected lift at {q},{r}")
        for section in ("projected_quadratic","sylow_quadratic","even_quadratic","full_quadratic"):
            require(integer[section] % q == h, f"{section} residue at {q},{r}")
        if projected["role"] == "zero_control":
            require((q,r,H,h,w,pair["ratio"]) == (5,13001,0,0,0,None), "failed control")
            continue
        require(abs(H)>q and w and pair["ratio"] == h*pow(w*w,-1,q) % q == q-2,
                f"ratio at {q},{r}")
        require(pair["generator_change"]["w"]*pair["generator_change"]["b"] % q == w,
                f"ray change at {q},{r}")
        exact_row = f"| {q} | {r:,} | {H:,} | {integer['full_quadratic']:,} | {abs(H)/q:,.2f} |"
        require(report.count(exact_row) == 1, f"report table at {q},{r}")


def main():
    report = REPORT.read_text(encoding="utf-8")
    verify_heights()
    verify_witnesses(report)
    for url in re.findall(r"\]\(([^)]+)\)", report):
        if "://" not in url:
            require((REPORT.parent / url).is_file(), f"missing local reference {url}")
    print("Verified 17,982 prime rows, 23 sigma controls, the exceptional analytic coefficient, "
          "24 witness lifts and ratios, the failed control, and report references.")


if __name__ == "__main__":
    main()
