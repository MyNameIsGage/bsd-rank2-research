"""Replay the experiment or check the archived integer certificates offline."""
import argparse
from decimal import Decimal, localcontext
import json
from math import factorial
import os
from pathlib import Path
import subprocess
from time import monotonic

from boundary import boundary_tests, require

HERE = Path(__file__).resolve().parent
CASES = {
    "389a1": ([0, 1, 1, -2, 0], [[0, 0], [1, 0]], [3, 5, 7, 11]),
    "709a1": ([0, -1, 1, -2, 0], [[0, 0], [-1, 0]], [3, 5, 7]),
    "571b1": ([0, 1, 1, -4, 2], [[1, 0], [0, 1]], [5]),
    "433a1": ([1, 0, 0, 0, 1], [[0, 1], [-1, 1]], [5]),
}
FIELDS = {
    "curve": "N disc c_inf finite_Tam torsion rank_lower rank_upper analytic_rank Sha_an symbol_den",
    "arch": "L_second_derivative real_regulator analytic_quotient",
    "ordinary": "p a_p inv_alpha p_over_log_mod_p2",
    "checked": "row_traces parents centered_nonzero_old_square depth3_moments depth4_units",
    "bsd": "alpha v_R R_unit v_epsilon epsilon_unit epsilon product",
    "shifted": "depth5_units depth3_parents reduced direct_depth5 canonical_depth4",
    "nocarry": "uncorrected_c2 wrong_half_parents",
    "times": "msfromell rows warm_reduced_total direct raw parents bsd reduced_repetitions",
}


def gp_case(gp, model, basis, p):
    command = f'read("check.gp");\nrun_case({model},{basis},{p});\nquit;\n'
    start = monotonic()
    proc = subprocess.run([gp, "-q", "-f", "-s", "256M"], cwd=HERE, input=command,
                          text=True, capture_output=True, timeout=80, check=True)
    elapsed = round(1000*(monotonic()-start))
    lines = proc.stdout.splitlines()
    require(not proc.stderr.strip() and lines and lines[-1] == "DONE",
            proc.stderr or proc.stdout[-500:])
    data = {}
    for line in lines[:-1]:
        name, payload = line.split(" ", 1)
        require(name not in data, name)
        values = json.loads(payload, parse_float=str)
        data[name] = dict(zip(FIELDS[name].split(), values, strict=True)) if name in FIELDS else values
    timing = data.pop("times")
    timing["gp_process"] = elapsed
    data.update(model=model, basis=basis)
    packets = data.pop("packets")
    return data, packets, timing


def stirling(raw, coeff, ci, q):
    """Both triangular maps. Raw moments use connected normalization."""
    first, second = [1], [1]
    converted = []
    for r in range(len(raw)):
        if r:
            first = [a-(r-1)*b for a, b in zip([0]+first, first+[0])]
            second = [a+i*b for i, (a, b) in enumerate(zip([0]+second, second+[0]))]
        converted.append(sum(a*b for a, b in zip(first, raw))*pow(ci*factorial(r), -1, q) % q)
        reverse = sum(s*factorial(i)*coeff[i] for i, s in enumerate(second))
        require(raw[r] == ci*reverse % q, f"inverse Stirling degree {r}")
    require(coeff == converted, "signed Stirling")
    return converted


def from_packet(P, ci, p):
    """Independent derivative evaluation by multiplying polynomial coefficients."""
    q = p**3
    y, mass, first, old1, nested, square, old2 = P
    poly = [1]
    result = []
    for r in range(p):
        jet = [sum(a*factorial(j)//(factorial(k)*factorial(j-k))*y**(j-k)
                   for j, a in enumerate(poly) if j >= k) for k in range(3)]
        integral = mass*jet[0]+(first+old1+nested)*jet[1]+(square+old2)*jet[2]
        result.append(integral*pow(ci*factorial(r), -1, q) % q)
        poly = [a-r*b for a, b in zip([0]+poly, poly+[0])]
    return result


def analyze(label, p, data, packets):
    q = p**3
    c, b, o = data["curve"], data["bsd"], data["ordinary"]
    ci = c["c_inf"]
    require(data["model"] == CASES[label][0] and data["basis"] == CASES[label][1], "curve inputs")
    require(str(c["N"]) == label[:-2], "level")
    require(ci == 1+(c["disc"] > 0) and c["symbol_den"] % p, "period or denominator")
    require(c["rank_lower"] == c["rank_upper"] == c["analytic_rank"] == 2, "rank")
    with localcontext() as ctx:
        ctx.prec = 70
        require(abs(Decimal(data["arch"]["analytic_quotient"])-c["Sha_an"]) < Decimal("1e-35"),
                "analytic quotient")
    require(o["p"] == p and o["a_p"] % p and c["N"] % p, "ordinary")
    alpha, ia = b["alpha"], o["inv_alpha"]
    require((alpha*ia-1) % q == (alpha**2-o["a_p"]*alpha+p) % q == 0, "unit root")
    require((1-ia)**2 % q == b["epsilon"], "Euler factor")
    v = b["v_R"] + b["v_epsilon"]
    require(v >= 0 and (b["R_unit"]*b["epsilon_unit"]) % p, "valuation")
    require(b["epsilon"] == b["epsilon_unit"]*p**b["v_epsilon"] % q, "epsilon unit")
    pred = (p**v*b["R_unit"]*b["epsilon_unit"]*c["finite_Tam"]*c["Sha_an"]
            *pow(c["torsion"], -2, q)) % q
    if p <= 5 and label in ("389a1", "709a1"):
        shifted = data["shifted"]
        require(shifted["depth5_units"] == (p-1)*p**4 and shifted["depth3_parents"] == (p-1)*p**2,
                "shifted coverage")
        require(shifted["reduced"] == shifted["direct_depth5"], "shifted coefficients")
    coeff, raw = data["reduced"], data["raw"]
    require(len(coeff) == len(raw) == p and coeff == data["direct"], "coefficient vector")
    require(coeff[:2] == raw[:2] == [0, 0], "lower vanishing")
    converted = stirling(raw, coeff, ci, q)
    require(coeff[2] == pred == b["product"] and pred, "BSD check")
    require((raw[2]-raw[1]) * pow(2*ci, -1, q) % q == pred, "quadratic")
    require(data["checked"] == dict(row_traces=c["N"]+1, parents=p*(p-1),
            centered_nonzero_old_square=(p*(p-1) if p == 3 else 0),
            depth3_moments=p*p*(p-1), depth4_units=q*(p-1)), "coverage")
    require([a[0] for a in packets] == [i for i in range(1, p*p//2+1) if i % p], "parents")
    for _, A, vec, C, local_raw in packets:
        require(from_packet(A, ci, p) == vec == from_packet(C, ci, p), "local Taylor check")
        stirling(local_raw, vec, ci, q)
    require([2*sum(a[4][j] for a in packets) % q for j in range(p)] == raw, "raw total")
    require([2*sum(a[2][j] for a in packets) % q for j in range(p)] == coeff, "paired total")
    for key, index in (("parts", 1), ("centered", 3)):
        sums = [0]*6
        for a in packets:
            y, *values = a[index]
            multipliers = [y*(y-1)]+[2*y-1]*3+[1, 1]
            sums = [(s+x*y*pow(ci, -1, q)) % q for s,x,y in zip(sums,values,multipliers)]
        require(sums == data[key] and sum(sums) % q == pred, "quadratic terms")
    _, first, old, nested, square, old_square = data["parts"]
    no_u = pred+(first+old)*(pow(o["p_over_log_mod_p2"], -1, q)-1)
    return dict(c_from_M=converted, c2=pred,
                v_c2=next(j for j in range(3) if pred % p**(j+1)),
                omit_nested=(pred-nested) % q, omit_square=(pred-square-old_square) % q,
                replace_p_over_log_by_one=no_u % q)


def save(filename, value, compact=False):
    options = {"separators": (",", ":")} if compact else {"indent": 2}
    (HERE/filename).write_text(json.dumps(value, **options)+"\n", encoding="utf-8", newline="\n")


def load(filename):
    return json.loads((HERE/filename).read_text(encoding="utf-8"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default=os.environ.get("BSD_GP", "gp"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true", help="regenerate all receipts after checks")
    mode.add_argument("--offline", action="store_true", help="check saved arithmetic without GP")
    args = parser.parse_args()
    results, parents, timings = {}, {}, {}
    if args.offline:
        results, parents = load("results.json"), load("parents.json")
    for label, (model, basis, primes) in CASES.items():
        for p in primes:
            key = f"{label}_{p}"
            if not args.offline:
                results[key], parents[key], timings[key] = gp_case(args.gp, model, basis, p)
            detail = analyze(label, p, results[key], parents[key])
            if args.offline:
                require(detail == results[key]["derived"], "derived fields")
            results[key]["derived"] = detail
            print(key, "c2 =", detail["c2"], "mod", p**3, "v =", detail["v_c2"])
    require(results["709a1_7"]["derived"]["v_c2"] == results["709a1_7"]["bsd"]["v_R"] == 2,
            "higher valuation")
    boundary = boundary_tests()
    if args.write:
        save("results.json", results)
        save("parents.json", parents, compact=True)
        save("timings_ms.json", timings)
        save("boundary.json", boundary)
    else:
        require(results == load("results.json") and parents == load("parents.json"), "receipt drift")
        require(boundary == load("boundary.json"), "boundary drift")
    print(f"PASS: {len(results)} curve/prime pairs, {len(boundary)} degree/prime tests")


if __name__ == "__main__":
    main()
