"""Recover the full binomial weights in the degree-q quotient from exact Manin bins."""
import argparse
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import io
import json
from math import comb, isqrt
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
SWEEP = DATA / "mt_sweep"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def first_progression_prime(q):
    gap = 2*q*q
    r = 1+gap
    while any(r % d == 0 for d in range(2, isqrt(r)+1)):
        r += gap
    return r


def fraction_value(ratio):
    return Decimal(ratio.numerator) / Decimal(ratio.denominator)


def read_receipts():
    def rows(file):
        return json.loads((SWEEP / file).read_bytes())

    certificates = rows("certificates.json")
    require(certificates["model"] == [0,1,1,-2,0], "unexpected curve")
    expected = {(row["q"], v["r"]):v["h"] for row in certificates["rows"]
                for v in row["eligible_attempts"]}
    witnesses = {(row["q"], row["smallest_r"]) for row in certificates["rows"]}
    forward = {(row["q"], row["r"]):row for row in rows("moment_receipt.json")}
    rev = [json.loads(line) for line in (SWEEP / "gpu_replay.jsonl").read_text().splitlines()]
    inverse = {(row["q"], row["r"]):row for row in rev}
    require(expected.keys() == forward.keys() == inverse.keys(), "incomplete archive")
    return expected, witnesses, forward, inverse


def compute():
    expected, witnesses, forward, inverse = read_receipts()
    output = []
    for (q, r), h in sorted(expected.items()):
        row, independent = forward[q,r], inverse[q,r]
        bins = row["plus_bins"]
        require((r-1)%(2*q*q) == 0 and len(bins) == q and sum(bins) == 0, "ray or bins")
        require(row["g"] == independent["g"] and independent["complete"], "incomplete control")
        exponents = [(-i) % q for i in range(q)]
        weights = [comb(j,2) for j in exponents]
        linear = sum(j*b for j,b in zip(exponents,bins))
        quadratic = sum(w*b for w,b in zip(weights,bins))
        reduced_weight_sum = sum((w % q)*b for w,b in zip(weights,bins))
        require(independent["integer_sums"] == [0,linear,reduced_weight_sum], "inverse sums")
        require(linear%q == 0 and quadratic%q == h == row["inverse_moments"][2], "projected moment")
        require(quadratic == reduced_weight_sum + q*sum(w//q*b for w,b in zip(weights,bins)),
                "unreduced weight correction")
        p_ap = first_progression_prime(q)
        is_witness = (q,r) in witnesses
        output.append(dict(q=q, r=r, g=row["g"],
                           role=("supersingular_witness" if q == 107 else "ordinary_witness")
                                if is_witness else "zero_control",
                           first_progression_prime=p_ap,
                           progression_multiplier=(r-1)//(2*q*q), linear_lift=linear,
                           quadratic_lift=quadratic, residue_mod_q=h,
                           archived_reduced_weight_sum=reduced_weight_sum,
                           abs_lift_over_q=str(Fraction(abs(quadratic),q)),
                           abs_lift_over_sqrt_r=f"{Decimal(abs(quadratic))/Decimal(r).sqrt():.10f}",
                           abs_lift_over_q2_sqrt_r=f"{Decimal(abs(quadratic))/(q*q*Decimal(r).sqrt()):.10f}",
                           r_over_first_progression_prime=str(Fraction(r,p_ap))))
    return output


def summarize(rows):
    sample = [r for r in rows if r["role"] != "zero_control"]
    abs_ratio = [fraction_value(Fraction(r["abs_lift_over_q"])) for r in sample]
    sqrt_ratio = [Decimal(abs(r["quadratic_lift"]))/Decimal(r["r"]).sqrt() for r in sample]
    scaled_ratio = [ratio/r["q"]**2 for ratio,r in zip(sqrt_ratio,sample)]
    conductor_ratio = [fraction_value(Fraction(r["r"],r["first_progression_prime"])) for r in sample]

    def stats(values):
        return {key:f"{fn(values):.10f}" for key,fn in (("min",min),("median",median),("max",max))}

    def slope(log_x, log_y):
        x_bar, y_bar = sum(log_x)/len(log_x), sum(log_y)/len(log_y)
        return sum((x-x_bar)*(y-y_bar) for x,y in zip(log_x,log_y))/sum((x-x_bar)**2 for x in log_x)

    log_r = [Decimal(r["r"]).ln() for r in sample]
    log_h = [Decimal(abs(r["quadratic_lift"])).ln() for r in sample]
    hashes = {file:hashlib.sha256((SWEEP/file).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
              for file in ("certificates.json","moment_receipt.json","gpu_replay.jsonl")}
    return dict(model=[0,1,1,-2,0],software="Python standard library, exact integer binomial sums",
                period="positive real Neron identity-component period; both signs of the numerator",
                exponent="least nonnegative representative of -log_g(a) modulo q",
                witnesses=len(sample),zero_controls=len(rows)-len(sample),
                witnesses_inside_strict_size_window=sum(0<abs(r["quadratic_lift"])<r["q"] for r in sample),
                abs_lift_over_q=stats(abs_ratio),abs_lift_over_sqrt_r=stats(sqrt_ratio),
                abs_lift_over_q2_sqrt_r=stats(scaled_ratio),
                witness_r_over_least_progression_prime=stats(conductor_ratio),
                unweighted_log_abs_lift_on_log_r_slope=f"{slope(log_r,log_h):.10f}",
                source_sha256_with_lf=hashes)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="regenerate both release files")
    args=parser.parse_args()
    with localcontext() as ctx:
        ctx.prec=48
        rows=compute()
        summary=summarize(rows)
    stream=io.StringIO(newline="")
    writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    for name,content in (("lifts.csv",stream.getvalue()),("summary.json",json.dumps(summary,indent=2)+"\n")):
        path=HERE/name
        if args.write:
            path.write_text(content,encoding="ascii")
        else:
            require(path.read_text(encoding="ascii")==content,f"{name} differs from recomputation")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
