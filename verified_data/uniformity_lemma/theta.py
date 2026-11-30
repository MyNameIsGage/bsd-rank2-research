"""Evaluate Ramanujan's identity on the census and split the second regulator digit."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "uniformity_wall"))
from sigma import POINTS, coordinates, heights


def gram(three_heights, mod):
    p, q, total = three_heights
    mixed = (total-p-q)*pow(2,-1,mod) % mod
    return [[p % mod, mixed], [mixed, q % mod]]


def exceptional_digit(row):
    q = int(row["q"])
    m = q+1-int(row["a_q"])
    e2 = int(row["E2_mod_q"])
    q_squared = q*q
    formal = []
    for point in POINTS:
        a, b, d = coordinates(m, point, q**3)
        t = -a*d*pow(b,-1,q_squared) % q_squared
        assert t % q == 0
        # log_E(mR)/(m*q) = t/(m*q) (mod q).
        local_log = (t//q)*pow(m,-1,q) % q
        F = (pow(a,q-1,q_squared)-1)//q
        formal.append(dict(point=list(point),t_mod_q2=t,local_log_over_q=local_log,
                           x_numerator_mod_q2=a % q_squared,fermat_quotient=F))
    u, v, total = [item["local_log_over_q"] for item in formal]
    assert (u+v) % q == total
    flat, det_zero = heights(q, m, 0)
    G0 = gram(flat,q)
    a, b, c = G0[0][0], G0[0][1], G0[1][1]
    F, F2, Fs = [item["fermat_quotient"] for item in formal]
    assert (4*m**4*(a*c-b*b) - (4*F*F2-(Fs-F-F2)**2)) % q == 0
    assert (a*c-b*b) % q == 0 and det_zero % q == 0
    slope = -(c*u*u - 2*b*u*v + a*v*v)*pow(12,-1,q) % q
    intercept = det_zero//q
    for trial in (0,1,e2):
        trial_heights, trial_det = heights(q,m,trial)
        assert gram(trial_heights,q) == G0
        assert trial_det == q*((intercept+trial*slope) % q)
    actual = q*((intercept+e2*slope) % q)
    assert actual == int(row["R_scaled"])
    if slope:
        cancel = -intercept*pow(slope,-1,q) % q
        assert heights(q,m,cancel)[1] == 0
    else:
        cancel = None
    return dict(q=q,m=m,E2=e2,theta_E2=(e2**2-112)*pow(12,-1,q)%q,
                formal=formal,gram_mod_q=G0,rank=int(any((a,b,c))),
                second_digit_intercept=intercept,second_digit_slope=slope,
                formal_splitting_with_zero_second_digit=cancel,
                canonical_second_digit=actual//q)


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    zeros, e2_zeros, examples = [], [], []
    classes = Counter()
    with (HERE/"census"/"regulators.csv").open(encoding="ascii",newline="") as src:
        for row in csv.DictReader(src):
            if row["reduction"] not in ("ordinary", "anomalous"):
                continue
            q, e2 = int(row["q"]), int(row["E2_mod_q"])
            theta = (e2*e2-112)*pow(12,-1,q) % q
            classes[row["valuation"], bool(theta)] += 1
            if not theta:
                zeros.append(q)
            if not e2:
                e2_zeros.append(q)
            if row["reduction"] == "ordinary" and int(row["R_scaled"]) % q == 0:
                examples.append(exceptional_digit(row))
    controls = []
    for line in (HERE/"theta_controls.log").read_text(encoding="ascii").splitlines()[1:]:
        label,q,ap,c4,e2,theta,v,unit,prec = json.loads(line)
        assert (12*theta-e2*e2+c4) % q == 0
        assert 0 < unit < q and prec > v and ap % q
        controls.append(dict(curve=label,q=q,E2=e2,theta_E2=theta,
                             regulator_mod_q_to_v_plus_one=unit*q**v,
                             valuation=v,absolute_precision=prec))
    assert len(controls)==4 and len(examples)==1
    result = dict(model=[0,1,1,-2,0],c4=112,theta_convention="(E2^2-c4)/12",
                  ordinary_primes=sum(classes.values()),
                  joint_counts=[dict(valuation=int(v),theta_is_unit=nonzero,count=n)
                                for (v,nonzero),n in sorted(classes.items())],
                  zero_theta= zeros, zero_E2=e2_zeros, positive_regulators=examples,
                  pari_controls=controls)
    path = HERE/"theta.json"
    if args.write:
        path.write_text(json.dumps(result,indent=2)+"\n",encoding="ascii")
    else:
        assert json.loads(path.read_bytes()) == result
    print(f"Checked {result['ordinary_primes']} ordinary theta values. "
          f"Theta zeros {zeros}. Positive-regulator primes {[e['q'] for e in examples]}.")


if __name__ == "__main__":
    main()
