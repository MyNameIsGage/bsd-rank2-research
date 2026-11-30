"""Check the 389a1 witnesses from integral symbol bins and direct Frobenius.

With Python 3 and PARI/GP, run
  python -B verified_data/equation_star/verify_witnesses.py --gp gp
The command compares its JSON to the saved receipt. Use --write to regenerate.
"""

import argparse
import csv
import json
from math import comb, gcd
from pathlib import Path
import re
import subprocess


HERE = Path(__file__).resolve().parent
DATA = HERE.parent
RAY_DATA = DATA / "refined_mt" / "389"
PRIMES = (5, 7, 11, 13)
RECEIPT = HERE / "witnesses.json"


def require(test, message):
    if not test:
        raise ValueError(message)


def load_indexed(path, q):
    rows = [json.loads(s) for s in path.read_text().splitlines()]
    require(all(row["q"] == q for row in rows), f"wrong prime in {path}")
    primes = [row["r"] for row in rows]
    require(sorted(set(primes)) == primes, f"duplicate or unordered inputs in {path}")
    return {row["r"]: row for row in rows}


def padic_quotient(num, den, modulus):
    """Divide interval residues, retaining exactly the justified precision."""
    divisor = gcd(den, modulus)
    require(num % divisor == 0 and divisor < modulus, "nonintegral or unknown quotient")
    precision = modulus // divisor
    return (num // divisor * pow(den // divisor, -1, precision)) % precision, precision


def cyclotomic_inputs():
    path = DATA / "split_unit_proof" / "cyclotomic_units.log"
    result = {}
    for line in path.read_text().splitlines():
        fields = re.fullmatch(r"(\d+) (-?\d+) (\d+) (\d+) (\d+) (\d+); (\d+) mod (\d+)", line)
        if not fields:
            continue
        q, trace, alpha, epsilon, regulator, c2, archived, modulus = map(int, fields.groups())
        require(q not in result and alpha % q != 0, "ordinary unit root")
        require((alpha**2 - trace * alpha + q) % q**2 == 0, "unit-root equation")
        require((1 - pow(alpha, -1, q**2))**2 % q**2 == epsilon, "Euler factor")
        raw, raw_precision = padic_quotient(c2, regulator, q**2)
        unit, prec = padic_quotient(c2, epsilon * regulator, q**2)
        require((unit, prec) == (archived, modulus) and raw_precision == prec, "cyclotomic precision")
        result[q] = dict(q=q, c2=c2, regulator=regulator, epsilon=epsilon, quotient=unit,
                         raw_quotient=raw, precision_modulus=prec)
    require(set(result) == set(PRIMES) | {16231}, "incomplete cyclotomic receipt")
    return result


# Use the existing exact q-division and Frobenius translation routines. Their
# standalone run processes an older table, so load only their definitions.
def direct_frobenius_source():
    code = (DATA / "mt_converse_audit" / "local_arithmetic.gp").read_text()
    helpers, separator, _ = code.partition("row(q,r,g) = {")
    require(separator and "frobenius_translation(E, R, q, r)" in helpers and
            "weil_log(E, U, V, q, zeta)" in helpers, "arithmetic helper definitions changed")
    return helpers


# Z=P+kQ has maximal order n. In E[n], the Weil orthogonal of the
# primitive element Z is <Z>, so ord(e_n(Z,Q)) is the coset order of Q.
# This yields d=n*m and columns (n,nk),(-t,m-tk) for the strict lattice.
LOCAL_GP = r"""
kernel_basis(E,P,Q,card) = {
  my(n=lcm(ellorder(E,P,card),ellorder(E,Q,card)), nf=[n,factor(n)], k=0);
  my(Z=P);
  while(ellorder(E,Z,nf) != n,
    k++;
    require(k<n,"maximal-order generator");
    Z=elladd(E,Z,Q)
  );
  my(m=znorder(ellweilpairing(E,Z,Q,n)), t=elllog(E,ellmul(E,Q,m),Z,nf));
  require(ellmul(E,Q,m)==ellmul(E,Z,t) && card%(n*m)==0,"kernel presentation");
  [k,n,m,t]
};

local_row(q,r,g) = {
  require(isprime(r) && r!=389 && (r-1)%q^2==0,"eligible order");
  my(E=ellinit([0,1,1,-2,0],r), P=[0,0], Q=[1,0], G=ellgroup(E), card=ellcard(E));
  require(#G==2 && G[2]%q==0 && vecprod(G)==card,"split torsion");
  require(gcd(card,r)==1,"pairings of orders dividing the group order are prime to r");
  my(z=Mod(g,r)^((r-1)/q));
  require(znorder(Mod(g,r))==r-1,"ray generator");
  my(u=frobenius_translation(E,P,q,r), v=frobenius_translation(E,Q,q,r));
  my(w=weil_log(E,u,v,q,z), rel=kernel_basis(E,P,Q,card));
  my(k=rel[1], n=rel[2], m=rel[3], t=rel[4], J=card/(n*m));
  my(U=[n,-t;n*k,m-t*k], H, S);
  require(matdet(U)==n*m && (w==0)==(J%q==0),"index versus independent reductions");
  H=[];
  if(w,
    require(lift(Mod(U,q))==matrix(2,2),"kernel divisible by q");
    S=vector(2,j,elladd(E,ellmul(E,P,U[1,j]/q),ellmul(E,Q,U[2,j]/q)));
    require(ellmul(E,S[1],q)==[0] && ellmul(E,S[2],q)==[0],"strict reductions");
    H=matrix(2,2,i,j,weil_log(E,if(i==1,u,v),S[j],q,z));
    require((J*matdet(H)-w^2)%q==0,"strict height determinant");
    H=[Vec(H[1,]),Vec(H[2,])]
  );
  print([q,r,g,card,G,lift(u),lift(v),w,rel,J,H])
};
"""


def local_rows(gp, cases):
    arglist = [[q, r, a["g"]] for (q, r), a in cases.items()]
    code = (direct_frobenius_source() + LOCAL_GP + "\nprint(version());\n" +
            f"cases={json.dumps(arglist)};\n" +
            "iferr(for(i=1,#cases,local_row(cases[i][1],cases[i][2],cases[i][3])),"
            ' e,print("ARITHMETIC ERROR ",e);quit(1));\nquit(0)\n')
    run = subprocess.run([gp, "-fq", "-s", "128M"], input=code, text=True,
                         capture_output=True, check=False)
    if run.returncode or run.stderr.strip():
        raise RuntimeError(f"PARI/GP failed: {run.stderr.strip()} {run.stdout[-1000:]}")
    lines = run.stdout.splitlines()
    version = json.loads(lines[0])
    rows = [json.loads(line) for line in lines[1:]]
    require([row[:3] for row in rows] == arglist, "wrong set of GP rows")
    return version, rows


def witness_inputs():
    with (DATA / "refined_mt" / "comparison.csv").open(newline="") as stream:
        archive = [(int(row["q"]), int(row["r"])) for row in csv.DictReader(stream)
                   if row["curve"] == "389a1"]
    arithmetic, moments = {}, {}
    for q in PRIMES:
        first = load_indexed(RAY_DATA / f"arithmetic-{q}.jsonl", q)
        second = load_indexed(RAY_DATA / f"moments-{q}.jsonl", q)
        require(first.keys() == second.keys(), "matching arithmetic and analytic inputs")
        arithmetic.update({(q, r): row for r, row in first.items()})
        moments.update({(q, r): row for r, row in second.items()})
    require(len(archive) == len(set(archive)) and set(arithmetic) == set(archive),
            "full 389a1 sample from the pinned comparison")
    return arithmetic, moments


def vq(n, q):
    power = 0
    while n % q == 0:
        n //= q
        power += 1
    return power


def build(gp):
    arithmetic, moments = witness_inputs()
    cyclotomic = cyclotomic_inputs()
    version, local = local_rows(gp, arithmetic)
    rows = []
    for q, r, g, card, group, u, v, w, relation, J, H in local:
        a, m = arithmetic[q, r], moments[q, r]
        require(a["group"] == group and card == r+1-a["trace"], "group-order control")
        p_col, q_col = a["columns"]
        archived_w = (p_col[0]*q_col[1] - p_col[1]*q_col[0]) % q
        require(w == archived_w == a["w"], "division versus reduced-Tate determinant")
        bins = m["bins"]
        require(len(bins) == q and sum(bins) == 0 and m["g"] == g, "matching symbol bins")
        exponents = [(-j) % q for j in range(q)]
        require(sum(j*b for j, b in zip(exponents, bins)) % q == 0, "linear term")
        lift = sum(comb(j, 2)*b for j, b in zip(exponents, bins))
        h = lift % q
        require(lift == m["lift_order_q"] and h == m["h"], "quadratic digit")
        k, n, index, t = relation
        d = n * index
        require(J*d == card, "index in the reduction group")
        row = dict(q=q, r=r, g=g, card=card, v_card=vq(card, q),
                   frobenius_P=u, frobenius_Q=v, w=w, k=k, n=n, m=index,
                   t=t, d=d, J=J, strict_height=H, symbol_quadratic=lift, h=h)
        if w:
            unit = cyclotomic[q]["quotient"] % q
            tame = -h * pow(2*w*w, -1, q) % q
            height_det = (H[0][0]*H[1][1]-H[0][1]*H[1][0]) % q
            # Reconstruct the coordinate that (*) would assign to this
            # section. It uses the observed h, so it is not an independent
            # Kato specialization or a test of (*) on an arbitrary section.
            conductor_factor = 388 * pow(389*r, -1, q) % q
            coordinate_from_h = conductor_factor*h*pow(2*height_det, -1, q) % q
            require(unit == tame and h * pow(w*w, -1, q) % q == (-2) % q,
                    "cyclotomic unit versus finite tame ratio")
            require(coordinate_from_h == -unit*conductor_factor*J % q, "strict-basis coordinate")
            row.update(height_det=height_det, inferred_strict_coordinate=coordinate_from_h,
                       tame_quotient=tame, h_over_w_squared=h*pow(w*w, -1, q) % q)
        else:
            require(h == 0, "dependent control")
        rows.append(row)
    for q in PRIMES:
        group = [a for a in rows if a["q"] == q]
        require(sum(a["w"] != 0 for a in group) == 20 and group[-1]["w"] != 0,
                "twentieth independent reduction is the stopping point")
    return dict(curve="389a1", model=[0, 1, 1, -2, 0], basis=[[0, 0], [1, 0]],
                pari_version=version, period_for_h="positive real identity component",
                cyclotomic=list(cyclotomic.values()), rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = build(args.gp)
    if args.write:
        RECEIPT.write_text(json.dumps(receipt, indent=1) + "\n", encoding="utf-8")
    else:
        require(receipt == json.loads(RECEIPT.read_text()), "saved witness receipt differs")
    for q in PRIMES:
        subset = [row for row in receipt["rows"] if row["q"] == q]
        independent = [row for row in subset if row["w"]]
        print(f"q={q}: {len(independent)} nonzero ratios, {len(subset)-len(independent)} "
              f"zero controls, distinct nonzero-witness J={sorted({r['J'] for r in independent})}")


if __name__ == "__main__":
    main()
