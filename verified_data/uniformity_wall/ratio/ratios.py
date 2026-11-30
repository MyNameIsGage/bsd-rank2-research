"""Replay the sweep ratios using translated Miller evaluations and PARI/GP.

Run with Python 3 and --gp PATH (or GP on PATH). Pass --write to record results.
The analytic input consists of previously computed exact, oriented modular-symbol
bins. Neither implementation of the arithmetic determinant uses those bins.
"""

import argparse
import json
from math import comb, gcd
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SWEEP = HERE.parents[1] / "mt_sweep"
sys.dont_write_bytecode = True
sys.path.insert(0, str(SWEEP))
from split_verify import add, square_root, verify


def load_json(path):
    return json.loads(path.read_bytes())


def keyed(rows):
    out = {(row["q"], row["r"]): row for row in rows}
    if len(out) != len(rows):
        raise ValueError("duplicate prime pair")
    return out


class BadShift(Exception):
    """Evaluation hit a divisor, or a Miller product was zero."""


def negative(point, r):
    return None if point is None else (point[0], (-1-point[1]) % r)


def step(A, B, X, r):
    C = add(A, B, r)
    if A is None or B is None:
        return C, 1
    if C is None:
        value = (X[0]-A[0]) % r
    else:
        if A == B:
            slope = (3*A[0]**2+2*A[0]-2)*pow(2*A[1]+1, -1, r) % r
        else:
            slope = (B[1]-A[1])*pow(B[0]-A[0], -1, r) % r
        denom = (X[0]-C[0]) % r
        if not denom:
            raise BadShift
        value = (X[1]-A[1]-slope*(X[0]-A[0])) * pow(denom, -1, r) % r
    if not value:
        raise BadShift
    return C, value


def miller(T, X, q, r):
    if X is None:
        raise BadShift
    A, value = T, 1
    for bit in bin(q)[3:]:
        A, line = step(A, A, X, r)
        value = value**2 * line % r
        if bit == "1":
            A, line = step(A, T, X, r)
            value = value * line % r
    assert A is None
    return value


def translated(T, R, shift, q, r):
    """f_T([R+shift]-[shift]), with the leading coefficient cancelling."""
    a = miller(T, add(R, shift, r), q, r)
    b = miller(T, shift, q, r)
    return a * pow(b, -1, r) % r


def raw_pairings(q, r, basis):
    """Return Weil(T,U), and two rows of reduced Tate pairings against P,Q."""
    T, U = map(tuple, basis)
    for x in range(2, r):
        root = square_root((1+4*(x**3+x**2-2*x)) % r, r)
        if root is None:
            continue
        shift = (x, (root-1)*pow(2, -1, r) % r)
        try:
            a = translated(T, U, shift, q, r)
            b = translated(U, T, negative(shift, r), q, r)
            weil = a * pow(b, -1, r) % r
            tate = [[pow(translated(V, R, shift, q, r), (r-1)//q, r)
                     for R in [(0, 0), (1, 0)]] for V in (T, U)]
        except BadShift:
            continue
        assert weil != 1 and pow(weil, q, r) == 1
        return shift, weil, tate
    raise ValueError("no regular divisor translation found")


def kummer(q, r, generator, weil, tate):
    z = pow(generator, (r-1)//q, r)
    logs = {pow(z, k, r): k for k in range(q)}
    assert len(logs) == q
    d = logs[weil]
    columns = [[-logs[tate[1][i]]*pow(d, -1, q) % q, logs[tate[0][i]]]
               for i in range(2)]
    (a, b), (c, e) = columns
    return z, d, columns, (a*e-b*c) % q


def moment(q, bins, change=1):
    inv = pow(change, -1, q)
    return [sum(comb((-j*inv) % q, degree)*value for j, value in enumerate(bins)) % q
            for degree in range(3)]


def run_gp(gp, moments, bases):
    commands = [(HERE/"pairings.gp").read_text(encoding="utf8")]
    for (q, r), row in moments.items():
        T, U = bases[q, r]["basis"]
        commands.append(f"iferr(print(pairings({q},{r},{row['g']},{T},{U})),err,print(err);quit(1));")
    commands.append("quit(0)")
    proc = subprocess.run([gp, "-fq"], input="\n".join(commands)+"\n", text=True,
                          capture_output=True, check=True)
    if proc.stderr.strip():
        raise RuntimeError(proc.stderr)
    records = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    assert len(records) == len(moments)
    return {(row[0], row[1]): row for row in records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable arithmetic assertions")
    curves = load_json(SWEEP/"certificates.json")
    assert curves["model"] == [0,1,1,-2,0]
    attempts = {(c["q"], h["r"]): h["h"] for c in curves["rows"] for h in c["eligible_attempts"]}
    moments = keyed(load_json(SWEEP/"moment_receipt.json"))
    inverse = keyed([json.loads(line) for line in (SWEEP/"gpu_replay.jsonl").read_text().splitlines()])
    bases = keyed(load_json(SWEEP/"split_bases.json"))
    assert attempts.keys() == moments.keys() == inverse.keys() == bases.keys()
    old = keyed([json.loads(line) for line in
                 (SWEEP.parent/"mt_converse/kummer_receipt.jsonl").read_text().splitlines()])
    gp = run_gp(args.gp, moments, bases)
    assert gp.keys() == moments.keys()
    records = []
    for (q, r), row in sorted(moments.items()):
        T = bases[q,r]["basis"]
        verify(q, r, T)
        shift, weil, tate = raw_pairings(q, r, T)
        g = row["g"]
        z, d, K, w = kummer(q, r, g, weil, tate)
        _, _, group, gp_z, gp_d, gp_K, gp_w, regular = gp[q,r]
        assert [z, d, K, w] == [gp_z, gp_d, gp_K, gp_w], (q,r,"Miller/GP",K,gp_K,w,gp_w)
        bins = row["plus_bins"]
        h = attempts[q,r]
        assert inverse[q,r]["g"] == g and inverse[q,r]["complete"]
        assert moment(q, bins) == row["inverse_moments"] == inverse[q,r]["moments"] == [0,0,h]
        degree = group[0]*group[1]
        assert degree % (q*q) == 0
        v = 0
        while degree % q**(v+1) == 0:
            v += 1
        assert (regular == -1) == (v > 2)
        if regular != -1:
            assert regular == w
        if (q,r) in old:
            assert old[q,r]["g"] == g and old[q,r]["weil_log"] == w
        ratio = h*pow(w*w, -1, q) % q if w else None
        b = next(j for j in range(2, r) if gcd(j, r-1) == 1 and j%q not in (0,1,q-1))
        g2 = pow(g, b, r)
        _, _, _, w2 = kummer(q, r, g2, weil, tate)
        h2 = moment(q, bins, b)[2]
        assert w2*b % q == w and h2*b*b % q == h
        assert (h2*pow(w2*w2,-1,q)%q if w2 else None) == ratio
        records.append(dict(q=q,r=r,g=g,zeta=z,order=degree,group=group,valuation=v,
                            basis=T,shift=list(shift),raw_weil=weil,raw_weil_log=d,raw_tate=tate,
                            symplectic_columns=K,w=w,square=w*w%q,h=h,ratio=ratio,
                            regular_shortcut=None if regular == -1 else regular,
                            historical_signed_check=(q,r) in old,
                            generator_change=dict(b=b,g=g2,w=w2,h=h2)))
    version = subprocess.run([args.gp,"--version-short"],capture_output=True,text=True,check=True)
    result = dict(curve="389a1",model=curves["model"],points=[[0,0],[1,0]],period=curves["period"],
                  coordinate=curves["coordinate"],gp=(version.stdout+version.stderr).strip(),
                  count=len(records),defined=sum(z["ratio"] is not None for z in records),
                  minus_two=sum(z["ratio"] == (-2)%z["q"] for z in records),
                  rows=records)
    output = HERE/"ratios.json"
    if args.write:
        output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    else:
        assert load_json(output) == result
    print(json.dumps({k:result[k] for k in ["count","defined","minus_two","gp"]}))


if __name__ == "__main__":
    main()
