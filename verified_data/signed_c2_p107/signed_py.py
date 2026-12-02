"""Second, independent implementation of the signed-layer reduction (no PARI in the sums).

Symbols: the repo's audited 390-entry level-389 Manin table (prime16231/manin_table.json),
evaluated by continued fractions (same recurrence as prime16231/quadrature.py::symbol).
Exponents: j(a) from p-adic logarithms, not from walking powers of 1+p as signed_gp.gp does.
Algebra: exact Fractions mod T^K, not PARI series.  Uses lambda(-x) = lambda(x) (plus symbol)
and j(-a) = j(a) to halve the work; both identities are spot-checked.

    python -B signed_py.py --layers 1 2 [--gp PATH]   (--gp also checks the table against mseval)
"""
import argparse
import hashlib
import json
import multiprocessing as mp
import subprocess
import sys
import tempfile
from fractions import Fraction
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "prime16231" / "manin_table.json"
P, K, N389 = 107, 4, 389


def load_table():
    raw = TABLE.read_bytes()
    data = json.loads(raw)
    assert data["model"] == [0, 1, 1, -2, 0] and data["common_denominator"] == 1
    assert len(data["numerators"]) == N389 + 1
    return data["numerators"], hashlib.sha256(raw).hexdigest()


TAB, TAB_SHA = load_table()
INV = [0] + [pow(i, -1, N389) for i in range(1, N389)]


def symbol(a, b):
    """lambda(a/b) = plus symbol of the path oo -> a/b (connected period)."""
    n, d = a, b
    prev, older, sign, value = 0, 1, 1, 0
    while d:
        q, r = divmod(n, d)
        cur = q * prev + older
        row = cur * sign * INV[prev % N389] % N389 if prev % N389 else N389
        value += TAB[row]
        n, d, prev, older, sign = d, r, cur, prev, -sign
    return value


def plog(u, mod, terms):
    """p-adic log of u in 1+pZ, modulo mod (all k < p invertible)."""
    x, s, xk = (u - 1) % mod, 0, 1
    for k in range(1, terms + 1):
        xk = xk * x % mod
        s = (s + (-1) ** (k + 1) * xk * pow(k, -1, mod)) % mod
    return s


def exponent_tools(n):
    mod = P ** (n + 2)
    lg = plog(1 + P, mod, n + 4)              # valuation 1
    inv = pow((P - 1) * (lg // P), -1, P ** n)
    return mod, inv


def jexp(a, n, mod, inv):
    """j with <a> = (1+p)^j mod p^(n+1):  j = log(a^(p-1)) / ((p-1) log(1+p)) mod p^n."""
    la = plog(pow(a, P - 1, mod), mod, n + 4)
    assert la % P == 0
    return (la // P) * inv % P ** n


def chunk(args):
    n, lo, hi = args
    m = P ** (n + 1)
    mod, inv = exponent_tools(n)
    S = [0] * K
    fold = {}
    for a in range(lo, hi):
        if a % P == 0:
            continue
        lam = symbol(a, m)
        if lam == 0:
            continue
        j = jexp(a, n, mod, inv)
        w = 2 * lam                            # a and m-a
        for k in range(K):
            S[k] += comb(j, k) * w
        if n >= 3:
            fold[j % P ** (n - 2)] = fold.get(j % P ** (n - 2), 0) + w
    return S, fold


def layer_sums(n, workers):
    m = P ** (n + 1)
    half = (m - 1) // 2 + 1                    # a in [1, (m-1)/2]
    pieces = max(1, min(4 * workers, half // 2000))
    bounds = [1 + (half - 1) * i // pieces for i in range(pieces + 1)]
    jobs = [(n, bounds[i], bounds[i + 1]) for i in range(pieces)]
    if workers > 1:
        with mp.Pool(workers) as pool:
            parts = pool.map(chunk, jobs)
    else:
        parts = list(map(chunk, jobs))
    S = [sum(part[0][k] for part in parts) for k in range(K)]
    fold = {}
    for _, f in parts:
        for key, v in f.items():
            fold[key] = fold.get(key, 0) + v
    return S, fold


# ---- exact series algebra mod T^K --------------------------------------------------
def mul(f, g):
    return [sum(f[i] * g[r - i] for i in range(r + 1)) for r in range(K)]


def inv_series(f):
    g = [Fraction(0)] * K
    g[0] = Fraction(1) / f[0]
    for r in range(1, K):
        g[r] = -sum(f[i] * g[r - i] for i in range(1, r + 1)) / f[0]
    return g


def phi_series(m):
    """Phi_{p^m}(1+T) = sum_{i<p} (1+T)^(i p^(m-1)) mod T^K, exact."""
    e = P ** (m - 1)
    return [Fraction(sum(comb(i * e, r) for i in range(P))) for r in range(K)]


def signed_coeffs(S, n):
    plus = n % 2 == 1
    k = (n - 1) // 2 if plus else n // 2
    eps = (-1) ** (k + 1)
    W = [Fraction(1)] + [Fraction(0)] * (K - 1)
    for m in range(1, n + 1):
        if (m % 2 == 0) == plus:
            W = mul(W, phi_series(m))
    L = mul([Fraction(eps * s) for s in S], inv_series(W))
    prec = (n + 1) // 2 if plus else n // 2
    return ("+" if plus else "-"), L, prec


def residue(x, e):
    q = P ** e
    assert x.denominator % P != 0, "non-integral coefficient"
    return x.numerator * pow(x.denominator, -1, q) % q


def gp_table_check(gp, samples):
    script = ("E=ellinit([0,1,1,-2,0]);[M,phi]=msfromell(E,1);"
              "print(apply(x->mseval(M,phi,[oo,x]),[" +
              ",".join(f"{a}/{b}" for a, b in samples) + "]));quit\n")
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "s.gp"
        f.write_text(script)
        out = subprocess.run([gp, "-fq", str(f)], capture_output=True, text=True, check=True).stdout
    got = json.loads(out.strip().replace(" ", ""))
    want = [symbol(a, b) for a, b in samples]
    assert got == want, ("table vs mseval mismatch", got, want)
    return len(samples)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--layers", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--gp")
    args = ap.parse_args()
    rec = {"curve": "389a1 [0,1,1,-2,0]", "p": P, "table_sha256": TAB_SHA,
           "python": sys.version.split()[0], "layers": {}}
    import random
    rng = random.Random(107)
    samples = [(rng.randrange(1, P ** e), P ** e) for e in (1, 2, 3, 4, 5) for _ in range(40)]
    samples = [(a, b) for a, b in samples if a % P]
    for a, b in samples[:60]:
        assert symbol(a, b) == symbol(b - a, b), "plus-symbol evenness"
        for n in (1, 2, 3):
            mod, inv = exponent_tools(n)
            assert jexp(a, n, mod, inv) == jexp(-a % P ** (n + 1), n, mod, inv)
    for n in (1, 2, 3):                        # <a> = a/omega(a) = a^(1-p^n) mod p^(n+1) must be (1+p)^j
        mod, inv = exponent_tools(n)
        for a, _ in samples[:60]:
            assert pow(1 + P, jexp(a, n, mod, inv), P ** (n + 1)) == pow(a, 1 - P ** n, P ** (n + 1))
    if args.gp:
        rec["table_vs_mseval_samples"] = gp_table_check(args.gp, samples)
    for n in args.layers:
        S, fold = layer_sums(n, args.workers)
        assert S[0] == 0, "S_0 must vanish"
        assert S[1] % P ** n == 0, "S_1 must vanish mod p^n"
        sgn, L, prec = signed_coeffs(S, n)
        assert L[0] == 0
        row = {"sign": sgn, "precision_exponent": prec, "S_mod_p^(n+2)": [s % P ** (n + 2) for s in S],
               "c_mod_p^prec": [residue(c, prec) for c in L]}
        rec["layers"][str(n)] = row
        print(f"layer n={n}: L^{sgn} mod p^{prec}: c0..c3 = {row['c_mod_p^prec']}", flush=True)
    print(json.dumps(rec))


if __name__ == "__main__":
    main()
