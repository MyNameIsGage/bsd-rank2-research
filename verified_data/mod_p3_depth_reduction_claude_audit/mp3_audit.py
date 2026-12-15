"""Claude cross-audit of Season 2 Experiment 7 (mod p^3 Hecke-row depth reduction): independent numerics.
Own code only.  Symbols: my Atkin-Lehner Fourier evaluator (imported from the Exp 6 audit folder, written before Exp 7 existed).
S(x) = 2 Re lambda(x)/omega_1 (integers); mu = (alpha^-d S_d(b) - alpha^-(d+1) S_(d-1)(b)) / (2 c_inf).
Checks per (curve, p):
  A. direct depth-4 Riemann sum: c_0..c_2 mod p^3, raw moments M_0..M_2, (M_2-M_1)/(2 c_inf)
  B. formula (1) of proof.md at d = 2 over depth-2 parents (unpaired, paired b < p^2/2, centred digits), with the six-term split
  C. raw-moment path through formula (2) at depth 3
  D. term-dropping falsifications (nested, square, U -> 1)
  E. shifted formula, d = 3, r = p, p+1 vs direct depth-5 sum (p = 3, 5, 7)
  F. numerical p-adic BSD prediction (from PARI receipt)
"""
import sys, json, re, pathlib
from fractions import Fraction
from math import comb
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "nontrivial_sha_rank2_claude_audit"))
import numpy as np
import sha6_audit as H

HERE = pathlib.Path(__file__).resolve().parent
SP = H.SP

def kv(tag):
    d = {}
    for line in (HERE / "receipts" / f"arith_{tag}.txt").read_text().splitlines():
        if line.startswith("KV "):
            k, v = line[3:].split("=", 1); d[k.strip()] = v.strip()
            for k2, v2 in re.findall(r"\s(\w+)=(\S+)", " " + v): d.setdefault(k2, v2)
    return d

def load_an(tag):
    parts = [np.array(l[l.index('[') + 1:l.rindex(']')].split(','), dtype=np.int64) for l in open(SP / f"an7_{tag}.txt")]
    a = np.concatenate(parts); return a.astype(np.float64) / np.arange(1, len(a) + 1, dtype=np.float64)

def modinv(a, q): return pow(a % q, -1, q)

def frac_mod(f, q):
    f = Fraction(f)
    assert f.denominator % CUR_P != 0, f"non-integral {f}"
    return f.numerator * modinv(f.denominator, q) % q

def U_mod(p, q):          # U = p / log_p(1+p) = 1/(sum_{k>=1} (-1)^(k+1) p^(k-1)/k)
    s = sum(Fraction((-1) ** (k + 1) * p ** (k - 1), k) for k in range(1, 40))
    # drop terms of valuation >= 6
    return modinv(frac_mod(s, q), q)

class Ctx: pass

def polys(r, y):
    """F_r(y), F_r'(y), F_r''(y)/2 as Fractions (exact), y integer."""
    # F = prod_{i<r}(y-i)/r!
    num = [Fraction(1)]
    for i in range(r):
        new = [Fraction(0)] * (len(num) + 1)
        for k, c in enumerate(num): new[k + 1] += c; new[k] -= c * i
        num = new
    num = [c / np.prod([float(1)]) if False else c for c in num]
    from math import factorial
    num = [c / factorial(r) for c in num]
    F = sum(c * Fraction(y) ** k for k, c in enumerate(num))
    F1 = sum(k * c * Fraction(y) ** (k - 1) for k, c in enumerate(num) if k >= 1)
    F2h = sum(k * (k - 1) * c * Fraction(y) ** (k - 2) for k, c in enumerate(num) if k >= 2) / 2
    return F, F1, F2h

def run(tag, p, do_shift=True):
    global CUR_P; CUR_P = p
    A = kv(tag); N = int(A["N"].split()[0]); cinf = int(A["cinf"].split()[0]); wN = -int(A["rootno"].split()[0]); ap = int(A["ap"].split()[0])
    om = float(A["omega1"].split()[0]); D = 6 if p == 3 else 5 if p <= 7 else 4
    S = H.Symbols(N, wN, om, load_an(tag))
    T = {d: S.table(p ** d) for d in range(0, D + 1)}
    sc = 2 * cinf; Q = p ** 3; BIG = p ** 10
    al = H.unit_root(ap, p, 12); ial = pow(al, -1, p ** 12)
    ytab = {d: H.dlog_table(p, d) for d in range(3, D + 1)}
    out = dict(tag=tag, p=p, N=N, cinf=cinf, ap=ap, max_residual=float(S.maxres))
    # --- self-tests
    out["evenness_fail"] = sum(int(T[d][a]) != int(T[d][p ** d - a]) for d in range(1, D + 1) for a in range(1, p ** d) if a % p)
    hf = hc = 0
    for d in range(1, D):
        m = p ** d
        for b in range(1, m):
            if b % p == 0: continue
            lhs = sum(int(T[d + 1][b + j * m]) for j in range(p)) + int(T[d - 1][b % p ** (d - 1)] if d >= 2 else T[0][0])
            hc += 1; hf += lhs != ap * int(T[d][b])
    out["hecke_p"] = (hc, hf); out["s0"] = int(T[0][0])
    def mass(d, a): return (pow(ial, d, BIG) * int(T[d][a]) - pow(ial, d + 1, BIG) * int(T[d - 1][a % p ** (d - 1)] if d >= 2 else T[0][0])) % BIG
    isc = modinv(sc, Q)
    # --- A. direct depth 4
    y4 = ytab[4]
    c = [0, 0, 0]; Mraw = [0] * 5
    for a in range(1, p ** 4):
        if a % p == 0: continue
        mu = mass(4, a); y = int(y4[a])
        for r in range(3): c[r] = (c[r] + mu * comb(y, r)) % Q
        for r in range(5): Mraw[r] = (Mraw[r] + mu * y ** r) % Q
    c = [x * isc % Q for x in c]; M = [x * modinv(2, Q) % Q for x in Mraw]  # M_3, M_4: y mod p^3 only (monomials, fine)    # M_j = c_inf * int eta^j dmu  (connected period)
    out["direct4_c"] = c; out["direct4_M"] = M[:3]; out["direct4_M3_M4"] = M[3:]
    out["raw_conversion_c2"] = (M[2] - M[1]) * modinv(2 * cinf, Q) % Q
    out["pred_p3"] = int(A["pred_mod_p^3"].split()[0]) if "/" not in A["pred_mod_p^3"] else None
    out["v_Rgamma"] = int(A["v_Rgamma"].split()[0]); out["sha_an"] = int(A["sha_an_round"].split()[0])
    # --- B. formula (1), d = 2, r = 2
    U = U_mod(p, p ** 3); Z3 = p ** 3
    def reduced(r, d, m, digits="std", drop=(), Uone=False):
        parts = np.zeros(6, dtype=object); half = np.zeros(6, dtype=object)
        dig = list(range(p)) if digits == "std" else list(range(-(p - 1) // 2, (p - 1) // 2 + 1))
        T1 = sum(dig); T2 = sum(t * t for t in dig)
        yt = ytab[m + 4] if (m + 4) in ytab else H.dlog_table(p, m + 4)
        Uv = 1 if Uone else U
        for b in range(1, p ** d):
            if b % p == 0: continue
            y = int(yt[b]); F, F1, F2h = polys(r, y)
            Fm = frac_mod(F, BIG); F1m = frac_mod(F1 * p ** m, BIG); F2m = frac_mod(F2h * p ** (2 * m), BIG)
            sd = int(T[d][b]); ib = modinv(b, BIG)
            S1 = sum(t * int(T[d + 1][(b + p ** d * t) % p ** (d + 1)]) for t in dig)
            S2 = sum(t * t * int(T[d + 1][(b + p ** d * t) % p ** (d + 1)]) for t in dig)
            Dd = sum(u * int(T[d + 2][(b + p ** d * t + p ** (d + 1) * u) % p ** (d + 2)]) for t in dig for u in dig)
            iad = lambda k: pow(ial, k, BIG)
            v = [mass(d, b) * Fm,
                 p * Uv * ib * iad(d + 1) * S1 * F1m,
                 -p * Uv * ib * iad(d + 2) * sd * T1 * F1m,
                 p * p * ib * iad(d + 2) * Dd * F1m,
                 p * p * ib * ib * iad(d + 1) * S2 * F2m,
                 -p * p * ib * ib * iad(d + 2) * sd * T2 * F2m]
            v = [x % Q for x in v]
            parts += np.array(v, dtype=object)
            if 2 * b < p ** d: half += np.array(v, dtype=object)
        unp = [x % Q * isc % Q for x in parts]
        pair = [2 * x % Q * isc % Q for x in half]
        return unp, pair
    unp, pair = reduced(2, 2, 0, "std"); cu, cp_ = reduced(2, 2, 0, "cent")
    out["B_unpaired_parts_std"] = unp; out["B_paired_parts_std"] = pair
    out["B_unpaired_total_std"] = sum(unp) % Q; out["B_paired_total_std"] = sum(pair) % Q
    out["B_paired_parts_centred"] = cp_; out["B_paired_total_centred"] = sum(cp_) % Q; out["B_unpaired_total_centred"] = sum(cu) % Q
    # --- D. term-dropping falsifications (paired, std digits)
    drops = {}
    for name, idx in (("no_nested", [3]), ("no_square_new", [4]), ("no_square_old", [5]), ("no_first_old", [2]), ("no_square_any", [4, 5])):
        drops[name] = (sum(pair) - sum(pair[i] for i in idx)) % Q
    drops["U_to_1"] = sum(reduced(2, 2, 0, "std", Uone=True)[1]) % Q
    out["D_drops_paired_std"] = drops
    # --- C. raw-moment path through formula (2), depth 3, j = 0, 1, 2
    Mr = [0, 0, 0]
    y3 = ytab[4]   # y mod p^3 of the integer lift a < p^3 (eta needs a mod p^4)
    for a in range(1, p ** 3):
        if a % p == 0: continue
        y = int(y3[a]); ia = modinv(a, BIG)
        S13 = sum(u * int(T[4][(a + p ** 3 * u) % p ** 4]) for u in range(p))
        for j in range(3):
            v = mass(3, a) * y ** j + (p * p * pow(ial, 4, BIG) * ia * S13 * (j * y ** (j - 1) if j else 0))
            Mr[j] = (Mr[j] + v) % Q
    Mr = [x * modinv(2, Q) % Q for x in Mr]
    out["C_raw_M"] = Mr; out["C_raw_c2"] = (Mr[2] - Mr[1]) * modinv(2 * cinf, Q) % Q
    # --- E. shifted formula d = m+2 vs direct depth m+4 sum (r >= p; p = 3 also reaches r in [p^2, p^3))
    if do_shift and D >= 5:
        res = {}
        rl = [3, 4, 5, 6, 7, 8, 9, 10, 12, 18, 26] if p == 3 else [p, p + 1]
        for r in rl:
            m_ = 0
            while p ** (m_ + 1) <= r: m_ += 1
            dd = m_ + 4
            if dd > D: continue
            yt = ytab[dd]; s = 0
            for a in range(1, p ** dd):
                if a % p: s = (s + mass(dd, a) * comb(int(yt[a]), r)) % Q
            direct = s * isc % Q
            unp_s, pair_s = reduced(r, m_ + 2, m_, "std"); _, pair_c = reduced(r, m_ + 2, m_, "cent")
            res[r] = dict(m=m_, direct=direct, shifted_unpaired=sum(unp_s) % Q, shifted_paired=sum(pair_s) % Q, shifted_paired_centred=sum(pair_c) % Q)
        out["E_shifted"] = res
    return out

if __name__ == "__main__":
    tags = sys.argv[1:] or ["389a1_p5", "389a1_p7", "389a1_p11", "709a1_p5", "709a1_p7", "389a1_p3", "709a1_p3", "571b1_p5", "433a1_p5"]
    allr = {}
    for tag in tags:
        p = int(tag.split("_p")[1]); r = run(tag, p); allr[tag] = r
        json.dump(r, open(HERE / "receipts" / f"mp3_{tag}.json", "w"), indent=1, default=str)
        print(json.dumps({k: v for k, v in r.items()}, default=str))
