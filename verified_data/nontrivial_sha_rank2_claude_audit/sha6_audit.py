"""Stage 2 (Claude cross-audit of Season 2 Exp 6): independent modular-symbol / Mazur-Tate evaluator.

Nothing here imports or copies Antigravity's hecke_sha_engine.py / probe_53295337_ss3.py.  Inputs: a_n from PARI (ellan)
and the arithmetic receipts of arith_template.gp.  The plus symbols are built with MY Atkin-Lehner Fourier evaluator
(general split point Y = t/(m sqrt N)), the discrete log with a different route (b = a^(p-1) lands in 1+pZ_p), the unit root by
Newton iteration, and the paired depth-2 formula is re-derived from the direct depth-3 sum (Taylor step checked numerically).
"""
import json, math, re, sys, pathlib
import numpy as np
from math import gcd, comb

HERE = pathlib.Path(__file__).resolve().parent
SP = pathlib.Path("C:/Users/BanyAI/AppData/Local/Temp/claude/s/790733743853/scratchpad")
K = 4.2

def kv(cid):
    d = {}
    for line in (HERE / "receipts" / f"arith_{cid}.txt").read_text().splitlines():
        if line.startswith("KV "):
            k, v = line[3:].split("=", 1)
            d[k.strip()] = v.strip()
            for k2, v2 in re.findall(r"\s(\w+)=(\S+)", " " + line[3:].split("=", 1)[1]):
                d.setdefault(k2, v2)
    return d

def load_an(cid):
    parts = []
    for l in open(SP / f"an_{cid}.txt"):
        parts.append(np.array(l[l.index('[') + 1:l.rindex(']')].split(','), dtype=np.int64))
    a = np.concatenate(parts)
    return a.astype(np.float64) / np.arange(1, len(a) + 1, dtype=np.float64)

class Symbols:
    """Plus symbols  S(a/m) = 2 * Re(lambda(a/m)) / omega1  (integers), gcd(m,N)=1."""
    def __init__(self, N, wN, omega1, aon):
        self.N, self.wN, self.om, self.aon = N, wN, omega1, aon
        self.cache, self.maxres = {}, 0.0
    def _G(self, m, Y):
        nmax = min(len(self.aon), int(math.ceil(K / Y)))
        n = np.arange(1, nmax + 1, dtype=np.float64)
        w = self.aon[:nmax] * np.exp(-2 * math.pi * Y * n)
        B = np.bincount(np.arange(1, nmax + 1) % m, weights=w, minlength=m)
        return (m * np.fft.ifft(B)).real if m > 1 else np.array([B.sum()]), nmax
    def table(self, m, t=1.0, store=True):
        if store and t == 1.0 and m in self.cache: return self.cache[m]
        assert gcd(m, self.N) == 1
        Y1 = t / (m * math.sqrt(self.N)); Y2 = 1.0 / (self.N * m * m * Y1)
        G1, _ = self._G(m, Y1)
        G2, _ = self._G(m, Y2) if abs(t - 1.0) > 1e-12 else (G1, 0)
        out = np.zeros(m, np.int64); res = 0.0
        for a in range(m):
            if m > 1 and gcd(a, m) != 1: continue
            a2 = (-pow(self.N * a, -1, m)) % m if m > 1 else 0
            x = 2.0 * (G1[a] - self.wN * G2[a2]) / self.om
            r = round(x); res = max(res, abs(x - r)); out[a] = r
        if res > 1e-3: raise ValueError(f"m={m} t={t}: residual {res}")
        self.maxres = max(self.maxres, res)
        if store and t == 1.0: self.cache[m] = out
        return out
    def at(self, num, den):
        g = gcd(num, den); num //= g; den //= g
        return int(self.table(den)[num % den]) if den > 1 else int(self.table(1)[0])

def unit_root(ap, p, e):
    M = p ** e; x = ap % p
    for _ in range(e + 2):                      # Newton on f = x^2 - ap x + p
        f = (x * x - ap * x + p) % M; fp = (2 * x - ap) % M
        x = (x - f * pow(fp, -1, M)) % M
    assert (x * x - ap * x + p) % M == 0 and x % p
    return x

def vp(n, p):
    if n == 0: return 99
    v = 0
    while n % p == 0: n //= p; v += 1
    return v

def vfact(k, p):
    return sum(k // p ** i for i in range(1, 12))

def dlog_table(p, d):
    """y(a) in Z/p^(d-1): a = omega(a) * (1+p)^y, via b = a^(p-1) in 1+pZ."""
    mod, order = p ** d, p ** (d - 1)
    gam, pw, cur = 1 + p, {}, 1
    for j in range(order):
        pw[cur] = j; cur = cur * gam % mod
    inv = pow(p - 1, -1, order) if order > 1 else 0
    y = np.zeros(mod, np.int64)
    for a in range(1, mod):
        if a % p: y[a] = pw[pow(a, p - 1, mod)] * inv % order
    return y

def run_ordinary(cid, p, depth, ctx):
    A = kv(cid)
    N = int(A["N"].split()[0]); cinf = int(A["cinf"].split()[0]); wN = -int(A["rootno"].split()[0]); ap = int(A["ap"].split()[0]); om = float(A["omega1"].split()[0])
    S = Symbols(N, wN, om, load_an(cid))
    out = dict(cid=cid, N=N, p=p, ap=ap, cinf=cinf, tam=int(A["tam"].split()[0]), sha_an=int(A["sha_an_round"].split()[0]), v_Rgamma=int(A["v_Rgamma"].split()[0]))
    tabs = {d: S.table(p ** d) for d in range(0, depth + 1)}
    # ---- self-tests
    out["s0_is_zero"] = int(tabs[0][0]) == 0
    out["evenness_fail"] = sum(int(tabs[d][a]) != int(tabs[d][p ** d - a]) for d in range(1, depth + 1) for a in range(1, p ** d) if a % p)
    hf = hc = 0
    for d in range(1, depth):                    # T_p:  a_p s(b/p^d) = sum_j s((b+j p^d)/p^(d+1)) + s(b/p^(d-1))
        m = p ** d
        for b in range(1, m):
            if b % p == 0: continue
            lhs = sum(int(tabs[d + 1][b + j * m]) for j in range(p)) + int(tabs[d - 1][b % p ** (d - 1)] if d >= 2 else tabs[0][0])
            hc += 1; hf += lhs != ap * int(tabs[d][b])
    out["hecke_p_checks"], out["hecke_p_fail"] = hc, hf
    l = next(q for q in (7, 11, 13, 17, 19) if q != p and N % q)
    lf = lc = 0
    for d in (1, 2):                             # T_l, l coprime to N p:  a_l s(x) = sum_t s((x+t)/l) + s(l x)
        m = p ** d
        for b in range(1, m):
            if b % p == 0: continue
            lhs = sum(S.at(b + t * m, l * m) for t in range(l)) + S.at(l * b, m)
            lc += 1; lf += lhs != int(round(S.aon[l - 1] * l)) * int(tabs[d][b])
    out["hecke_l"], out["hecke_l_checks"], out["hecke_l_fail"] = l, lc, lf
    t15 = S.table(p * p, t=1.5, store=False)
    out["split_point_t1.5_equal_at_p2"] = bool(np.array_equal(t15, tabs[2]))
    out["max_fourier_residual"] = S.maxres
    # ---- Mazur-Tate measure and Taylor coefficients
    sc = 2 * cinf
    prec = depth - 1; Q = p ** prec
    al = unit_root(ap, p, depth + 2); ial = pow(al, -1, p ** (depth + 2))
    def mass(d, a, mod):                         # (2 cinf) * mu(a + p^d Z_p), mod `mod`
        return (pow(ial, d, mod) * int(tabs[d][a]) - pow(ial, d + 1, mod) * int(tabs[d - 1][a % p ** (d - 1)] if d >= 2 else tabs[0][0])) % mod
    ys = {d: dlog_table(p, d) for d in range(2, depth + 1)}
    isc = pow(sc, -1, Q)
    c = [0] * 7; minv = 99
    for a in range(1, p ** depth):
        if a % p == 0: continue
        mu = mass(depth, a, Q) * isc % Q
        minv = min(minv, vp(mu, p))
        y = int(ys[depth][a])
        for k in range(7): c[k] = (c[k] + mu * comb(y, k)) % Q
    out["depth"], out["c_mod"] = depth, Q
    out["c_k_mod_pdm1"] = c
    out["c_k_reliable_modulus_exp"] = [max(prec - vfact(k, p), 0) for k in range(7)]
    out["c_k_reliable"] = [c[k] % p ** max(prec - vfact(k, p), 0) for k in range(7)]
    out["c_k_valuation_capped"] = [min(vp(out["c_k_reliable"][k], p), out["c_k_reliable_modulus_exp"][k]) for k in range(7)]
    out["min_v_mass_at_depth_over_2cinf"] = minv
    # pushforward of the measure to Z_p (y = eta(a)): valuations of coset masses A_d[y], d = 2..depth.  All A_d[y] = 0 mod p^e
    # for every y <=> c_k = 0 mod p^e for every k < p^(d-1) (Newton basis).  (Finite-depth evidence only, not a proof for all k.)
    pf = {}
    for d in range(2, depth + 1):
        q = p ** (d - 1); isq = pow(sc, -1, q); A_ = [0] * q
        for a in range(1, p ** d):
            if a % p: A_[int(ys[d][a])] = (A_[int(ys[d][a])] + mass(d, a, q)) % q
        pf[d] = min(vp(x * isq % q, p) for x in A_)
        pf[d] = min(pf[d], d - 1)
    out["pushforward_min_v_by_depth_(cap d-1)"] = pf
    # c_2 at each depth d=3..depth (mod p^(d-1))
    c2 = {}
    for d in range(3, depth + 1):
        q = p ** (d - 1); isq = pow(sc, -1, q); s = 0
        for a in range(1, p ** d):
            if a % p == 0: continue
            y = int(ys[d][a]); s = (s + mass(d, a, q) * (y * (y - 1) // 2)) % q
        c2[d] = s * isq % q
    out["c2_by_depth_mod_p^(d-1)"] = c2
    # ---- depth-2 parents: raw moments, Taylor step, paired formula with const/corr split
    P2, P3 = p * p, p ** 3
    y3 = ys[3] if 3 in ys else dlog_table(p, 3)
    taylor_ok = all((int(y3[b + j * P2]) - int(y3[b]) - p * j * pow(b, -1, p)) % P2 == 0 for b in range(1, P2) if b % p for j in range(p))
    out["taylor_step_y(b+jp^2)=y(b)+p*j/b_mod_p^2"] = taylor_ok
    isc2 = pow(sc, -1, P2); ia2 = ial % P2; ia3 = pow(ial, 3, P2)
    inv2p = (p + 1) // 2
    const_all = corr_all = const_pair = corr_pair = 0; dist_fail = 0
    for b in range(1, P2):
        if b % p == 0: continue
        m2 = mass(2, b, P2); yb = int(y3[b]); bin2 = yb * (yb - 1) // 2 % P2
        Sb = sum(j * int(tabs[3][b + j * P2]) for j in range(p)) % p
        corr = p * ((yb - inv2p) % p) * (ia3 % p) * pow(b, -1, p) * Sb % P2
        # distribution relation: sum_j mass_3(b + j p^2) == mass_2(b) (mod p^2)
        dist_fail += (sum(mass(3, b + j * P2, P2) for j in range(p)) - m2) % P2 != 0
        const_all = (const_all + bin2 * m2) % P2; corr_all = (corr_all + corr) % P2
        if 2 * b < P2:
            const_pair = (const_pair + 2 * bin2 * m2) % P2; corr_pair = (corr_pair + 2 * corr) % P2
    out["distribution_relation_fail"] = int(dist_fail)
    out["paired_const_mod_p2"] = const_pair * isc2 % P2
    out["paired_corr_mod_p2"] = corr_pair * isc2 % P2
    out["c2_paired_mod_p2"] = (const_pair + corr_pair) * isc2 % P2
    out["c2_unpaired_parents_mod_p2"] = (const_all + corr_all) * isc2 % P2
    out["c2_direct_depth3_mod_p2"] = c2[3] % P2
    # raw moments at depth 2 (full normalisation) and depth 3
    M = {}
    for d in (2, 3):
        q = P2; s0 = s1 = 0
        for a in range(1, p ** d):
            if a % p == 0: continue
            mu = mass(d, a, q) * isc2 % q; y = int(ys[d][a]) if d in ys else int(y3[a])
            s0 = (s0 + mu) % q; s1 = (s1 + mu * y) % q
        M[d] = (s0, s1)
    out["M0_M1_depth2_mod_p2"] = M[2]; out["M0_M1_depth3_mod_p2"] = M[3]
    # ---- BSD prediction (from the PARI arithmetic receipt)
    for k in (2, 3, 4, 5): out[f"pred_mod_p^{k}"] = int(A[f"pred_mod_p^{k}"].split()[0])
    out["v_pred"] = int(A["v_pred"].split()[0])
    out["arith"] = {k: A[k] for k in A if k not in ("L1",)}
    return out

if __name__ == "__main__":
    P = {"389a1_p5": (5, 4), "563a1_p3": (3, 5), "10906l_D77_p5": (5, 4), "10906l_D57_p5": (5, 4),
         "8778x_Dm143_p5": (5, 4), "2590c_D44_p3": (3, 5)}
    ids = sys.argv[1:] or list(P)
    for cid in ids:
        p, d = P[cid]
        r = run_ordinary(cid, p, d, None)
        (HERE / "receipts").mkdir(exist_ok=True)
        json.dump(r, open(HERE / "receipts" / f"result_{cid}.json", "w"), indent=1, default=str)
        sk = {k: v for k, v in r.items() if k != "arith"}
        print(cid, json.dumps(sk, default=str))
