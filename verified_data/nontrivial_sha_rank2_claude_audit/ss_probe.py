"""Claude audit Exp 6, bonus probe: 53295337.a1 (and control N=1531) at the supersingular prime p = 3 (a_3 = 0).
Own implementation of the Mazur-Tate elements theta_n = sum_{a mod 3^(n+1)} [a/3^(n+1)]^+ [a] in Z[T]/omega_n, T = gamma-1,
(coefficient of T^k = sum_y A_n[y] binom(y,k)/(2 c_inf)), with exact polynomial division by Pollack's omega-tilde^{+/-}."""
import json, math
from math import comb
import sha6_audit as H
p = 3

def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] += x * y
    return r
def ppow1T(e):                      # (1+T)^e
    return [comb(e, k) for k in range(e + 1)]
def Phi(k):                         # Phi_{p^k}(1+T) = sum_{i<p} (1+T)^(i p^(k-1))
    r = [0]
    for i in range(p): r = padd(r, ppow1T(i * p ** (k - 1)))
    return r
def pdivmod(num, den):              # den monic
    num = num[:]; q = [0] * max(len(num) - len(den) + 1, 1)
    for i in range(len(num) - len(den), -1, -1):
        c = num[i + len(den) - 1]; q[i] = c
        if c:
            for j, d in enumerate(den): num[i + j] -= c * d
    return q, num[:len(den) - 1]
def omega_tilde(n, sign):           # product of Phi_k(1+T), 1<=k<=n, k odd (sign=-) or k even (+)
    r = [1]
    for k in range(1, n + 1):
        if (k % 2 == 1) == (sign == '-'): r = pmul(r, Phi(k))
    return r
def v3(x): return "inf" if x == 0 else H.vp(abs(x), p)

def theta_report(cid, depth=5):
    A = H.kv(cid)
    N = int(A["N"].split()[0]); cinf = int(A["cinf"].split()[0]); wN = -int(A["rootno"].split()[0]); ap = int(A["ap"].split()[0])
    S = H.Symbols(N, wN, float(A["omega1"].split()[0]), H.load_an(cid))
    tabs = {d: S.table(p ** d) for d in range(0, depth + 1)}
    rep = dict(cid=cid, N=N, N_prime=A["N_prime"], ap=ap, cinf=cinf, sha_an=int(A["sha_an_round"].split()[0]), tam=int(A["tam"].split()[0]),
               iso_size=A["iso_size"].split()[0], ss_Rp_over_log2_valuations=A["ss_Rp_over_log2_valuations"], max_residual=S.maxres)
    rep["s0"] = int(tabs[0][0])
    rep["evenness_fail"] = sum(int(tabs[d][a]) != int(tabs[d][p ** d - a]) for d in range(1, depth + 1) for a in range(1, p ** d) if a % p)
    hf = hc = 0
    for d in range(1, depth):       # a_3 = 0:  sum_j s((b+j m)/(3m)) + s(b/(m/3)) = 0
        m = p ** d
        for b in range(1, m):
            if b % p == 0: continue
            lhs = sum(int(tabs[d + 1][b + j * m]) for j in range(p)) + int(tabs[d - 1][b % p ** (d - 1)] if d >= 2 else tabs[0][0])
            hc += 1; hf += lhs != ap * int(tabs[d][b])
    rep["hecke_p_checks"], rep["hecke_p_fail"] = hc, hf
    rep["symbol_gcd_v3"] = {}
    for d in range(1, depth + 1):
        nz = [abs(int(tabs[d][a])) for a in range(1, p ** d) if a % p and tabs[d][a]]
        rep["symbol_gcd_v3"][d] = "all_zero" if not nz else H.vp(math.gcd(*nz), p)
    sc = 2 * cinf; rep["theta"] = {}
    for n in range(1, depth):
        d = n + 1; q = p ** n; y = H.dlog_table(p, d); Ay = [0] * q
        for a in range(1, p ** d):
            if a % p: Ay[int(y[a])] += int(tabs[d][a])
        raw = [sum(Ay[yy] * comb(yy, k) for yy in range(k, q)) for k in range(q)]
        exact = all(x % sc == 0 for x in raw)
        full = [x // sc for x in raw] if exact else None
        th = dict(exact_integral_after_dividing_2cinf=exact, coeffs=full, v3=[v3(x) for x in full] if full else None)
        if full:
            for sg in '+-':
                w = omega_tilde(n, sg)
                if len(w) > 1:
                    qq, r = pdivmod(full, w)
                    th[f"div_by_omega_tilde_{sg}"] = dict(omega_tilde=w, remainder_zero=all(x == 0 for x in r), quotient=qq if all(x == 0 for x in r) else None,
                                                           quotient_v3=[v3(x) for x in qq] if all(x == 0 for x in r) else None)
        rep["theta"][n] = th
    return rep

if __name__ == "__main__":
    out = {}
    for cid in ("N1531_p3", "53295337a1_p3"):
        r = theta_report(cid); out[cid] = r
        print("=====", cid, {k: v for k, v in r.items() if k != "theta"})
        for n, th in r["theta"].items():
            print(" theta_%d coeffs=%s\n          v3=%s" % (n, th["coeffs"], th["v3"]))
            for sg in '+-':
                dd = th.get(f"div_by_omega_tilde_{sg}")
                if dd: print("   / omega~%s=%s : remainder_zero=%s quotient=%s quotient_v3=%s" % (sg, dd["omega_tilde"], dd["remainder_zero"], dd["quotient"], dd["quotient_v3"]))
    json.dump(out, open("receipts/ss_probe_results.json", "w"), indent=1, default=str)
