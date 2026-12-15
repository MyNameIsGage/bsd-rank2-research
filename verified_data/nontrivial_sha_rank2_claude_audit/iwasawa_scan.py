"""Claude audit Exp 6: full Taylor coefficients of the depth-d group-ring element (all k < p^(d-1)) -> (mu, lambda).
c_k = sum_y A_d[y] * binom(y, k) with A_d[y] = pushforward of the (2 cinf)-normalised Mazur-Tate masses to y = eta(a) in [0, p^(d-1)).
This is the unique degree < p^(d-1) representative of Lambda mod (omega_(d-1), p^(d-1)); its low coefficients (k < p^(d-1))
agree with those of Lambda mod p (all k) -- so a first unit coefficient is the true lambda when mu = 0 and lambda < p^(d-1)."""
import json, sys, math
from math import comb
import sha6_audit as H

def scan(cid, p, depth):
    A = H.kv(cid)
    N = int(A["N"].split()[0]); cinf = int(A["cinf"].split()[0]); wN = -int(A["rootno"].split()[0]); ap = int(A["ap"].split()[0])
    om = float(A["omega1"].split()[0])
    S = H.Symbols(N, wN, om, H.load_an(cid))
    tabs = {d: S.table(p ** d) for d in range(0, depth + 1)}
    sc = 2 * cinf; d = depth; q = p ** (d - 1)
    al = H.unit_root(ap, p, d + 2); ial = pow(al, -1, p ** (d + 2))
    y = H.dlog_table(p, d); Ay = [0] * q
    for a in range(1, p ** d):
        if a % p == 0: continue
        m = (pow(ial, d, q) * int(tabs[d][a]) - pow(ial, d + 1, q) * int(tabs[d - 1][a % p ** (d - 1)])) % q
        Ay[int(y[a])] = (Ay[int(y[a])] + m) % q
    isq = pow(sc, -1, q)
    ck = [sum(Ay[yy] * comb(yy, k) for yy in range(q) if yy >= k) * isq % q for k in range(q)]
    v = [min(H.vp(c, p), d - 1) for c in ck]
    mu = min(v); lam = v.index(mu)
    return dict(cid=cid, p=p, depth=d, modulus_exp=d - 1, mu_obs=mu, lambda_obs=lam,
                first_20_valuations=v[:20], units_k_below_p2=[k for k in range(min(q, p * p)) if v[k] == 0][:10],
                coeff_k_lt_12=ck[:12])

if __name__ == "__main__":
    P = {"389a1_p5": (5, 4), "563a1_p3": (3, 5), "10906l_D77_p5": (5, 4), "10906l_D57_p5": (5, 4),
         "8778x_Dm143_p5": (5, 4), "2590c_D44_p3": (3, 5)}
    res = []
    for cid, (p, d) in P.items():
        for dd in range(3, d + 1):
            r = scan(cid, p, dd); res.append(r)
            print(cid, "depth", dd, "mu_obs", r["mu_obs"], "lambda_obs", r["lambda_obs"], "v[:20]=", r["first_20_valuations"])
    json.dump(res, open("receipts/iwasawa_scan.json", "w"), indent=1)
