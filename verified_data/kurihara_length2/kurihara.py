"""Primitive two-prime Kurihara derivatives on 389a1 (Claude, 2026-12-01; new code).

For admissible l (l prime, l != 389, q; l = 1 mod q; a_l = l + 1 mod q) and n = l1 l2:
    D_n = sum_{a in (Z/n)^x} j1(a) j2(a) {oo -> a/n}^+,   j_i(a) = log_{g_i}(a mod l_i) reduced into [0, q-1],
with g_i the least primitive root mod l_i and the plus symbol in identity-component period units
(PARI msfromell(E,1)). Kim's derivative (full real period Omega^+ = 2 Omega_0) is D_n / 2 mod q.

For each pair we keep the exact q x q bin matrix B[i, j] and check:
  * sum B = 0 exactly;
  * the constant/linear moments vanish mod q (order >= 2, as Kim Thm 1.8 requires for corank 2);
  * (certifying pairs) the integer norm relation for the l1-marginal.

usage: python kurihara.py --gp GP --q 17 19 23 29 31 [--extra K]
"""
import argparse, json, os, subprocess, time, hashlib
import numpy as np
import mslib
from numba import njit, prange

HERE = os.path.dirname(os.path.abspath(__file__))
GP_ADM = r"""
E=ellinit([0,1,1,-2,0]); q=%(q)d;
lpr(p)=znprimroot(p);
{forprime(l=2,%(lmax)d, if(l==389||l==q||l%%q!=1, next); a=ellap(E,l); if((a-2)%%q, next);
 G=ellgroup(E,l); print("ADM ", l, " ", a, " ", G, " ", lift(znprimroot(l)), " ", #select(d->d%%q==0,G)))};
quit
"""


def least_primroot(p):
    fs = []
    m, f = p - 1, 2
    while f * f <= m:
        if m % f == 0:
            fs.append(f)
            while m % f == 0:
                m //= f
        f += 1
    if m > 1:
        fs.append(m)
    g = 2
    while any(pow(g, (p - 1) // f, p) == 1 for f in fs):
        g += 1
    return g


def admissible(gp, q, lmax):
    out = subprocess.run([gp, "-q", "-s", "64M"], input=GP_ADM % dict(q=q, lmax=lmax), text=True,
                         capture_output=True, check=True).stdout
    rows = []
    for line in out.splitlines():
        if not line.startswith("ADM "):
            continue
        p = line.split(" ", 1)[1]
        l, a, rest = p.split(" ", 2)
        G = json.loads(rest[:rest.index("]") + 1].replace(" ", ""))
        tail = rest[rest.index("]") + 1:].split()
        l, a = int(l), int(a)
        g = least_primroot(l)
        rows.append(dict(l=l, a=a, group=G, g=g, gp_znprimroot=int(tail[0]), fixed_dim=int(tail[1]),
                         v_l_minus_1=val(l - 1, q), v_l_plus_1_minus_a=val(l + 1 - a, q)))
    return rows


def val(x, q):
    if x == 0:
        return 99
    v = 0
    while x % q == 0:
        x //= q; v += 1
    return v


def logtab(l, g, mod):
    t = np.zeros(l, dtype=np.int64)
    a = 1
    for k in range(l - 1):
        t[a] = k % mod
        a = a * g % l
    return t


@njit(parallel=True, cache=True)
def bins2(n, l1, l2, t1, t2, q1, q2, phi, inv, nchunks):
    B = np.zeros((nchunks, q1, q2), dtype=np.int64)
    step = (n - 1 + nchunks - 1) // nchunks
    for t in prange(nchunks):
        lo = 1 + t * step
        hi = min(n, lo + step)
        for a in range(lo, hi):
            x1 = a % l1
            x2 = a % l2
            if x1 == 0 or x2 == 0:
                continue
            B[t, t1[x1], t2[x2]] += mslib.msym(a, n, phi, inv)
    return B.sum(axis=0)


@njit(cache=True)
def singleton_full(l, t, phi, inv):
    C = np.zeros(l - 1, dtype=np.int64)
    for a in range(1, l):
        C[t[a]] += mslib.msym(a, l, phi, inv)
    return C


def pair(q, A, Bd, phi, inv, nchunks=2048, norm_check=False):
    l1, l2 = A["l"], Bd["l"]
    n = l1 * l2
    t0 = time.time()
    t1, t2 = logtab(l1, A["g"], q), logtab(l2, Bd["g"], q)
    B = bins2(n, l1, l2, t1, t2, q, q, phi, inv, nchunks)
    ii = np.arange(q)
    D = int((ii[:, None] * ii[None, :] * B).sum())
    res = dict(q=q, l1=l1, l2=l2, g1=A["g"], g2=Bd["g"], n=n, D=D, D_mod_q=D % q,
               kim_full_period_mod_q=(D * pow(2, -1, q)) % q,
               fixed_dims=[A["fixed_dim"], Bd["fixed_dim"]],
               sum_bins=int(B.sum()), m_const=int(B.sum()) % q,
               m_lin1=int((ii[:, None] * B).sum()) % q, m_lin2=int((ii[None, :] * B).sum()) % q,
               bins=B.tolist(), seconds=None)
    if norm_check:
        res["norm_relation"] = norm_relation(q, A, Bd, phi, inv, nchunks)
    res["seconds"] = round(time.time() - t0, 2)
    return res


def norm_relation(q, A, Bd, phi, inv, nchunks):
    """Integer check, for (i,j) = (1,2) and (2,1): with P[e] = sum over a mod n with log_{g_i}(a mod l_i) = e
    of {oo->a/n}^+ (full logs mod l_i - 1) and C the singleton bins at l_i, test
    P = eps * (a_{l_j} C - C(. - s) - C(. + s)), s = log_{g_i}(l_j mod l_i), for eps = +1 or -1."""
    out = {}
    for (X, Y) in ((A, Bd), (Bd, A)):
        li, lj = X["l"], Y["l"]
        ti = logtab(li, X["g"], li - 1)
        tj = np.zeros(lj, dtype=np.int64)
        P = bins2(li * lj, li, lj, ti, tj, li - 1, 1, phi, inv, nchunks)[:, 0]
        C = singleton_full(li, ti, phi, inv)
        s = int(ti[lj % li])
        R = Y["a"] * C - np.roll(C, s) - np.roll(C, -s)
        out[f"{li}_over_{lj}"] = dict(plus=bool((P == R).all()), minus=bool((P == -R).all()),
                                      P_nonzero=int((P != 0).sum()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True)
    ap.add_argument("--q", type=int, nargs="+", required=True)
    ap.add_argument("--lmax", type=int, default=200000)
    ap.add_argument("--extra", type=int, default=0, help="also test all pairs among the first K admissible primes")
    ap.add_argument("--anchors", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "kurihara_pairs.json"))
    a = ap.parse_args()
    phi, inv = mslib.load_table(), mslib.inverse_table()
    report = dict(curve="389a1 [0,1,1,-2,0]",
                  manin_table_sha256=hashlib.sha256(phi.tobytes()).hexdigest(), runs=[])
    if os.path.exists(a.out):
        report = json.load(open(a.out))
    if a.anchors:
        anc = []
        for (q, l1, l2, doc) in [(5, 41, 61, -6), (7, 113, 281, -2730), (7, 113, 673, 1668),
                                 (11, 397, 991, 37852), (13, 131, 911, 3256)]:
            adm = {r["l"]: r for r in admissible(a.gp, q, 1000)}
            r = pair(q, adm[l1], adm[l2], phi, inv)
            r.pop("bins")
            r["document_integer"] = doc
            r["match"] = r["D"] == doc
            print("anchor", q, l1, l2, r["D"], doc, r["match"], flush=True)
            anc.append(r)
        report["anchors"] = anc
    for q in a.q:
        adm = admissible(a.gp, q, a.lmax)
        assert all(r["g"] == r["gp_znprimroot"] for r in adm)
        order = sorted(((j, i) for j in range(len(adm)) for i in range(j)), key=lambda p: (adm[p[0]]["l"], adm[p[1]]["l"]))
        tested = []
        first = None
        for (j, i) in order:
            r = pair(q, adm[i], adm[j], phi, inv)
            tested.append(r)
            print(f"q={q} ({r['l1']},{r['l2']}) n={r['n']} D={r['D']} D mod q={r['D_mod_q']} dims={r['fixed_dims']} "
                  f"lin={r['m_const'],r['m_lin1'],r['m_lin2']} {r['seconds']}s", flush=True)
            if r["D_mod_q"] != 0:
                first = r
                break
        cert = pair(q, adm[[k for k in range(len(adm)) if adm[k]["l"] == first["l1"]][0]],
                    adm[[k for k in range(len(adm)) if adm[k]["l"] == first["l2"]][0]], phi, inv, norm_check=True)
        print(f"q={q} norm relation {cert['norm_relation']}", flush=True)
        extra = []
        if a.extra:
            K = a.extra
            done = {(r["l1"], r["l2"]) for r in tested}
            for j in range(K):
                for i in range(j):
                    if (adm[i]["l"], adm[j]["l"]) in done:
                        continue
                    r = pair(q, adm[i], adm[j], phi, inv)
                    r.pop("bins")
                    extra.append(r)
                    print(f"  extra q={q} ({r['l1']},{r['l2']}) D mod q={r['D_mod_q']} dims={r['fixed_dims']} "
                          f"lin={r['m_const'],r['m_lin1'],r['m_lin2']} {r['seconds']}s", flush=True)
        report["runs"] = [x for x in report["runs"] if x["q"] != q]
        report["runs"].append(dict(q=q, admissible=adm[:max(a.extra, 12)], scan=tested, certificate=cert, extra=extra))
        json.dump(report, open(a.out, "w"), indent=1)


if __name__ == "__main__":
    main()
