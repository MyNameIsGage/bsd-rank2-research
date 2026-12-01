"""Tame quadratic Mazur-Tate witness h_r for 389a1 at one eligible split prime r (Claude, 2026-12-01).

Steps: (1) PARI re-checks eligibility, the least primitive root g and log_g(389);
(2) PARI mseval spot-checks of the numba evaluator at denominator r, and of the Fricke
partner identity M(g^k/r) = M(g^(c-k)/r); (3) the Fricke-reduced exact bin sum, checkpointed per
superblock to witness_q<q>_r<r>.partial.json; (4) moments (constant, linear, quadratic) mod q.

usage: python run_witness.py --gp GP --q 139 --r 611181424853
"""
import argparse, json, os, random, subprocess, time
import numpy as np
import mslib

HERE = os.path.dirname(os.path.abspath(__file__))


def gp_run(gp, prog):
    return subprocess.run([gp, "-q", "-s", "256M"], input=prog + "\nquit\n", text=True,
                          capture_output=True, check=True).stdout


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True); ap.add_argument("--q", type=int, required=True)
    ap.add_argument("--r", type=int, required=True); ap.add_argument("--superblocks", type=int, default=64)
    ap.add_argument("--nchunks", type=int, default=1024)
    a = ap.parse_args()
    q, r = a.q, a.r
    tag = f"witness_q{q}_r{r}"
    out = {"q": q, "r": r, "curve": "389a1 [0,1,1,-2,0]"}
    # (1) eligibility, generator and log of 389, all from PARI
    o = gp_run(a.gp, f"""E=ellinit([0,1,1,-2,0]); r={r}; q={q};
print(isprime(r)," ",(r-1)%(2*q^2)," ",ellap(E,r)," ",ellgroup(E,r)," ",lift(znprimroot(r))," ",znlog(Mod(389,r),znprimroot(r)));
print(ellap(E,q)," ",ellcard(E,q))""").split("\n")
    f = o[0].replace("[", " ").replace("]", " ").replace(",", " ").split()
    isp, rmod, ar, G1, G2, g, L389 = [int(x) for x in f]
    aq, nq = [int(x) for x in o[1].split()]
    out["eligibility"] = dict(isprime=bool(isp), r_minus_1_mod_2q2=rmod, a_r=ar, group=[G1, G2],
                              both_factors_divisible_by_q=(G1 % q == 0 and G2 % q == 0), a_q=aq, card_E_Fq=nq)
    assert isp and rmod == 0 and G1 % q == 0 and G2 % q == 0
    out["g"] = g; out["log_g_389"] = L389
    phi, inv = mslib.load_table(), mslib.inverse_table()
    # (2) spot checks against PARI mseval at this r
    rnd = random.Random(r)
    avals = [rnd.randrange(1, r) for _ in range(1500)]
    prog = "E=ellinit([0,1,1,-2,0]); M0=msfromell(E,1); M=M0[1]; xp=M0[2];\n" + "\n".join(
        f"print(mseval(M,xp,[oo,{x}/{r}]))" for x in avals)
    pv = [int(x) for x in gp_run(a.gp, prog).split()]
    mv = mslib.msym_many(np.array(avals, dtype=np.int64), np.array([r] * len(avals), dtype=np.int64), phi, inv)
    mf = [int(mslib.msym_f(x, r, phi, inv)) for x in avals]
    out["spot_check"] = dict(n=len(avals), agree_exact_division=int(sum(int(x) == y for x, y in zip(mv, pv))),
                             agree_float_division=int(sum(x == y for x, y in zip(mf, pv))),
                             nonzero=int(sum(y != 0 for y in pv)))
    m = (r - 1) // 2
    c = (m - L389) % m
    ks = [rnd.randrange(0, m) for _ in range(200)]
    prog = "E=ellinit([0,1,1,-2,0]); M0=msfromell(E,1); M=M0[1]; xp=M0[2];\n" + "\n".join(
        f"print(mseval(M,xp,[oo,{pow(g, k, r)}/{r}])-mseval(M,xp,[oo,{pow(g, (c - k) % m, r)}/{r}]))" for k in ks)
    diffs = [int(x) for x in gp_run(a.gp, prog).split()]
    out["fricke_partner_check"] = dict(n=len(ks), zero_differences=sum(d == 0 for d in diffs))
    print(json.dumps(out), flush=True)
    assert out["spot_check"]["agree_float_division"] == len(avals) and all(d == 0 for d in diffs)
    # (3) Fricke-reduced sum, checkpointed
    cc = c
    fixed = []
    if cc % 2 == 1 or m % 2 == 1:
        if cc % 2 == 0:
            cc += m
        A = (cc + 1) // 2; s0, s1 = 0, m // 2
        if m % 2 == 1:
            fixed.append((A + (m - 1) // 2) % m)
    else:
        A = cc // 2; s0, s1 = 1, m // 2
        fixed += [A % m, (A + m // 2) % m]
    part_path = os.path.join(HERE, tag + ".partial.json")
    part = json.load(open(part_path)) if os.path.exists(part_path) else {"done": {}}
    SB = a.superblocks
    bstep = (s1 - s0 + SB - 1) // SB
    t0 = time.time()
    for b in range(SB):
        if str(b) in part["done"]:
            continue
        lo, hi = s0 + b * bstep, min(s0 + (b + 1) * bstep, s1)
        sstep = (hi - lo + a.nchunks - 1) // a.nchunks
        starts = np.array([pow(g, A + lo + t * sstep, r) for t in range(a.nchunks)], dtype=np.int64)
        tb = time.time()
        S = mslib.witness_bins_fricke(r, g, q, m, c, A, lo, hi, starts, sstep, phi, inv).sum(axis=0)
        part["done"][str(b)] = dict(lo=lo, hi=hi, bins=[int(x) for x in S], seconds=round(time.time() - tb, 1))
        json.dump(part, open(part_path, "w"))
        print(f"superblock {b+1}/{SB} {round(time.time()-tb,1)}s", flush=True)
    S = [sum(part["done"][str(b)]["bins"][j] for b in range(SB)) for j in range(q)]
    for k in fixed:
        S[(-k) % q] += int(mslib.msym(pow(g, k, r), r, phi, inv))
    S = [2 * x for x in S]
    m0, m1, m2 = mslib.moments(S, q)
    out.update(fricke=dict(m=m, c=c, A=A, s_range=[s0, s1], fixed=fixed, superblocks=SB),
               bins=S, sum_bins=sum(S), moment_const=m0, moment_lin=m1, h_r=m2,
               seconds_this_run=round(time.time() - t0, 1),
               seconds_total=round(sum(v["seconds"] for v in part["done"].values()), 1))
    json.dump(out, open(os.path.join(HERE, tag + ".json"), "w"), indent=1)
    print("RESULT", json.dumps({k: out[k] for k in ("q", "r", "g", "sum_bins", "moment_const", "moment_lin", "h_r")}), flush=True)


if __name__ == "__main__":
    main()
