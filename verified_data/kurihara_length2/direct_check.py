"""Independent recomputation of the certifying Kurihara pairs directly in PARI/GP (Claude, 2026-12-01).

Each gp process builds its own discrete-log tables from znprimroot, evaluates PARI mseval of
msfromell(E,1) on {oo -> a/n} for every unit a in its slice of [1, n-1], and returns the q x q
integer bin matrix. No numba code, Manin table or continued fractions are used.

usage: python direct_check.py --gp GP --workers 24
"""
import argparse, json, os, subprocess
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
GP = r"""
E=ellinit([0,1,1,-2,0]); M0=msfromell(E,1); M=M0[1]; xp=M0[2];
q=%(q)d; l1=%(l1)d; l2=%(l2)d; n=l1*l2;
mk(l)={my(g=znprimroot(l),T=vector(l-1),x=Mod(1,l)); for(k=0,l-2, T[lift(x)]=k%%q; x*=g); T};
T1=mk(l1); T2=mk(l2); B=matrix(q,q);
{for(a=%(lo)d,%(hi)d-1, my(x1=a%%l1,x2=a%%l2); if(x1&&x2, B[T1[x1]+1,T2[x2]+1]+=mseval(M,xp,[oo,a/n])))};
print("G ", lift(znprimroot(l1)), " ", lift(znprimroot(l2)));
print("B ", B);
quit
"""


def chunk(gp, q, l1, l2, lo, hi):
    out = subprocess.run([gp, "-q", "-s", "256M"], input=GP % dict(q=q, l1=l1, l2=l2, lo=lo, hi=hi),
                         text=True, capture_output=True, check=True).stdout
    line = [l for l in out.splitlines() if l.startswith("B ")][0][2:]
    rows = line.strip()[1:-1].split(";")
    g = [int(x) for x in [l for l in out.splitlines() if l.startswith("G ")][0].split()[1:]]
    return g, [[int(v) for v in r.split(",")] for r in rows]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gp", required=True); ap.add_argument("--workers", type=int, default=24)
    a = ap.parse_args()
    d = json.load(open(os.path.join(HERE, "kurihara_pairs.json")))
    res = []
    for run in d["runs"]:
        c = run["certificate"]
        q, l1, l2, n = c["q"], c["l1"], c["l2"], c["n"]
        W = a.workers
        cuts = [1 + (n - 1) * i // W for i in range(W + 1)]
        with ThreadPoolExecutor(W) as ex:
            parts = list(ex.map(lambda i: chunk(a.gp, q, l1, l2, cuts[i], cuts[i + 1]), range(W)))
        gs = parts[0][0]
        B = [[sum(p[1][i][j] for p in parts) for j in range(q)] for i in range(q)]
        D = sum(i * j * B[i][j] for i in range(q) for j in range(q))
        same = B == c["bins"]
        r = dict(q=q, l1=l1, l2=l2, n=n, gp_generators=gs, numba_generators=[c["g1"], c["g2"]],
                 D=D, D_mod_q=D % q, bins_identical_to_numba=same, D_identical=(D == c["D"]))
        print(r, flush=True)
        res.append(r)
    json.dump(res, open(os.path.join(HERE, "direct_check.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
