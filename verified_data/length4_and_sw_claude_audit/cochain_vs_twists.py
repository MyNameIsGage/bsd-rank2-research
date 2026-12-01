"""Test the 53295337.a1 cochain table against PARI twisted L-values, with no Codex code (Claude, 2026-12-01).
For an even primitive character chi mod r (gcd(r, N) = 1), with M+(a/r) = Re{oo -> a/r}/Omega,
    sum_{a mod r} chi(a) M+(a/r) = tau(chi) L(E, chi-bar, 1) / Omega,     tau(chi) = sum_a chi(a) e(a/r),
since sum_a chi(a) f(z + a/r) = tau(chi) f_{chi-bar}(z) and 2 pi i int_0^{i oo} f_chi = -L(f_chi, 1) is matched by
the orientation {oo -> a/r}. The left side uses the cochain (halved paired values) through primelevel.py;
the right side uses PARI lfuntwist. Characters of order 3, and the quadratic character when r = 1 mod 4, are even. Writes cochain_vs_twists.json.
usage: python cochain_vs_twists.py TABLE GP r1 r2 ..."""
import json, os, subprocess, sys
import numpy as np
import primelevel as pl

HERE = os.path.dirname(os.path.abspath(__file__))
N = 53295337
phi = np.fromfile(sys.argv[1], dtype=np.int8).astype(np.int64)
GP = sys.argv[2]
rs = [int(x) for x in sys.argv[3:]]
inv = pl.inverse_table(N)
vals = {}
for r in rs:
    v = [0] + [int(pl.msym(a, r, phi, N, inv, 0)) for a in range(1, r)]
    assert all((v[a] + v[r - a]) % 2 == 0 for a in range(1, r))  # paired sums are even
    vals[r] = v  # raw path sums of the paired table; M+ = value / 2 (applied in GP)
prog = r"""
default(realprecision, 30);
E = ellinit([1,-1,0,94,9]); Om = E.omega[1];
print("N ", ellglobalred(E)[1], "  disc ", E.disc, "  Omega ", Om);
test(r, M) =
{
  my(G = znstar(r, 1), g = lift(G.gen[1]), out = List());
  my(es = if ((r - 1) % 3 == 0, [(r - 1)/3, 2*(r - 1)/3], []));
  if ((r - 1) % 4 == 0, es = concat(es, [(r - 1)/2]));
  foreach (es, e,
    my(chi = [e], cv = a -> exp(2*Pi*I*e*znlog(Mod(a, r), Mod(g, r))/(r - 1)), S, tau, L, chibar = [(r - 1) - e], t);
    S = sum(a = 1, r - 1, cv(a) * M[a + 1]) / 2;
    tau = sum(a = 1, r - 1, cv(a) * exp(2*Pi*I*a/r));
    t = getabstime();
    L = lfun(lfuntwist(E, [G, chibar]), 1);
    listput(out, [r, e, S, tau * L / Om, abs(S - tau * L / Om), (getabstime() - t)/1000.]));
  Vec(out);
}
"""
for r in rs:
    prog += f"\nprint(\"ROW \", test({r}, {vals[r]}));"
prog += "\nquit\n"
res = subprocess.run([GP, "-q", "-s", "8G"], input=prog, text=True, capture_output=True, timeout=1800)
print(res.stdout[-4000:], res.stderr[-2000:])
json.dump(dict(cochain_values={str(r): vals[r] for r in rs}, gp_output=res.stdout), open(os.path.join(HERE, "cochain_vs_twists_" + "_".join(map(str, rs)) + ".json"), "w"), indent=1)
