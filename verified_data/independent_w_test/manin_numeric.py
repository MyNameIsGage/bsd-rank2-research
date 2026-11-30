"""Independent Manin-symbol table for a prime-conductor elliptic curve, by direct
period integration.  Written from scratch for the independent w-test; imports nothing
from verified_data/.

M+(x) := Re( 2*pi*i * int_{i inf}^{x} f(z) dz ) / Omega_0,
where f is the newform (a_1 = 1) and Omega_0 is the real period of the identity
component of E(R) for the minimal Neron differential dx/(2y + a1 x + a3).

Manin symbol (c:d) in P^1(F_N) means the path {g0 -> g inf} for any g=[[a,b],[c,d]]
in SL2(Z).  For prime N we index (1:d) by d (0<=d<N) and (0:1) by N.
(1:d) = {-1/d -> 0}.  Since rank >= 1 here, M+(0) = M+(inf) = 0 (checked numerically).
M+(-1/d) = Re(2 pi i * int_0^{-1/d} f)/Omega_0 and the Fricke substitution z=-1/(Nu)
turns int_0^{-1/d} f(z)dz into eps * int_{i inf}^{d/N} f(u)du, where f(-1/(Nu)) =
eps*N*u^2*f(u).  The last integral equals int_{z0}^{gamma z0} for gamma=[[d,b],[N,delta]]
in Gamma_0(N), with z0=(-delta+i)/N so both endpoints have imaginary part 1/N.

Inputs: a_n from PARI ellan (shared input, recorded), Omega_0 computed here by
mpmath quadrature and compared with PARI E.omega[1].
Usage: python manin_numeric.py a1 a2 a3 a4 a6 N out.json --gp GP
"""
import json, math, subprocess, sys, argparse
import numpy as np
import mpmath as mp


def gp_ellan(gp, ainv, K):
    cmd = f"E=ellinit({ainv});v=ellan(E,{K});for(i=1,#v,print(v[i]));print(ellglobalred(E)[1]);print(E.omega[1]);"
    out = subprocess.run([gp, "-q", "-f", "-D", "parisizemax=2000000000"], input=cmd,
                         capture_output=True, text=True).stdout.split()
    an = np.array([int(t) for t in out[:K]], dtype=np.float64)
    return an, int(out[K]), out[K + 1]


def omega0(ainv):
    a1, a2, a3, a4, a6 = ainv
    b2 = a1 * a1 + 4 * a2
    b4 = 2 * a4 + a1 * a3
    b6 = a3 * a3 + 4 * a6
    mp.mp.dps = 40
    roots = mp.polyroots([4, b2, 2 * b4, b6], maxsteps=200, extraprec=200)
    e1 = max(mp.re(z) for z in roots if abs(mp.im(z)) < mp.mpf(10) ** -25)
    F = lambda x: 1 / mp.sqrt(4 * x ** 3 + b2 * x ** 2 + 2 * b4 * x + b6)
    # substitution x = e1 + t^2 removes the endpoint singularity
    G = lambda t: 2 * t * F(e1 + t * t)
    val = 2 * mp.quad(G, [0, 1, 10, mp.inf])
    nreal = sum(1 for z in roots if abs(mp.im(z)) < mp.mpf(10) ** -25)
    return val, nreal


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ainv", nargs=5, type=int)
    ap.add_argument("N", type=int)
    ap.add_argument("out")
    ap.add_argument("--gp", required=True)
    ap.add_argument("--terms", type=float, default=7.5)  # number of e-folds: K = terms*N
    args = ap.parse_args()
    ainv, N = args.ainv, args.N
    K = int(args.terms * N) + 50
    an, cond, pari_omega = gp_ellan(args.gp, str(list(ainv)), K)
    assert cond == N, (cond, N)
    Om, nreal = omega0(ainv)
    Om_f = float(Om)
    n = np.arange(1, K + 1, dtype=np.float64)
    c = an / n

    def F(z):  # sum a_n q^n
        return np.sum(an * np.exp(2j * np.pi * n * z))

    def Phi(z):  # sum a_n/n q^n = 2 pi i int_{i inf}^z f
        return np.sum(c * np.exp(2j * np.pi * n * z))

    # Fricke sign: f(-1/(N u)) = eps * N * u^2 * f(u) at a point with Im u ~ 1/sqrt(N)
    u = 0.137 + 1.07j / math.sqrt(N)
    lhs = F(-1 / (N * u)); rhs = N * u * u * F(u)
    eps_num = lhs / rhs
    eps = int(round(eps_num.real))
    assert abs(eps_num - eps) < 1e-8, eps_num
    # L(E,1)-type value M+(0): 2 pi i int_{i inf}^0 f = - eps-related; compute directly
    # int_{i inf}^{0} = int_{i inf}^{i/sqrt N} + int_{i/sqrt N}^{0}; second via Fricke
    y = 1 / math.sqrt(N)
    m0 = Phi(1j * y) - eps * Phi(1j * y)  # = 2 pi i int_{i inf}^0 f
    vals = {}
    maxdev = 0.0
    tail = math.exp(-2 * math.pi * K / N) * 4 * math.sqrt(K)
    for d in range(1, N):
        delta = pow(d, -1, N)
        z0 = (-delta + 1j) / N
        z1 = d / N + 1j / N
        I = Phi(z1) - Phi(z0)
        Mm = (eps * I).real / Om_f  # M+(-1/d)
        v = -Mm  # (1:d) = M+(0) - M+(-1/d)
        vals[d] = v
    # values are in (1/2)Z (one real component) or Z (two components)
    rounded = {}
    for d, v in vals.items():
        rv = round(2 * v) / 2
        maxdev = max(maxdev, abs(v - rv))
        rounded[d] = rv
    rounded[0] = 0.0
    rounded[N] = 0.0
    # Manin relations check on P^1(F_N): x + x*S = 0, x + x*T + x*T^2 = 0
    def idx(cc, dd):
        cc %= N; dd %= N
        if cc == 0:
            return N
        return (dd * pow(cc, -1, N)) % N
    def val(cc, dd):
        return rounded[idx(cc, dd)]
    bad2 = bad3 = 0
    for k in range(N + 1):
        cc, dd = (1, k) if k < N else (0, 1)
        # S = [[0,-1],[1,0]]: (c:d)S = (d:-c)
        if val(cc, dd) + val(dd, -cc) != 0:
            bad2 += 1
        # T = [[0,-1],[1,-1]]: (c:d)T = (d : -c-d), T^2: (-c-d : c)
        if val(cc, dd) + val(dd, -cc - dd) + val(-cc - dd, cc) != 0:
            bad3 += 1
    allint = all(float(v).is_integer() for v in rounded.values())
    res = {
        "curve": list(ainv), "N": N, "terms_K": K, "fricke_eps": eps,
        "fricke_eps_numeric": [eps_num.real, eps_num.imag],
        "omega0_mpmath": mp.nstr(Om, 30), "omega0_pari": pari_omega,
        "real_roots": nreal,
        "M_plus_at_0_over_omega0": (m0.real / Om_f),
        "series_tail_bound_over_omega0": tail / Om_f,
        "max_distance_from_half_integer": maxdev,
        "all_values_integral": allint,
        "two_term_relation_failures": bad2, "three_term_relation_failures": bad3,
        "index_convention": "entry d (0<=d<N) is (1:d) = {-1/d -> 0}; entry N is (0:1) = {0 -> inf}",
        "table": [rounded[k] for k in range(N + 1)],
    }
    with open(args.out, "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "table"}, indent=1))


if __name__ == "__main__":
    main()
