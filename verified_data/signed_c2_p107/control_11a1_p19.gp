\\ Dictionary control: rank-0 curve 11a1 at its supersingular prime p = 19 (a_19 = 0).
\\ Compares the Manin-symbol signed series (signed_gp.gp) with PARI's mspadicseries,
\\ whose output is a pair of series in PARI's D_p basis (omega, phi(omega)).
\\ Hypothesis tested (derived in README): series_omega = kappa*L^+*log^+, series_phiomega = -kappa*L^-*log^-.
default(parisizemax, 2000000000);
read("signed_gp.gp");
E = ellinit([0,-1,1,-10,-20]); p = 19; K = 4;
check(ellglobalred(E)[1] == 11 && ellap(E,p) == 0, "control setup");
[M, phi] = msfromell(E, 1);
lam0 = mseval(M, phi, [oo, 0]);
print("PARI ", version(), "; 11a1, p=", p, "; lambda(0) = mseval([oo,0]) = ", lam0, "; L(E,1)/Omega^+_conn = ", lfun(E,1)/E.omega[1]);
R = vector(4, n, signed_from_bins(layerbins(M, phi, p, n), p, n, K));
for (n = 1, 4, show(Str("layer n=", n), p, R[n]));
check(R[1][2][1] == (p-1)*lam0 && R[2][2][1] == 2*lam0, "interpolation L^+(0)=(p-1)lambda(0), L^-(0)=2lambda(0)");
check(R[3][2][1] == R[1][2][1] && R[4][2][1] == R[2][2][1], "constant terms stable across layers");
for (i = 2, K, check(Mod(R[3][2][i] - R[1][2][i], p) == 0 && Mod(R[4][2][i] - R[2][2][i], p) == 0, "layer compatibility"));
print("PASS interpolation and layer compatibility");
\\ PARI built-in
nP = 8;
Wp = mspadicinit(M, p, nP, 1); mu = mspadicmoments(Wp, phi); S = mspadicseries(mu);
print("PARI series_omega   = ", S[1]);
print("PARI series_phiomega = ", S[2]);
\\ log^pm as power series in T, product truncated where factors are 1 mod p^(nP+2)
\\ log^pm mod T^K; factor m differs from 1 by O(p^(m-2)) in these degrees, so m <= 2*nP+6 suffices
logpm(par) = { my(P = 1/p + O('T^K)); for (m = 1, 2*nP+6, if (m % 2 == par, P *= phiser(p, m, K)/p)); P };
Lp = Ser(R[3][2], 'T) + O('T^K); Lm = Ser(R[4][2], 'T) + O('T^K);
A = Lp * logpm(0); B = -Lm * logpm(1);
\\ PARI's series are in variable x; layer n=3 (+) and n=4 (-) fix c_1..c_3 mod p^2 only,
\\ so A, B coefficients of T^i (i>=1) are known mod p^(2-1) after the 1/p in log^pm.
kappa = polcoef(S[1],0) / polcoef(A,0,'T);
print("kappa from omega constant term = ", kappa, "; phiomega constant ratio = ", polcoef(S[2],0)/polcoef(B,0,'T));
{
for (i = 0, K-1,
  print("T^", i, ": v_p(PARI omega - L^+log^+) = ", valuation(polcoef(S[1],i) - polcoef(A,i,'T), p),
        " ; v_p(PARI phiomega + L^-log^-) = ", valuation(polcoef(S[2],i) - polcoef(B,i,'T), p),
        " ; v_p of the terms: ", [valuation(polcoef(S[1],i),p), valuation(polcoef(S[2],i),p)]));
}
quit
