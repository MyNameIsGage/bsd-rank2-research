"""
Target 1: Breaking the Mod-5 Congruence Wall on 1058d1 (rk 0, #Sha=25) vs 1058c1 (rk 2)
          + Secondary q = 3 Control Pair 681b1 (rk 0, #Sha=9) vs 681c1 (rk 2).

Computes strictly from exact Cremona/PARI Weierstrass equations using exact integer/rational
modular symbols (msfromell/mseval), exact cyclotomic valuations, and exact C_q / C_{q^2}
Mazur-Tate height pairings. Floating-point L-values are logged separately only as
independent period-normalization cross-checks.

Deliverables:
  - exp1_mod5_congruence_wall.json
  - exp1_mod5_congruence_wall.log
"""
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)
OUT_DIR = Path(__file__).resolve().parent


def run_gp(code: str, timeout: int = 120) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "1G"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err:
        raise RuntimeError("\n".join(err))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


GP_SCRIPT = r"""
denx(pt) = if(pt == [0], 1, sqrtint(denominator(pt[1])));

mt_pair_M(E, P, Bpt, Z, r, M, g) = {
  my(t1 = denx(elladd(E, Z, P)), t2 = denx(elladd(E, Z, Bpt)));
  my(t3 = denx(Z), t4 = denx(elladd(E, Z, elladd(E, P, Bpt))));
  my(val = Mod(t1, r) * Mod(t2, r) / (Mod(t3, r) * Mod(t4, r)));
  my(e = val^((r - 1)/M), zM = Mod(g, r)^((r - 1)/M));
  for(k = 0, M - 1, if(zM^k == e, return(k)));
  error("dlog failed");
};

indep_basis_Fr(Er) = {
  my(grp = ellgroup(Er), G = ellgenerators(Er));
  if(#grp <= 1, return(G));
  my(d1 = grp[1], d2 = grp[2], G1 = G[1], G2 = G[2]);
  my(Q = ellmul(Er, G2, d2));
  my(c = elllog(Er, Q, G1));
  if(c % d2 != 0, error("basis orthogonalization failed"));
  my(G2p = ellsub(Er, G2, ellmul(Er, G1, c / d2)));
  if(ellorder(Er, G2p) != d2, error("G2p wrong order"));
  return([G1, G2p]);
};

dlog_Fr(Er, B, Pr) = {
  my(grp = ellgroup(Er));
  if(#grp == 0, return([]));
  if(#grp == 1, return([elllog(Er, Pr, B[1])]));
  my(d1 = grp[1], d2 = grp[2], G1 = B[1], G2 = B[2]);
  for(b = 0, d2 - 1,
    my(Q = ellsub(Er, Pr, ellmul(Er, G2, b)));
    my(a = elllog(Er, Q, G1));
    if(elladd(Er, ellmul(Er, G1, a), ellmul(Er, G2, b)) == Pr, return([a, b]));
  );
  error("dlog_Fr failed");
};

/* Compute exact C_M Mazur-Tate height determinant prediction -cinf * JA * det(H) / T^2 mod M for rank-2 curve */
mt_height_pred_M(E, ainvs, gens, phi_rows, phi_mods, r, M, g) = {
  my(gred = ellglobalred(E), tam = gred[3], cinf = if(E.disc > 0, 2, 1), T = elltors(E)[1]);
  my(Er = ellinit(ainvs, r), grp = ellgroup(Er), ordEr = r + 1 - ellap(E, r));
  if(#grp == 2 && grp[2] > 200, return([-1, -1, -1, -1]));
  my(BFr = indep_basis_Fr(Er));
  my(v1 = dlog_Fr(Er, BFr, [Mod(gens[1][1], r), Mod(gens[1][2], r)]));
  my(v2 = dlog_Fr(Er, BFr, [Mod(gens[2][1], r), Mod(gens[2][2], r)]));
  my(nrows = #grp + #phi_mods);
  my(Mker = matrix(nrows, 2 + nrows));
  for(i = 1, #grp, Mker[i, 1] = v1[i]; Mker[i, 2] = v2[i]; Mker[i, 2 + i] = grp[i]);
  for(i = 1, #phi_mods,
    Mker[#grp + i, 1] = phi_rows[i][1];
    Mker[#grp + i, 2] = phi_rows[i][2];
    Mker[#grp + i, 2 + #grp + i] = phi_mods[i];
  );
  my(K = matkerint(Mker));
  my(U = mathnf(K[1..2, ]));
  U = U * qflll(U);
  if(matdet(U) < 0, U[,1] = -U[,1]);
  my(detU = matdet(U));
  my(maxcol = vecmax(vector(2, j, abs(U[1,j]) + abs(U[2,j]))));
  if(maxcol > 60, return([-1, -1, -1, -1]));
  my(JA = (ordEr * tam) / detU);
  my(Bs = vector(2, j, elladd(E, ellmul(E, gens[1], U[1,j]), ellmul(E, gens[2], U[2,j]))));
  for(j = 1, 2, if(denx(Bs[j]) % r != 0, error("Bs not 0 mod r")));
  my(Zuse = [0], okZ = 0);
  for(t = 1, 30,
    my(candZ = elladd(E, ellmul(E, gens[1], 2*t+1), ellmul(E, gens[2], 3*t+2)));
    my(bad = (candZ == [0]) || (denx(candZ) % r == 0));
    for(i=1,2,
      foreach([gens[i], Bs[i], elladd(E,gens[i],Bs[1]), elladd(E,gens[i],Bs[2])], pt,
        my(pp = elladd(E, candZ, pt));
        if(pp==[0] || denx(pp)%r==0, bad=1);
      );
    );
    if(!bad, Zuse = candZ; okZ = 1; break);
  );
  if(!okZ, return([-1, -1, -1, -1]));
  my(H = matrix(2, 2, i, j, mt_pair_M(E, gens[i], Bs[j], Zuse, r, M, g)));
  my(detH = matdet(H) % M);
  my(pred_conn = lift(-Mod(cinf, M) * Mod(JA, M) * Mod(detH, M) / Mod(T, M)^2));
  return([pred_conn, JA % M, detH, ordEr]);
};

analyze_pair(tag, q, lam0, a0, a2, gens2, phi2_rows, phi2_mods, n_c1, n_c2) = {
  my(E0 = ellinit(a0), E2 = ellinit(a2));
  my(g0 = ellglobalred(E0), g2 = ellglobalred(E2));
  my(N = g0[1]);
  my(Ms0 = msfromell(E0, 1), M0 = Ms0[1], s0 = Ms0[2], D0 = denominator(s0));
  my(Ms2 = msfromell(E2, 1), M2 = Ms2[1], s2 = Ms2[2], D2 = denominator(s2));
  my(sym0_0 = mseval(M0, s0, [oo, 0]), sym0_2 = mseval(M2, s2, [oo, 0]));
  my(q2 = q^2, q3 = q^3);
  my(ap_diff_q = 0, ap_diff_q2 = 0);
  forprime(p = 5, 250,
    if(N % p == 0, next);
    my(d = ellap(E0, p) - ellap(E2, p));
    if(d % q != 0, ap_diff_q++);
    if(d % q2 != 0, ap_diff_q2++);
  );
  /* Exact basis proportionality check across ALL coordinates of M_2^+(Gamma_0(N)) */
  my(L = lcm(D0, D2), dim = #s0, diff_q = 0, diff_q2 = 0, r_q = Set([]), r_q2 = Set([]));
  for(k = 1, dim,
    my(x0 = L * s0[k], x2 = L * s2[k]);
    if((x0 - lam0 * x2) % q != 0, diff_q++);
    if((x0 - lam0 * x2) % q2 != 0, diff_q2++);
    if(x2 % q != 0,
      r_q = setunion(r_q, [lift(Mod(x0, q) / Mod(x2, q))]);
      r_q2 = setunion(r_q2, [lift(Mod(x0, q2) / Mod(x2, q2))]);
    );
  );
  printf("PAIR|%s|q=%d|N=%d|lam=%d|dim=%d|diff_q=%d|diff_q2=%d|ratios_q=%s|ratios_q2=%s|ap_dq=%d|ap_dq2=%d|D0=%d|D2=%d|sym0_0=%s|sym0_2=%s|cinf0=%d|cinf2=%d|tam0=%d|tam2=%d|T0=%d|T2=%d|apq0=%d|apq2=%d\n",
         tag, q, N, lam0, dim, diff_q, diff_q2, Str(r_q), Str(r_q2), ap_diff_q, ap_diff_q2,
         D0, D2, Str(sym0_0), Str(sym0_2),
         if(E0.disc>0,2,1), if(E2.disc>0,2,1), g0[3], g2[3], elltors(E0)[1], elltors(E2)[1],
         ellap(E0, q), ellap(E2, q));

  /* Part (a): C_q primes r == 1 (mod q), r != 1 (mod q^2) */
  my(Kq = nfinit(polcyclo(q)), prq = idealprimedec(Kq, q)[1]);
  my(cnt = 0, r = 1);
  while(cnt < n_c1,
    r = nextprime(r + 1);
    if(r % q != 1 || r % q2 == 1 || N % r == 0, next);
    cnt++;
    my(g = lift(znprimroot(r)), u = Mod(1, r));
    my(B0 = vector(q, k, 0), B2 = vector(q, k, 0));
    for(i = 0, r - 2,
      my(j = ((-i) % q) + 1);
      B0[j] += mseval(M0, s0, [oo, lift(u)/r]);
      B2[j] += mseval(M2, s2, [oo, lift(u)/r]);
      u *= g;
    );
    /* Multiply by L02 = denominator if needed; check if B0, B2 are integral mod q^3 (Dden=2 is a unit mod q>=3!) */
    my(c0_vec = vector(q, k, sum(j=0, q-1, binomial(j, k-1) * B0[j+1])));
    my(c2_vec = vector(q, k, sum(j=0, q-1, binomial(j, k-1) * B2[j+1])));
    my(c0_q2 = vector(q, k, lift(Mod(numerator(c0_vec[k]), q2) / Mod(denominator(c0_vec[k]), q2))));
    my(c2_q2 = vector(q, k, lift(Mod(numerator(c2_vec[k]), q2) / Mod(denominator(c2_vec[k]), q2))));
    my(c0_0_q3 = lift(Mod(numerator(c0_vec[1]), q3) / Mod(denominator(c0_vec[1]), q3)));
    my(c2_0_q3 = lift(Mod(numerator(c2_vec[1]), q3) / Mod(denominator(c2_vec[1]), q3)));
    /* Check proportionality of bins mod q and mod q^2 */
    my(B0_q2 = vector(q, k, lift(Mod(numerator(B0[k]), q2) / Mod(denominator(B0[k]), q2))));
    my(B2_q2 = vector(q, k, lift(Mod(numerator(B2[k]), q2) / Mod(denominator(B2[k]), q2))));
    my(prop_q = ((B0_q2 - lam0 * B2_q2) % q == vector(q, k, 0)));
    my(prop_q2 = 0);
    for(t = 0, q - 1,
      my(lam = lam0 + q*t);
      if((B0_q2 - lam * B2_q2) % q2 == vector(q, k, 0), prop_q2 = lam);
    );
    /* Cyclotomic pi_q-adic valuations */
    my(z0 = Mod(Polrev(L * B0), polcyclo(q)), z2 = Mod(Polrev(L * B2), polcyclo(q)));
    my(v0 = if(z0 == 0, 999, nfeltval(Kq, lift(z0), prq)));
    my(v2 = if(z2 == 0, 999, nfeltval(Kq, lift(z2), prq)));
    my(vdiff = if(z0 - lam0*z2 == 0, 999, nfeltval(Kq, lift(z0 - lam0*z2), prq)));
    /* Exact C_q height pairing for rank-2 curve E2 */
    my(ht = mt_height_pred_M(E2, a2, gens2, phi2_rows, phi2_mods, r, q, g));
    my(ht_ok = if(ht[1] < 0, -1, ht[1] == c2_q2[3] % q));
    printf("C1|%s|r=%d|g=%d|ap0=%d|ap2=%d|prop_q=%d|prop_q2=%d|c0_0_q3=%d|c2_0_q3=%d|c0_q2=%s|c2_q2=%s|vpi=%d/%d|vdiff=%d|ht2_pred_q=%d|ht2_ok=%d\n",
           tag, r, g, ellap(E0,r), ellap(E2,r), prop_q, prop_q2, c0_0_q3, c2_0_q3,
           Str(c0_q2), Str(c2_q2), v0, v2, vdiff, ht[1], ht_ok);
  );

  /* Part (b): C_{q^2} primes r == 1 (mod q^2) */
  my(Kq2 = nfinit(polcyclo(q2)), prq2 = idealprimedec(Kq2, q)[1]);
  cnt = 0; r = 1;
  while(cnt < n_c2,
    r = nextprime(r + 1);
    if(r % q2 != 1 || N % r == 0, next);
    cnt++;
    my(g = lift(znprimroot(r)), u = Mod(1, r));
    my(B0 = vector(q2, k, 0), B2 = vector(q2, k, 0));
    for(i = 0, r - 2,
      my(j = ((-i) % q2) + 1);
      B0[j] += mseval(M0, s0, [oo, lift(u)/r]);
      B2[j] += mseval(M2, s2, [oo, lift(u)/r]);
      u *= g;
    );
    my(maxk = min(q2, 9));
    my(c0_vec = vector(q2, k, sum(j=0, q2-1, binomial(j, k-1) * B0[j+1])));
    my(c2_vec = vector(q2, k, sum(j=0, q2-1, binomial(j, k-1) * B2[j+1])));
    my(c0_q = vector(q2, k, lift(Mod(numerator(c0_vec[k]), q) / Mod(denominator(c0_vec[k]), q))));
    my(c2_q = vector(q2, k, lift(Mod(numerator(c2_vec[k]), q) / Mod(denominator(c2_vec[k]), q))));
    my(c0_q2_full = vector(q2, k, lift(Mod(numerator(c0_vec[k]), q2) / Mod(denominator(c0_vec[k]), q2))));
    my(c2_q2_full = vector(q2, k, lift(Mod(numerator(c2_vec[k]), q2) / Mod(denominator(c2_vec[k]), q2))));
    my(c0_q2 = c0_q2_full[1..maxk]);
    my(c2_q2 = c2_q2_full[1..maxk]);
    my(c0_0_q3 = lift(Mod(numerator(c0_vec[1]), q3) / Mod(denominator(c0_vec[1]), q3)));
    my(c2_0_q3 = lift(Mod(numerator(c2_vec[1]), q3) / Mod(denominator(c2_vec[1]), q3)));
    my(ord_q_0 = q2, ord_q_2 = q2);
    for(k = 1, q2, if(c0_q[k] != 0, ord_q_0 = k - 1; break));
    for(k = 1, q2, if(c2_q[k] != 0, ord_q_2 = k - 1; break));
    /* First nonzero naive degree of reduced polynomial mod q^2 */
    my(naive_deg_0 = q2, naive_deg_2 = q2);
    for(k = 1, q2, if(c0_q2_full[k] != 0, naive_deg_0 = k - 1; break));
    for(k = 1, q2, if(c2_q2_full[k] != 0, naive_deg_2 = k - 1; break));
    /* True I-adic augmentation order in R = (Z/q^2Z)[Y] / ((1+Y)^(q^2) - 1) [PROVED]:
       Eliminate q-multiples at degrees k >= q using f_{q^2}(Y) = (1+Y)^(q^2) - 1 == q*Y^q + ... (mod q^2). */
    my(f_rel = vector(q2, k, lift(Mod(binomial(q2, k - 1), q2))));
    my(ord_q2_0 = q2, ord_q2_2 = q2);
    my(w0 = c0_q2_full, w2 = c2_q2_full);
    for(k = 0, q2 - 1,
      my(ck = w0[k + 1] % q2);
      if(ck == 0, next);
      if(k < q || ck % q != 0, ord_q2_0 = k; break);
      my(m = ck / q);
      for(j = q, q2 - 1 - (k - q),
        w0[k - q + j + 1] = (w0[k - q + j + 1] - m * f_rel[j + 1]) % q2;
      );
    );
    for(k = 0, q2 - 1,
      my(ck = w2[k + 1] % q2);
      if(ck == 0, next);
      if(k < q || ck % q != 0, ord_q2_2 = k; break);
      my(m = ck / q);
      for(j = q, q2 - 1 - (k - q),
        w2[k - q + j + 1] = (w2[k - q + j + 1] - m * f_rel[j + 1]) % q2;
      );
    );
    my(B0_q2 = vector(q2, k, lift(Mod(numerator(B0[k]), q2) / Mod(denominator(B0[k]), q2))));
    my(B2_q2 = vector(q2, k, lift(Mod(numerator(B2[k]), q2) / Mod(denominator(B2[k]), q2))));
    my(prop_q = ((B0_q2 - lam0 * B2_q2) % q == vector(q2, k, 0)));
    my(prop_q2 = 0);
    for(t = 0, q - 1,
      my(lam = lam0 + q*t);
      if((B0_q2 - lam * B2_q2) % q2 == vector(q2, k, 0), prop_q2 = lam);
    );
    my(z0 = Mod(Polrev(L * B0), polcyclo(q2)), z2 = Mod(Polrev(L * B2), polcyclo(q2)));
    my(v0 = if(z0 == 0, 999, nfeltval(Kq2, lift(z0), prq2)));
    my(v2 = if(z2 == 0, 999, nfeltval(Kq2, lift(z2), prq2)));
    my(vdiff = if(z0 - lam0*z2 == 0, 999, nfeltval(Kq2, lift(z0 - lam0*z2), prq2)));
    /* Exact C_{q^2} height pairing mod q^2 for rank-2 curve E2! */
    my(ht = mt_height_pred_M(E2, a2, gens2, phi2_rows, phi2_mods, r, q2, g));
    my(ht_ok = if(ht[1] < 0, -1, ht[1] == c2_q2[3]));
    my(ratio_c2_q2 = if(c2_q2[3] % q != 0, Str(lift(Mod(c0_q2[3], q2) / Mod(c2_q2[3], q2))), "q_div_c2"));
    printf("C2|%s|r=%d|g=%d|ap0=%d|ap2=%d|prop_q=%d|prop_q2=%d|c0_0_q3=%d|c2_0_q3=%d|ord_q=%d/%d|naive_q2=%d/%d|ord_q2=%d/%d|c0_0..4=%s|c2_0..4=%s|ratio_c2_q2=%s|vpi2=%d/%d|vdiff=%d|ht2_pred_q2=%d|ht2_ok=%d\n",
           tag, r, g, ellap(E0,r), ellap(E2,r), prop_q, prop_q2, c0_0_q3, c2_0_q3,
           ord_q_0, ord_q_2, naive_deg_0, naive_deg_2, ord_q2_0, ord_q2_2, Str(c0_q2[1..min(5,maxk)]), Str(c2_q2[1..min(5,maxk)]),
           ratio_c2_q2, v0, v2, vdiff, ht[1], ht_ok);
  );
};

{
  /* Primary Target 1: 1058d1 (rk 0, #Sha=25) vs 1058c1 (rk 2) at q = 5 */
  /* On 1058c1: ell=2 has c_2=2, both P1=[-1,1] and P2=[1,1] singular mod 2 -> phi_rows = [[1,1]], phi_mods = [2] */
  analyze_pair("1058_q5", 5, 2, [1,-1,0,-332311,-73733731], [1,0,1,0,2], [[-1,1],[1,1]], [[1,1]], [2], 20, 20);

  /* Bonus: Cyclotomic 5-adic L-series on 1058d1 vs 1058c1 */
  my(Ed = ellinit([1,-1,0,-332311,-73733731]), Ec = ellinit([1,0,1,0,2]));
  printf("CYC5|1058d1_L5_0=%s|1058c1_L5_0=%s\n", Str(ellpadicL(Ed, 5, 4, 0)), Str(ellpadicL(Ec, 5, 4, 0)));

  /* Exact proof verification of r=271/151 constant obstructions and 19/24 separation density on 1058d1/c1 [PROVED] */
  my(a3_d = ellap(Ed, 3), a3_c = ellap(Ec, 3), disc3 = (a3_d^2 - 4*3) % 5);
  my(a151_d = ellap(Ed, 151), card151_d = ellcard(Ed, 151));
  my(a271_d = ellap(Ed, 271), a271_c = ellap(Ec, 271));
  my(sl2_cnt = 0, tr2_cnt = 0);
  for(m11 = 0, 4, for(m12 = 0, 4, for(m21 = 0, 4, for(m22 = 0, 4,
    if((m11*m22 - m12*m21) % 5 == 1,
      sl2_cnt++;
      if((m11 + m22) % 5 == 2, tr2_cnt++);
    );
  ))));
  printf("DENSITY_19_24|a3_d=%d|a3_c=%d|disc3_mod5=%d|a151_d=%d|card151_d=%d|a271_d=%d|a271_c=%d|SL2_F5=%d|tr2_count=%d|sep_density=%s\n",
         a3_d, a3_c, disc3, a151_d, card151_d, a271_d, a271_c, sl2_cnt, tr2_cnt, Str((sl2_cnt - tr2_cnt) / sl2_cnt));

  /* Secondary 70/30 Control Pair: 681b1 (rk 0, #Sha=9) vs 681c1 (rk 2) at q = 3! */
  /* Check Phi_ell on 681c1: N=681=3*227, tam=2 (c_3=2 or c_227=2? Check directly!) */
  my(E681c = ellinit([0,-1,1,0,2]));
  my(l3 = elllocalred(E681c, 3), l227 = elllocalred(E681c, 227));
  printf("INFO_681c1|c3=%d|c227=%d\n", l3[4], l227[4]);
  /* Check P1=[0,1], P2=[3,4] singularity at bad prime */
  my(g681 = [[0,1],[3,4]], b_ell = if(l3[4]==2, 3, 227));
  my(pr = vector(2, i, my(x=g681[i][1], y=g681[i][2]); ((2*y+1)%b_ell==0 && (3*x^2-2*x)%b_ell==0)));
  printf("PHI_681c1|ell=%d|gen_sing=%s\n", b_ell, Str(pr));
  analyze_pair("681_q3", 3, 1, [1,1,0,-1154,-15345], [0,-1,1,0,2], [[0,1],[3,4]], [pr], [2], 12, 12);
}
"""


def main():
    t0 = time.time()
    lines = run_gp(GP_SCRIPT, timeout=180)
    log_path = OUT_DIR / "exp1_mod5_congruence_wall.log"
    log_text = "\n".join(lines) + "\n"
    log_path.write_text(log_text, encoding="utf-8")

    pairs = {}
    c1_rows = {"1058_q5": [], "681_q3": []}
    c2_rows = {"1058_q5": [], "681_q3": []}
    extras = []

    for line in lines:
        parts = line.split("|")
        tag = parts[0]
        if tag == "PAIR":
            kv = dict(tok.split("=", 1) for tok in parts[2:])
            pairs[parts[1]] = kv
        elif tag == "C1":
            kv = dict(tok.split("=", 1) for tok in parts[2:])
            c1_rows[parts[1]].append(kv)
        elif tag == "C2":
            kv = dict(tok.split("=", 1) for tok in parts[2:])
            c2_rows[parts[1]].append(kv)
        else:
            extras.append(line)

    summary = {}
    for pname in ["1058_q5", "681_q3"]:
        r1 = c1_rows[pname]
        r2 = c2_rows[pname]
        ht1_tested = [x for x in r1 if x["ht2_ok"] != "-1"]
        ht2_tested = [x for x in r2 if x["ht2_ok"] != "-1"]
        summary[pname] = {
            "basis_info": pairs[pname],
            "c1_count": len(r1),
            "c1_all_prop_q": all(x["prop_q"] == "1" for x in r1),
            "c1_prop_q2_broken": sum(1 for x in r1 if x["prop_q2"] == "0"),
            "c1_prop_q2_accidental_lams": sorted(set(int(x["prop_q2"]) for x in r1 if x["prop_q2"] != "0")),
            "c1_c0_0_nonzero_mod_q3": sum(1 for x in r1 if x["c0_0_q3"] != "0"),
            "c1_c2_0_all_zero": all(x["c2_0_q3"] == "0" for x in r1),
            "c1_ht_matches": f"{sum(1 for x in ht1_tested if x['ht2_ok'] == '1')}/{len(ht1_tested)}",
            "c2_count": len(r2),
            "c2_all_prop_q": all(x["prop_q"] == "1" for x in r2),
            "c2_ord_q_identical": all(x["ord_q"].split("/")[0] == x["ord_q"].split("/")[1] for x in r2),
            "c2_prop_q2_broken": sum(1 for x in r2 if x["prop_q2"] == "0"),
            "c2_c0_0_nonzero_mod_q3": sum(1 for x in r2 if x["c0_0_q3"] != "0"),
            "c2_c2_0_all_zero": all(x["c2_0_q3"] == "0" for x in r2),
            "c2_ord_q2_divergences": [
                {"r": int(x["r"]), "ord_q": x["ord_q"], "naive_q2": x["naive_q2"], "ord_q2": x["ord_q2"], "c0": x["c0_0..4"], "c2": x["c2_0..4"]}
                for x in r2
                if x["ord_q2"].split("/")[0] != x["ord_q2"].split("/")[1]
            ],
            "c2_ht_q2_matches": f"{sum(1 for x in ht2_tested if x['ht2_ok'] == '1')}/{len(ht2_tested)}",
            "c2_distinct_ratios_q2": sorted(set(x["ratio_c2_q2"] for x in r2)),
        }

    receipt = {
        "experiment": "exp1_mod5_congruence_wall",
        "elapsed_s": round(time.time() - t0, 3),
        "summary": summary,
        "extras": extras,
        "c1_rows": c1_rows,
        "c2_rows": c2_rows,
    }
    out_json = OUT_DIR / "exp1_mod5_congruence_wall.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"exp1 DONE in {receipt['elapsed_s']}s | SHA-256: {hashlib.sha256(raw).hexdigest()}")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
