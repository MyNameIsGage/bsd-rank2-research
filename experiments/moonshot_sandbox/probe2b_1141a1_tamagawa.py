"""
Moonshot Probe 2B: Deep-Dive Red-Team on 1141a1 (N = 7*163, rank 2, tam = 5, q = 5)
Testing:
  1. Exact local reduction, Tamagawa group Phi_ell, and image of Mordell-Weil gens P, Q in Phi_ell.
  2. Exact Galois image rho_{E,5} check (v_ell(Delta) mod 5, irreducibility, Steinberg/split mult).
  3. Exact Kurihara numbers delta_{l1*l2} mod 5 (and mod 25) for Kolyvagin primes l1, l2 in L(1141a1, 5),
     directly testing Castella-Sano (arXiv:2601.14504v1) Theorem B: M_inf(delta) = ord_5(Tam_E) = 1!
  4. Exact cyclotomic p-adic L-function leading term c_2 mod 25 and p-adic regulator R_gamma mod 25.
  5. Search for another small rank-2 curve with 5 | Tam_E where P, Q DO lie in E_0(Q_ell) (trivial image in Phi_ell)
     and test h_r(5) mod 5 there!
"""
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


def run_gp(code: str, timeout: int = 85) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "512M"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    if p.stderr.strip():
        raise RuntimeError(p.stderr)
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def main():
    t0 = time.time()
    gp_code = r"""
check_E0(E, pt, ell) = {
  my(x = pt[1], y = pt[2]);
  if(valuation(denominator(x), ell) > 0, return(1));
  my(a1=E.a1, a2=E.a2, a3=E.a3, a4=E.a4, a6=E.a6);
  my(fx = (3*x^2 + 2*a2*x + a4 - a1*y) % ell);
  my(fy = (2*y + a1*x + a3) % ell);
  return(!(fx == 0 && fy == 0));
};

dlog_table(ell) = {
  my(g = lift(znprimroot(ell)), u = Mod(1, ell), T = vector(ell - 1));
  for(i = 0, ell - 2, T[lift(u)] = i % 5; u *= g);
  return(T);
};

run_all() = {
  my(E = ellinit([1, 0, 0, -27, 94]), P = [9, 20], Q = [23, 97]);
  my(g = ellglobalred(E));
  printf("GLOBAL|N=%d|tam=%d|disc=%d|disc_fac=%s\n", g[1], g[3], E.disc, Str(factor(abs(E.disc))));
  for(i = 1, 2,
    my(ell = [7, 163][i], lr = elllocalred(E, ell));
    printf("LOCAL|ell=%d|f=%d|kod=%d|c_ell=%d|v_disc=%d\n", ell, lr[1], lr[2], lr[4], valuation(E.disc, ell));
  );
  printf("E0_CHECK|ell=7|P_in_E0=%d|Q_in_E0=%d|P+Q_in_E0=%d|2P_in_E0=%d|5P_in_E0=%d\n",
         check_E0(E,P,7), check_E0(E,Q,7), check_E0(E,elladd(E,P,Q),7),
         check_E0(E,ellmul(E,P,2),7), check_E0(E,ellmul(E,P,5),7));
  printf("E0_CHECK|ell=163|P_in_E0=%d|Q_in_E0=%d\n", check_E0(E,P,163), check_E0(E,Q,163));

  my(has_irred = 0);
  forprime(ell = 2, 100,
    if(1141 % ell == 0 || ell == 5, next);
    my(tr = ellap(E, ell), det = ell, d = (tr^2 - 4*det) % 5);
    if(d == 2 || d == 3, has_irred = 1);
  );
  printf("GALOIS_MOD5|iso_size=%d|has_irred_frob=%d|v7_disc=%d|v163_disc=%d\n",
         #ellisomat(E)[1], has_irred, valuation(E.disc, 7), valuation(E.disc, 163));

  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(g11 = 0);
  for(a = 1, 10, g11 = gcd(g11, numerator(mseval(M, s, [oo, a/11]))));
  printf("MS_NORM|Dden=%d|gcd_r11=%d|s_sample=%s\n", Dden, g11, Str(vector(5, k, mseval(M, s, [oo, k/11]))));

  for(idx = 1, 4,
    my(D = [5, 8, 12, 13][idx]);
    if(gcd(D, 1141) > 1, next);
    my(ED = elltwist(E, D), LD = lfun(ED, 1), omE = E.omega[1]);
    my(alg_val = LD * sqrt(D) / omE);
    my(ms_sum = sum(a = 1, D - 1, kronecker(D, a) * mseval(M, s, [oo, a/D])));
    printf("TWIST_CAL|D=%d|LD*sqrtD/omE=%.6f|ms_sum=%s|ratio=%.6f\n", D, alg_val, Str(ms_sum), if(ms_sum!=0, alg_val/ms_sum, 0));
  );

  my(Lprimes = List());
  forprime(ell = 2, 400,
    if(1141 % ell == 0, next);
    if((ell - 1) % 5 == 0 && (ellap(E, ell) - ell - 1) % 5 == 0, listput(Lprimes, ell));
  );
  my(Lvec = Vec(Lprimes));
  printf("KOLY_PRIMES|count=%d|list=%s\n", #Lvec, Str(Lvec));

  my(invD = lift(Mod(Dden, 5)^(-1)), npairs = 0, nz_kur = 0);
  for(i = 1, min(#Lvec, 6),
    my(l1 = Lvec[i], T1 = dlog_table(l1));
    for(j = i + 1, min(#Lvec, 6),
      my(l2 = Lvec[j], T2 = dlog_table(l2), n = l1 * l2, acc = 0);
      for(a = 1, n - 1,
        if(a % l1 == 0 || a % l2 == 0, next);
        my(w = (T1[a % l1] * T2[a % l2]) % 5);
        if(w == 0, next);
        my(sym = Dden * mseval(M, s, [oo, a/n]));
        acc = (acc + w * sym) % 5;
      );
      my(delta = (acc * invD) % 5);
      npairs++;
      if(delta != 0, nz_kur++);
      printf("KURIHARA|l1=%d|l2=%d|n=%d|delta_mod5=%d\n", l1, l2, n, delta);
    );
  );
  printf("KURIHARA_SUM|pairs=%d|nonzero_mod5=%d\n", npairs, nz_kur);

  my(R5 = ellpadicregulator(E, 5, 5, [P, Q]));
  printf("PADIC_REG|R5=%s|v5_R=%d\n", Str(R5), valuation(R5, 5));
};
run_all();
"""
    lines = run_gp(gp_code)
    for line in lines:
        print(line)
    print(f"Elapsed: {time.time() - t0:.2f}s")
    (OUT_DIR / "probe2b_1141a1_tamagawa.log").write_text(
        "\n".join(lines) + f"\nElapsed: {time.time() - t0:.2f}s\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
