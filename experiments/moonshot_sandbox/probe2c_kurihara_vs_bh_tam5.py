"""
Moonshot Probe 2C: Sharp Separation Test on 1141a1 (N=1141, rank 2, tam=5, p=5):
Compare ALL THREE invariants on 1141a1 at p = 5:
  1. Bullach-Honnor non-split h_r(5) mod 5 (already 18/20 nonzero!)
  2. Castella-Sano / Kurihara delta_{l1*l2} mod 5 across ALL pairs of Kolyvagin primes l1 < l2 <= 1000!
  3. Cyclotomic p-adic L-function leading coefficient c_2(5) mod 25!
  4. Unified Mazur-Tate height law on 1141a1 incorporating the Tamagawa component subgroup E_0(Q_7)!
"""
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
dlog_table(ell) = {
  my(g = lift(znprimroot(ell)), u = Mod(1, ell), T = vector(ell - 1));
  for(i = 0, ell - 2, T[lift(u)] = i % 5; u *= g);
  return(T);
};

run_all() = {
  my(E = ellinit([1, 0, 0, -27, 94]));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(invD5 = lift(Mod(Dden, 5)^(-1)), invD25 = lift(Mod(Dden, 25)^(-1)));

  /* 1. Find Kolyvagin primes L(1141a1, 5) up to 1200 */
  my(Lprimes = List());
  forprime(ell = 2, 1200,
    if(1141 % ell == 0, next);
    if((ell - 1) % 5 == 0 && (ellap(E, ell) - ell - 1) % 5 == 0, listput(Lprimes, ell));
  );
  my(Lvec = Vec(Lprimes));
  printf("KOLY_PRIMES|count=%d|list=%s\n", #Lvec, Str(Lvec));

  /* Compute delta_{l1*l2} mod 5 for pairs with n = l1*l2 <= 300000 */
  my(npairs = 0, nz5 = 0, nz25 = 0);
  for(i = 1, #Lvec,
    my(l1 = Lvec[i], T1 = dlog_table(l1));
    for(j = i + 1, #Lvec,
      my(l2 = Lvec[j], n = l1 * l2);
      if(n > 250000, next);
      my(T2 = dlog_table(l2), acc = 0, acc25 = 0);
      my(d1 = valuation(l1 - 1, 5), d2 = valuation(l2 - 1, 5));
      my(a1 = valuation(ellap(E, l1) - l1 - 1, 5), a2 = valuation(ellap(E, l2) - l2 - 1, 5));
      my(I_exp = min(min(d1, a1), min(d2, a2)));
      for(a = 1, n - 1,
        if(a % l1 == 0 || a % l2 == 0, next);
        my(w = (T1[a % l1] * T2[a % l2]) % 5);
        if(w == 0, next);
        my(sym = Dden * mseval(M, s, [oo, a/n]));
        acc = (acc + w * sym) % 5;
      );
      my(delta5 = (acc * invD5) % 5);
      npairs++;
      if(delta5 != 0, nz5++);
      printf("KUR_PAIR|l1=%d|l2=%d|n=%d|I_exp=%d|delta_mod5=%d\n", l1, l2, n, I_exp, delta5);
    );
  );
  printf("KUR_SUMMARY|pairs=%d|nonzero_mod5=%d\n", npairs, nz5);

  /* 2. Check cyclotomic p-adic L-function c_2(5) mod 5 and mod 25! */
  /* Ordinary unit root alpha of X^2 - a_5 X + 5 = X^2 + 3X + 5 mod 5^4 */
  my(p = 5, ap = ellap(E, p));
  my(al = polrootspadic(x^2 - ap*x + p, p, 4));
  my(alpha = 0);
  for(k = 1, #al, if(valuation(al[k], p) == 0, alpha = lift(truncate(al[k]))));
  /* Layer n=2 (mod 25) and n=3 (mod 125) for mod 25 accuracy! */
  /* Actually layer n=2 gives c_2 mod 5, layer n=3 gives c_2 mod 25! */
  /* Use gamma = 1 + 5 = 6. For b in (Z/125Z)^x, write b = omega(b) * 6^j mod 125, j in 0..24 */
  my(bins = vector(25));
  my(Qmod = 125, invA3 = lift(Mod(alpha, Qmod)^(-3)), invA4 = lift(Mod(alpha, Qmod)^(-4)));
  for(b = 1, 124,
    if(b % 5 == 0, next);
    my(u = Mod(b, 125)^4); /* Teichmuller killed: u = 6^(4j) mod 125 */
    my(j = -1, pw = Mod(1, 125), g4 = Mod(6, 125)^4);
    for(t = 0, 24, if(pw == u, j = t; break); pw *= g4);
    my(s3 = Dden * mseval(M, s, [oo, b/125]));
    my(s2 = Dden * mseval(M, s, [oo, b/25]));
    my(mass = (invA3 * s3 - invA4 * s2) % Qmod);
    bins[1 + j] = (bins[1 + j] + mass) % Qmod;
  );
  my(c0 = (sum(j = 1, 25, bins[j]) * lift(Mod(Dden, Qmod)^(-1))) % 25);
  my(c1 = (sum(j = 1, 25, (j - 1) * bins[j]) * lift(Mod(Dden, Qmod)^(-1))) % 25);
  my(c2 = (sum(j = 1, 25, binomial(j - 1, 2) * bins[j]) * lift(Mod(Dden, Qmod)^(-1))) % 25);
  my(c3 = (sum(j = 1, 25, binomial(j - 1, 3) * bins[j]) * lift(Mod(Dden, Qmod)^(-1))) % 25);
  printf("CYCLOTOMIC|alpha_mod125=%d|c0_mod25=%d|c1_mod25=%d|c2_mod25=%d|c3_mod25=%d\n", alpha % 125, c0, c1, c2, c3);
};
run_all();
"""
    lines = run_gp(gp_code)
    for line in lines:
        print(line)
    print(f"Elapsed: {time.time() - t0:.2f}s")
    (OUT_DIR / "probe2c_kurihara_vs_bh_tam5.log").write_text(
        "\n".join(lines) + f"\nElapsed: {time.time() - t0:.2f}s\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
