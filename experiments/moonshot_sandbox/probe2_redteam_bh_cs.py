"""
Moonshot Probe 2: Literature Red-Team Audit of Bullach-Honnor (arXiv:2511.07203v1)
& Castella-Sano (arXiv:2601.14504v1) at q = 5 across adversarial edge cases:
  1. 794a1  (rank 2, locally-split anomalous E(Q_5)[5] != 0, tam=2, sha_an=1)
  2. 1141a1 (rank 2, Tamagawa-divisible tam=5, sha_an=1) -- depth-1 mod 5 AND depth-2 mod 25!
  3. 446d1  (rank 2, anomalous pure regulator zero v_K=1, tam=2, sha_an=1)
  4. 563a1  (rank 2, anomalous pure regulator zero v_K=1, tam=1, sha_an=1)
  5. 1088j1 (rank 2, anomalous pure regulator zero v_K=2, tors=2, tam=4, sha_an=1)
  6. 1058d1 (rank 0, #Sha_an=25, dim Sel_5 = 2, irreducible rho_{E,5}!)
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
test_curve_q(lbl, ainvs, q, nr, check_depth2) = {
  my(E = ellinit(ainvs), g = ellglobalred(E), N = g[1], tam = g[3], tor = elltors(E)[1]);
  my(iso = ellisomat(E), apq = ellap(E, q), L1 = lfun(E, 1), om = E.omega[1]);
  my(cinf = if(E.disc > 0, 2, 1));
  my(Lrat = if(abs(L1) < 1e-8, 0, round(L1 / (cinf * om))));
  /* Check mod-q image: for singleton non-CM class, check if v_p(Delta) % q != 0 at multiplicative bad prime */
  my(fN = factor(N), has_transv = 0);
  for(i = 1, matsize(fN)[1],
    my(ell = fN[i,1]);
    if(fN[i,2] == 1 && ell != q && valuation(E.disc, ell) % q != 0, has_transv = 1);
  );
  printf("INFO|%s|N=%d|tam=%d|tor=%d|cinf=%d|ap=%d|iso=%d|transv=%d|Lrat=%d\n",
         lbl, N, tam, tor, cinf, apq, #iso[1], has_transv, Lrat);

  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(invD = lift(Mod(Dden, q)^(-1)));
  my(cnt = 0, r = 2, nz_c2 = 0, nz_c0 = 0, nz_c1 = 0, qr0_nz = 0, qr0_tot = 0, qr1_nz = 0, qr1_tot = 0, qr2_nz = 0, qr2_tot = 0);
  while(cnt < nr,
    r = nextprime(r + 1);
    if(N % r == 0 || r == q || (r - 1) % q != 0, next);
    my(Er = ellinit(ainvs, r), grp = ellgroup(Er));
    my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
    my(groot = lift(znprimroot(r)), u = Mod(1, r), V = vector(q));
    for(i = 0, r - 2,
      V[1 + ((-i) % q)] += Dden * mseval(M, s, [oo, lift(u)/r]);
      u *= groot;
    );
    my(c0 = (sum(j = 1, q, V[j]) * invD) % q);
    my(c1 = (sum(j = 1, q, (j - 1) * V[j]) * invD) % q);
    my(c2 = (sum(j = 1, q, binomial(j - 1, 2) * V[j]) * invD) % q);
    my(c3 = (sum(j = 1, q, binomial(j - 1, 3) * V[j]) * invD) % q);
    my(c4 = (sum(j = 1, q, binomial(j - 1, 4) * V[j]) * invD) % q);
    cnt++;
    if(c0 != 0, nz_c0++);
    if(c1 != 0, nz_c1++);
    if(c2 != 0, nz_c2++);
    if(qrank == 0, qr0_tot++; if(c2 != 0, qr0_nz++));
    if(qrank == 1, qr1_tot++; if(c2 != 0, qr1_nz++));
    if(qrank == 2, qr2_tot++; if(c2 != 0, qr2_nz++));
    printf("ROW|%s|%d|%d|%d|%d|%d|%d|%d|%d|%d\n", lbl, q, r, valuation(r-1,q), qrank, c0, c1, c2, c3, c4);
  );
  printf("SUMMARY|%s|q=%d|tot=%d|nz_c0=%d|nz_c1=%d|nz_c2=%d|qr0=%d/%d|qr1=%d/%d|qr2=%d/%d\n",
         lbl, q, cnt, nz_c0, nz_c1, nz_c2, qr0_nz, qr0_tot, qr1_nz, qr1_tot, qr2_nz, qr2_tot);

  if(check_depth2,
    my(q2 = q^2, invD2 = lift(Mod(Dden, q2)^(-1)), cnt2 = 0, r2 = 2);
    while(cnt2 < 6,
      r2 = nextprime(r2 + 1);
      if(N % r2 == 0 || r2 == q || (r2 - 1) % q2 != 0, next);
      my(Er = ellinit(ainvs, r2), grp = ellgroup(Er));
      my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
      my(groot = lift(znprimroot(r2)), u = Mod(1, r2), V2 = vector(q2));
      for(i = 0, r2 - 2,
        V2[1 + ((-i) % q2)] += Dden * mseval(M, s, [oo, lift(u)/r2]);
        u *= groot;
      );
      /* Compute moments mod q^2 in Z/q^2Z[G_2] where G_2 = Z/q^2Z (Y = sigma^-1 - 1) */
      my(m0 = (sum(j = 1, q2, V2[j]) * invD2) % q2);
      my(m1 = (sum(j = 1, q2, (j - 1) * V2[j]) * invD2) % q2);
      my(m2 = (sum(j = 1, q2, binomial(j - 1, 2) * V2[j]) * invD2) % q2);
      cnt2++;
      printf("D2ROW|%s|%d|%d|%d|%d|%d|%d\n", lbl, q, r2, qrank, m0, m1, m2);
    );
  );
};

test_curve_q("794a1",  [1,0,1,-3,2], 5, 12, 0);
test_curve_q("1141a1", [1,0,0,-27,94], 5, 20, 1);
test_curve_q("446d1",  [1,-1,0,-4,4], 5, 10, 0);
test_curve_q("563a1",  [1,1,1,-15,16], 5, 10, 0);
test_curve_q("1088j1", [0,1,0,-25,39], 5, 10, 0);
test_curve_q("1058d1", [1,-1,0,-332311,-73733731], 5, 15, 1);
"""
    lines = run_gp(gp_code)
    results = {"info": [], "rows": [], "summaries": [], "depth2_rows": []}
    for line in lines:
        print(line)
        parts = line.split("|")
        if parts[0] == "INFO":
            results["info"].append(line)
        elif parts[0] == "ROW":
            results["rows"].append(
                dict(
                    zip(
                        ["curve", "q", "r", "vq", "qrank", "c0", "c1", "c2", "c3", "c4"],
                        [parts[1]] + list(map(int, parts[2:])),
                    )
                )
            )
        elif parts[0] == "SUMMARY":
            results["summaries"].append(line)
        elif parts[0] == "D2ROW":
            results["depth2_rows"].append(
                dict(
                    zip(
                        ["curve", "q", "r", "qrank", "m0_mod_q2", "m1_mod_q2", "m2_mod_q2"],
                        [parts[1]] + list(map(int, parts[2:])),
                    )
                )
            )

    print(f"Elapsed: {time.time() - t0:.2f}s")
    (OUT_DIR / "probe2_redteam_results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
