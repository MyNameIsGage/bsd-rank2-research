"""
Moonshot Probe 1: Non-Split Depth-One Tame Witnesses & Multi-Prime Smooth-Conductor Witnesses.

Falsifiable mathematical questions:
Q1a. For E = 389a1 (rank 2, Tam=1, tors=1, c_inf=2) and prime q > 3, when r != q, 389 is a
     prime with q | r - 1 that is NOT completely split on E[q] (either rank_q(E(F_r)) = 0,
     i.e., q nmid #E(F_r), or rank_q(E(F_r)) = 1, cyclic E(F_r)[q] ~ Z/qZ), can the depth-one
     quadratic Mazur-Tate moment h_r(q) mod q be NONZERO?
Q1b. If nonzero at non-split primes (rank_q = 0), does h_r(q) satisfy the exact Mazur-Tate
     tame height formula h_r(q) == -c_inf * (#E(F_r))^? * det(MT_height_r(P, Q)) mod q?
Q1c. Can a SINGLE smooth prime r (e.g., r-1 divisible by 5, 7, 11, 13, 17, 19...) simultaneously
     produce nonzero Bullach-Honnor witnesses h_r(q_i) != 0 (mod q_i) across multiple primes q_i,
     and can we test q = 16231 directly at the smallest prime r == 1 (mod 16231)?
"""
import json
import os
import subprocess
from math import comb
from pathlib import Path

GP = os.getenv(
    "BSD_GP",
    str(Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"),
)
OUT_DIR = Path(__file__).resolve().parent


def run_gp(code: str, timeout: int = 80) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "256M"],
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
    # Part 1: Scan the first 15 primes r == 1 (mod q) for q = 5, 7, 11 on 389a1,
    # classifying each by q-rank of E(F_r)[q] in {0, 1, 2}, and compute (c0, c1, c2 = h_r) mod q.
    gp_code = r"""
{
E = ellinit([0,1,1,-2,0]);
[M, s] = msfromell(E, 1);
D = denominator(s);
qs = [5, 7, 11];
for(iq = 1, #qs,
  q = qs[iq];
  cnt = 0; r = 2;
  while(cnt < 15,
    r = nextprime(r + 1);
    if(r == 389 || r == q || (r - 1) % q != 0, next);
    cnt++;
    Er = ellinit([0,1,1,-2,0], r);
    grp = ellgroup(Er);
    qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0));
    ordEr = r + 1 - ellap(E, r);
    g = lift(znprimroot(r));
    u = Mod(1, r);
    V = vector(q);
    for(i = 0, r - 2,
      V[1 + ((-i) % q)] += D * mseval(M, s, [oo, lift(u)/r]);
      u *= g
    );
    c0 = sum(j = 1, q, V[j]) % q;
    c1 = sum(j = 1, q, (j - 1) * V[j]) % q;
    c2 = sum(j = 1, q, binomial(j - 1, 2) * V[j]) % q;
    printf("SCAN|%d|%d|%d|%d|%d|%d|%d|%d|%s\n", q, r, valuation(r-1, q), qrank, ordEr % q, c0, c1, c2, Str(grp));
  );
);
}
"""
    lines = run_gp(gp_code)
    rows = []
    by_qrank = {0: [0, 0], 1: [0, 0], 2: [0, 0]}  # [nonzero_c2, total]
    for line in lines:
        if not line.startswith("SCAN|"):
            continue
        _, q, r, vq, qrank, ordmod, c0, c1, c2, grp = line.split("|")
        q, r, vq, qrank, ordmod, c0, c1, c2 = map(int, (q, r, vq, qrank, ordmod, c0, c1, c2))
        by_qrank[qrank][1] += 1
        if c2 != 0:
            by_qrank[qrank][0] += 1
        rows.append(
            {
                "q": q,
                "r": r,
                "vq": vq,
                "qrank": qrank,
                "ordEr_mod_q": ordmod,
                "c0": c0,
                "c1": c1,
                "c2": c2,
                "grp": grp,
            }
        )
        print(
            f"q={q:2d} r={r:4d} v_q={vq} qrank={qrank} #E(F_r)modq={ordmod:2d} "
            f"(c0,c1,c2)=({c0},{c1},{c2:2d}) grp={grp}"
        )

    print("\nSummary nonzero h_r by q-rank of E(F_r)[q]:")
    for rk in (0, 1, 2):
        nz, tot = by_qrank[rk]
        print(f"  qrank={rk}: {nz}/{tot} nonzero c2")

    (OUT_DIR / "probe1_nonsplit_scan.json").write_text(
        json.dumps({"by_qrank": by_qrank, "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
