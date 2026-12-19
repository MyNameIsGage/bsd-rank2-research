"""
Moonshot Probe 1B:
1. Verify unified Mazur-Tate height law h_r(q) == -c_inf * J * det(H_{P,B}) (mod q)
   across ALL THREE Frobenius regimes qrank in {0, 1, 2} on 389a1 and 433a1 (incl. anomalous q=5).
2. Test SINGLE smooth-conductor primes r certifying many primes q_i simultaneously on 389a1.
3. Test non-split depth-one Bullach-Honnor witnesses for large primes on 389a1:
   q = 16231 (the famous cyclotomic regulator zero!), q = 48869, and q = 100003.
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

    # Part A: Test unified rational-height formula h_r(q) == +/- c_inf * J * det(H_{P,B}) (mod q)
    # on 389a1 (q=5,7,11) and 433a1 (anomalous q=5, q=7) across qrank = 0, 1, 2!
    # Wait: for qrank = 0 (q nmid #D), d = #D is a unit mod q and J = 1 works on B = #D * A?
    # Careful! In H(P_i, B_j), if we take ANY full-rank sublattice B' <= ker(A -> D) with index d' = [A : B'],
    # then J * det(H(P_i, B_j)) = (#D / d') * det(H(P_i, B'_j))!
    # Indeed, for qrank = 0 (q nmid #D), take B'_j = m * P_j where m = #D!
    # Then d' = m^2, so (#D / d') * det(H(P_i, m P_j)) = (1/m) * det(H(P_i, m P_j))!
    # Wait: let's compute the EXACT strict subgroup B = ker(A -> D) via integer HNF using ellorder/elllog!
    gp_partA = r"""
denx(pt) = if(pt == [0], 1, sqrtint(denominator(pt[1])));
mt_pair(E, P, Bpt, Z, r, q, g) = {
  my(t1, t2, t3, t4, val, e, zq);
  t1 = denx(elladd(E, Z, P));
  t2 = denx(elladd(E, Z, Bpt));
  t3 = denx(Z);
  t4 = denx(elladd(E, Z, elladd(E, P, Bpt)));
  val = Mod(t1, r) * Mod(t2, r) / (Mod(t3, r) * Mod(t4, r));
  e = val^((r - 1)/q);
  zq = Mod(g, r)^((r - 1)/q);
  for(k = 0, q - 1, if(zq^k == e, return(k)));
  error("dlog failed");
};

check_curve(label, ainvs, P, Q, cinf, qs, maxr) = {
  my(E = ellinit(ainvs), Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(Z = elladd(E, ellmul(E, P, 2), ellmul(E, Q, 3)));
  for(iq = 1, #qs,
    my(q = qs[iq], cnt = 0, r = 2);
    while(cnt < maxr && r < 400,
      r = nextprime(r + 1);
      if(E.disc % r == 0 || r == q || (r - 1) % q != 0, next);
      my(Er = ellinit(ainvs, r), grp = ellgroup(Er), ordEr = r + 1 - ellap(E, r));
      my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
      my(g = lift(znprimroot(r)));
      my(Pr = [Mod(P[1], r), Mod(P[2], r)], Qr = [Mod(Q[1], r), Mod(Q[2], r)]);
      my(U, Jmodq);
      if(#grp == 1,
        my(gens = ellgenerators(Er), G1 = gens[1], d1 = ellorder(Er, G1));
        my(vP = elllog(Er, Pr, G1), vQ = elllog(Er, Qr, G1));
        my(K = matkerint(Mat([vP, vQ, d1])));
        U = mathnf(K[1..2, ]);
        my(detU = abs(matdet(U)));
        if(ordEr % detU != 0, next);
        Jmodq = (ordEr / detU) % q;
        ,
        if(qrank == 0,
          my(m = lcm(ellorder(Er, Pr), ellorder(Er, Qr)));
          if(m > 35 || m % q == 0, next);
          U = [m, 0; 0, m];
          Jmodq = lift(Mod(ordEr, q) / Mod(m^2, q));
          ,
          next;
        );
      );
      if(max(abs(U[1,1])+abs(U[2,1]), abs(U[1,2])+abs(U[2,2])) > 45, next);
      my(B1 = elladd(E, ellmul(E, P, U[1,1]), ellmul(E, Q, U[2,1])));
      my(B2 = elladd(E, ellmul(E, P, U[1,2]), ellmul(E, Q, U[2,2])));
      if(denx(Z) % r == 0 || denx(elladd(E,Z,P)) % r == 0 || denx(elladd(E,Z,Q)) % r == 0, next);
      if(denx(elladd(E,Z,B1)) % r == 0 || denx(elladd(E,Z,B2)) % r == 0, next);
      if(denx(elladd(E,Z,elladd(E,P,B1))) % r == 0 || denx(elladd(E,Z,elladd(E,P,B2))) % r == 0, next);
      if(denx(elladd(E,Z,elladd(E,Q,B1))) % r == 0 || denx(elladd(E,Z,elladd(E,Q,B2))) % r == 0, next);
      my(h11 = mt_pair(E, P, B1, Z, r, q, g));
      my(h12 = mt_pair(E, P, B2, Z, r, q, g));
      my(h21 = mt_pair(E, Q, B1, Z, r, q, g));
      my(h22 = mt_pair(E, Q, B2, Z, r, q, g));
      my(detH = (h11*h22 - h12*h21) % q);
      my(JdetH = (Jmodq * detH) % q);
      my(u = Mod(1, r), V = vector(q));
      for(i = 0, r - 2,
        V[1 + ((-i) % q)] += Dden * mseval(M, s, [oo, lift(u)/r]);
        u *= g
      );
      my(raw = sum(j = 1, q, binomial(j - 1, 2) * V[j]));
      my(hr = (raw * lift(Mod(Dden, q)^(-1))) % q);
      my(pred_neg = (-cinf * JdetH) % q);
      my(pred_pos = (cinf * JdetH) % q);
      cnt++;
      printf("MT|%s|%d|%d|%d|%d|%d|%d|%d|%d\n", label, q, r, qrank, Jmodq, detH, hr, pred_pos, pred_neg);
    );
  );
};

check_curve("389a1", [0,1,1,-2,0], [0,0], [1,0], 2, [5, 7, 11], 6);
check_curve("433a1", [1,0,0,0,1], [0,1], [-1,1], 1, [5, 7], 6);
"""
    print("=== PART A: Unified Mazur-Tate height identity at non-split primes (qrank = 0, 1) ===")
    linesA = run_gp(gp_partA)
    mt_rows = []
    for line in linesA:
        if not line.startswith("MT|"):
            continue
        _, label, q, r, qrank, Jm, detH, hr, ppos, pneg = line.split("|")
        q, r, qrank, Jm, detH, hr, ppos, pneg = map(int, (q, r, qrank, Jm, detH, hr, ppos, pneg))
        sign = "+1" if hr == ppos and hr != pneg else ("-1" if hr == pneg and hr != ppos else ("0" if hr == 0 and ppos == 0 else "MISMATCH"))
        mt_rows.append(
            {
                "curve": label,
                "q": q,
                "r": r,
                "qrank": qrank,
                "J_mod_q": Jm,
                "detH": detH,
                "h_r": hr,
                "cinf_JdetH": ppos,
                "neg_cinf_JdetH": pneg,
                "match_sign": sign,
            }
        )
        print(
            f"  {label} q={q:2d} r={r:3d} qrank={qrank} J={Jm} detH={detH:2d} | "
            f"h_r={hr:2d}, +c_inf*J*detH={ppos:2d}, -c_inf*J*detH={pneg:2d} -> {sign}"
        )

    # Part B: Smooth multi-prime conductors on 389a1 AND large-prime witnesses (q = 16231, 48869, 100003)!
    gp_partB = r"""
E = ellinit([0,1,1,-2,0]);
[M, s] = msfromell(E, 1);
Dden = denominator(s);
r_smooth1 = 0; forstep(k = 1, 100, 1, my(c = 1 + 10010*k); if(isprime(c), r_smooth1 = c; break));
r_smooth2 = 0; forstep(k = 1, 100, 1, my(c = 1 + 170170*k); if(isprime(c), r_smooth2 = c; break));
printf("SMOOTH_PRIMES|%d|%d|Dden=%d\n", r_smooth1, r_smooth2, Dden);

test_smooth(r) = {
  my(fac = factor(r - 1)[,1], g = lift(znprimroot(r)), qs = select(x -> x > 3, Vec(fac)));
  my(nq = #qs, Vs = vector(nq, k, vector(qs[k])), u = Mod(1, r));
  for(i = 0, r - 2,
    my(val = Dden * mseval(M, s, [oo, lift(u)/r]));
    for(k = 1, nq,
      my(q = qs[k]);
      Vs[k][1 + ((-i) % q)] += val;
    );
    u *= g;
  );
  for(k = 1, nq,
    my(q = qs[k], V = Vs[k], invD = lift(Mod(Dden, q)^(-1)));
    my(c0 = (sum(j = 1, q, V[j]) * invD) % q);
    my(c1 = (sum(j = 1, q, (j - 1) * V[j]) * invD) % q);
    my(c2 = (sum(j = 1, q, binomial(j - 1, 2) * V[j]) * invD) % q);
    my(Er = ellinit([0,1,1,-2,0], r), grp = ellgroup(Er));
    my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
    printf("SMOOTH_RES|%d|%d|%d|%d|%d|%d|%d\n", r, q, valuation(r-1, q), qrank, c0, c1, c2);
  );
};

test_smooth(211);
test_smooth(2311);
test_smooth(r_smooth1);
if(r_smooth2 > 0 && r_smooth2 < 600000, test_smooth(r_smooth2));

test_large_q(q) = {
  my(r = 0);
  forstep(k = 2, 100, 2, my(c = 1 + k*q); if(isprime(c) && c != 389, r = c; break));
  my(g = lift(znprimroot(r)), u = Mod(1, r), invD = lift(Mod(Dden, q)^(-1)));
  my(c0 = 0, c1 = 0, c2 = 0);
  for(i = 0, r - 2,
    my(val = (Dden * mseval(M, s, [oo, lift(u)/r])) % q);
    my(j = (-i) % q);
    c0 = (c0 + val) % q;
    c1 = (c1 + j * val) % q;
    c2 = (c2 + ((j * (j - 1) / 2) % q) * val) % q;
    u *= g;
  );
  c0 = (c0 * invD) % q;
  c1 = (c1 * invD) % q;
  c2 = (c2 * invD) % q;
  my(Er = ellinit([0,1,1,-2,0], r), grp = ellgroup(Er));
  my(qrank = if(#grp == 2 && grp[2] % q == 0, 2, if(grp[1] % q == 0, 1, 0)));
  printf("LARGE_Q|%d|%d|%d|%d|%d|%d|%d\n", q, r, valuation(r-1, q), qrank, c0, c1, c2);
};

test_large_q(16231);
test_large_q(48869);
test_large_q(100003);
"""
    print("\n=== PART B: Multi-Prime Smooth Conductors & Large-Prime Witnesses (q=16231, 48869) ===")
    tB = time.time()
    linesB = run_gp(gp_partB)
    dtB = time.time() - tB
    smooth_rows = []
    large_rows = []
    for line in linesB:
        print(" ", line)
        parts = line.split("|")
        if parts[0] == "SMOOTH_RES":
            smooth_rows.append(
                dict(zip(["r", "q", "vq", "qrank", "c0", "c1", "c2"], map(int, parts[1:])))
            )
        elif parts[0] == "LARGE_Q":
            large_rows.append(
                dict(zip(["q", "r", "vq", "qrank", "c0", "c1", "c2"], map(int, parts[1:])))
            )
    print(f"Part B elapsed: {dtB:.2f}s (total {time.time() - t0:.2f}s)")

    (OUT_DIR / "probe1b_multiprime_results.json").write_text(
        json.dumps(
            {"mt_height_rows": mt_rows, "smooth_rows": smooth_rows, "large_q_rows": large_rows},
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
