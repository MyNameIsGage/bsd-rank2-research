#!/usr/bin/env python3
"""
Step 3c: Test the Global-Local Descent & Class-Group Theorem:
  1. Check EVERY edge across analyze_11_classes.log, hunt_eval.log, and probe_edge.log
     for: (p \nmid Tam(E') and p \nmid #E'(Q)_tors) => 0 <= a - iota_full(E') <= dim Cl(L)[p]^psi,
     and when ker(phi) <= E(Q)[p] (L = Q): a == iota_full(E') ALWAYS!
  2. Hunt for an explicit CLASS-GROUP WITNESS where p \nmid Tam(E'), p \nmid #E'(Q)_tors,
     AND a > iota_full(E') (either a = 1, iota_full = 0, OR a = 2, iota_full = 1!),
     confirming that p | h(L) is genuinely attained and sharp!
     We test quadratic twists by D in {-23, -31?, -59, -83, -107, -131, -139, -179, -199, -211, -227, 229, 257, 316, ...}
     (requiring D == 1 mod 3 so the twisted 3-isogeny stays étale at anomalous p = 3!).
  3. Verify the two-step étale p^2-isogeny algebraic mod-p^2 formula for s_2(E_2)
     across all 2-step étale chains found so far.
"""
from __future__ import annotations

import subprocess
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)


def audit_existing_logs() -> None:
    print("=== PART 1: Auditing all existing anomalous étale edges against a == iota_full(E') ===")
    all_edges = {}

    # 1. probe_edge.log
    lines = (HERE / "probe_edge.log").read_text(encoding="utf-8").splitlines()
    hdr = lines[0].split(",")[1:]
    for l in lines[1:]:
        if not l.startswith("E,"):
            continue
        r = dict(zip(hdr, l.split(",")[1:]))
        for k in r:
            if k not in ("tag", "cls", "src", "dst", "kind"):
                r[k] = int(r[k])
        if r["anom"] == 1 and r["kind"] == "etale":
            all_edges[(r["src"], r["dst"], r["p"])] = r

    # 2. hunt_eval.log (note missing tam_mask in printf, so zip safely)
    lines2 = (HERE / "hunt_eval.log").read_text(encoding="utf-8").splitlines()
    hdr2 = lines2[0].split(",")[1:]
    for l in lines2[1:]:
        if not l.startswith("E,"):
            continue
        r = dict(zip(hdr2, l.split(",")[1:]))
        for k in r:
            if k not in ("cls", "src", "dst", "kind"):
                r[k] = int(r[k])
        if r["kind"] == "etale":
            all_edges.setdefault((r["src"], r["dst"], r["p"]), r)

    # 3. analyze_11_classes.log
    lines3 = (HERE / "analyze_11_classes.log").read_text(encoding="utf-8").splitlines()
    curves3 = {}
    for l in lines3:
        if l.startswith("CURVE,"):
            p = l.split(",")[1:]
            curves3[p[0]] = {"tors": int(p[4]), "tam": int(p[5])}
        elif l.startswith("EDGE,"):
            p = l.split(",")[1:]
            if p[5] == "etale":
                src, dst, pr = p[1], p[2], int(p[3])
                all_edges.setdefault((src, dst, pr), {
                    "cls": p[0], "src": src, "dst": dst, "p": pr, "r": int(p[4]),
                    "rat_ker": int(p[7]), "a": int(p[8]),
                    "ig_s": int(p[9]), "ig_d": int(p[10]),
                    "if_s": int(p[11]), "if_d": int(p[12]),
                    "lt_s": int(p[13]), "lt_d": int(p[14]),
                    "tors_s": curves3[src]["tors"], "tors_d": curves3[dst]["tors"],
                    "tam_s": curves3[src]["tam"], "tam_d": curves3[dst]["tam"],
                })

    edges = list(all_edges.values())
    print(f"Distinct anomalous étale p-isogeny edges across all sweeps: {len(edges)}")
    good_d = [r for r in edges if r["tam_d"] % r["p"] != 0 and r["tors_d"] % r["p"] != 0]
    bad_d = [r for r in edges if r["tam_d"] % r["p"] == 0]
    tors_d = [r for r in edges if r["tam_d"] % r["p"] != 0 and r["tors_d"] % r["p"] == 0]
    print(f"  p \\nmid Tam(E') & p \\nmid tors(E'): {len(good_d)}")
    print(f"    (a, if_d) distribution: {Counter((r['a'], r['if_d']) for r in good_d)}")
    mismatches = [r for r in good_d if r["a"] != r["if_d"]]
    print(f"    a != if_d count (potential class-group witnesses!): {len(mismatches)}")
    for r in mismatches:
        print(f"      MISMATCH: {r['src']}->{r['dst']} p={r['p']} r={r['r']} rat={r['rat_ker']} a={r['a']} if_d={r['if_d']}")
    print(f"  p \\nmid Tam(E') & p | tors(E'): {len(tors_d)}")
    print(f"  p | Tam(E'): {len(bad_d)}")
    print(f"    (a, if_d) distribution when p | Tam(E'): {Counter((r['a'], r['if_d']) for r in bad_d)}")
    print(f"  Monotonicity if_d <= if_s violations across ALL {len(edges)} edges: {sum(1 for r in edges if r['if_d'] > r['if_s'])}")
    print(f"  Source local_tor == 1 across ALL {len(edges)} edges: {sum(1 for r in edges if r['lt_s'] == 1)}/{len(edges)}")


GP_TWIST_AND_CHAIN = r'''
check(ok, msg) = if(!ok, error(msg));

redpt(C, P, p, h) = if(P == [0] || denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

\\ Part 2: Hunt for a CLASS-GROUP WITNESS (p=3, 3 nmid Tam(E'), 3 nmid tors(E'), a > iota_full(E'))!
\\ Take curves with a rational 3-isogeny (e.g. 14a4/14a1, 19a1/19a3, 26a1/26a2, 35a1/35a2, 37b1/37b2,
\\ or Cremona torsion-3 curves with good ordinary anomalous p=3) and twist by fundamental discriminants D
\\ with D == 1 (mod 3) and 3 | h(Q(sqrt(D)))!
test_class_group_twists() = {
  print("=== PART 2: Hunting for explicit class-group witness (3 nmid Tam(E'), a > iota_full(E')) ===");
  \\ Base curves with rational 3-torsion and good ordinary anomalous p = 3 (a_3 = 1 or -2):
  \\ Remember if we twist E by D with D == 1 (mod 3), a_3(E^D) = (D/3)*a_3(E) = a_3(E) stays anomalous!
  \\ Base curves from Cremona with rational 3-isogeny and good anomalous p=3:
  \\ 19a1 [0,1,1,-9,-15] (tors=3, a3=-2, m=6, N=19)
  \\ 26b1 [1,-1,1,-3,3]  (tors=7 -> skip), 26a1 [1,0,1,-5,-8] (tors=3, a3=1, m=3, N=26)
  \\ 35a1 [0,1,1,9,1]    (tors=3, a3=-2, m=6, N=35)
  \\ 37b1 [0,1,1,-23,-50](tors=3, a3=1, m=3, N=37)
  \\ 50a1 [1,0,1,-1,-2]  (tors=3, a3=-2, m=6, N=50)
  \\ 56b1 [0,-1,0,0,-4]  -> check ellap
  my(bases = [
    ["19a1", [0,1,1,-9,-15]],
    ["26a1", [1,0,1,-5,-8]],
    ["35a1", [0,1,1,9,1]],
    ["37b1", [0,1,1,-23,-50]],
    ["50a1", [1,0,1,-1,-2]],
    ["91b1", [0,1,1,-7,5]],
    ["43a1_no", [0,1,1,0,0]]
  ]);
  \\ Fundamental discriminants D == 1 (mod 3) with 3 | h(Q(sqrt(D))):
  my(Ds = [-23, -59, -83, -107, -131, -139, -179, -199, -211, -227, -239, -251, -263, -283, -307, -311, 229, 257]);
  my(hits = 0);
  for(bi = 1, #bases,
    my(bname = bases[bi][1], baa = bases[bi][2]);
    my(Eb = ellinit(baa));
    if(ellglobalred(Eb)[1] % 3 == 0 || ellap(Eb, 3) % 3 != 1, next);
    my(Mb = ellisomat(Eb, 3));
    if(#Mb[1] < 2, next);
    \\ Find the 3-isogenous partner of Eb
    for(di = 1, #Ds,
      my(D = Ds[di]);
      if(D % 3 != 1, next);
      my(E = ellminimalmodel(ellinit(elltwist(Eb, D))));
      if(ellglobalred(E)[1] % 3 == 0, next);
      if(ellap(E, 3) % 3 != 1, next);
      my(M = ellisomat(E, 3));
      for(k = 1, #M[1],
        if(M[2][1, k] != 3, next);
        my(f = M[1][k][2][3]);
        my([Ev_a, phi_v] = ellisogeny(E, f));
        my(Ev = ellinit(Ev_a), ur, Ep = ellminimalmodel(Ev, &ur));
        \\ Need etale: v_3(u) == 0
        if(valuation(ur[1], 3) != 0, next);
        \\ Need 3 \nmid Tam(Ep) and 3 \nmid tors(Ep)
        my(tam_d = ellglobalred(Ep)[3], tors_d = elltors(Ep)[1]);
        if(tam_d % 3 == 0 || tors_d % 3 == 0, next);
        \\ Quick rank/generator search via ellrank (2-descent) or ellheegner!
        my(rk_info = ellrank(Ep, 0));
        my(r_lo = rk_info[1], r_hi = rk_info[2], pts = rk_info[4]);
        if(r_lo == 0 || #pts < r_lo, next);
        \\ Check if any point Q in pts lies in L_1(Ep) AND is NOT in phi(E(Q))!
        my(Cp = ellinit(Ep[1..5], 3), m = ellcard(Cp), h = m/3);
        my(u = ur[1], r_shift = ur[2]);
        for(pi = 1, #pts,
          my(Q = pts[pi]);
          my(in_L1 = if(redpt(Cp, Q, 3, h) == [0], 1, 0));
          \\ Check if Q is in phi(E(Q)) by solving phi_v(x) = u^2 * Q[1] + r_shift over Q!
          my(xv = u^2 * Q[1] + r_shift);
          my(poly = phi_v[1] - xv * phi_v[3]^2);
          my(fac = factor(poly), in_phiQ = 0);
          for(fi = 1, matsize(fac)[1],
            if(poldegree(fac[fi, 1]) == 1,
              my(xq = -polcoef(fac[fi,1],0)/polcoef(fac[fi,1],1));
              my(dy = 4*(xq^3 + E.a2*xq^2 + E.a4*xq + E.a6) + (E.a1*xq + E.a3)^2);
              if(issquare(dy), in_phiQ = 1; break);
            );
          );
          if(in_L1 == 1 && in_phiQ == 0,
            hits++;
            \\ Verify local phi(E(Q_3)) membership and p-adic heights!
            my(n = 22, L = log(1 + 3 + O(3^n)));
            my(s2p = ellpadics2(Ep, 3, n), Hp = ellpadicheight(Ep, 3, n, Q));
            my(Gp = (Hp[1] - s2p*Hp[2])/L, zp = ellpadiclog(Ep, 3, n, ellmul(Ep, Q, m))/m);
            my(tam_s = ellglobalred(E)[3], tors_s = elltors(E)[1]);
            printf("CLASS_GROUP_WITNESS,%s,D=%d,N=%d,r_lo=%d,r_hi=%d,tam=(%d,%d),tors=(%d,%d),h(D)=%d,in_L1=%d,in_phiQ=%d,vG=%d,vz=%d,vK=%d,E=%Ps,Ep=%Ps,Q=%Ps\n",
              bname, D, ellglobalred(Ep)[1], r_lo, r_hi, tam_s, tam_d, tors_s, tors_d,
              qfbclassno(D), in_L1, in_phiQ, valuation(Gp, 3), valuation(zp, 3), valuation(zp^2, 3),
              E[1..5], Ep[1..5], Q);
            if(hits >= 6, return(hits));
          );
        );
      );
    );
  );
  print("Total class-group witnesses found: ", hits);
  hits;
};

\\ Part 3: Verify exact 2-step etale p^2-isogeny algebraic formula for s_2(E_2) mod p^2!
test_twostep_s2() = {
  print("=== PART 3: Verifying 2-step etale p^2-isogeny algebraic formula for s_2(E_2) mod p^2 ===");
  \\ Chains: [name, p, E0_ainvs, E1_ainvs, E2_ainvs]
  my(chains = [
    ["8710h",  3, [1,0,1,-1528,22506],   [1,0,1,-13403,-587994], [1,0,1,-1080378,-432316564]],
    ["9709b",  3, [1,-1,0,-1058,13608],  [1,-1,0,-7208,-228942], [1,-1,0,-592508,-175741092]],
    ["10051b", 3, [1,1,0,-19,21],        [1,1,0,-174,691],       [1,1,0,-1904,31041]],
    ["10816bf",3, [0,0,0,-79,-286],      [0,0,0,-2319,-42526],   [0,0,0,-20519,-1134366]],
    ["19573a", 3, [0,-1,1,-3,1],         [0,-1,1,-23,-50],       [0,-1,1,-473,-3779]],
    ["1936g",  5, [0,0,0,-11,-14],       [0,0,0,-275,-1750],     [0,0,0,-6875,-218750]]
  ]);
  \\ Wait: check 1936g ainvs from Cremona? No, let's test the 5 exact rank-2 chains + 1183a/1936g via ellisomat from E0!
  my(seeds = [
    ["8710h",   3, [1,0,1,-1528,22506]],
    ["9709b",   3, [1,-1,0,-1058,13608]],
    ["10051b",  3, [1,1,0,-19,21]],
    ["10816bf", 3, [0,0,0,-79,-286]],
    ["19573a",  3, [0,-1,1,-3,1]],
    ["26110k",  3, [1,0,1,-213,1194]],
    ["37037e",  3, [0,1,1,-81,270]],
    ["38570h",  3, [1,1,1,-162,740]]
  ]);
  my(ok_cnt = 0);
  for(si = 1, #seeds,
    my(name = seeds[si][1], p = seeds[si][2], aa0 = seeds[si][3]);
    my(E0 = ellminimalmodel(ellinit(aa0)));
    \\ Follow etale p-isogeny step 1: E0 -> E1
    my(M0 = ellisomat(E0, p), E1 = 0, u1 = 0, r1 = 0, sig1 = 0);
    for(k = 1, #M0[1],
      if(M0[2][1, k] != p, next);
      my(f = M0[1][k][2][3]);
      my([Ev_a, phi_v] = ellisogeny(E0, f));
      my(ur, Em = ellminimalmodel(ellinit(Ev_a), &ur));
      if(valuation(ur[1], p) == 0,
        E1 = Em; u1 = ur[1]; r1 = ur[2];
        sig1 = -2 * polcoef(f, poldegree(f)-1) / pollead(f);
        break;
      );
    );
    if(E1 == 0, next);
    \\ Follow etale p-isogeny step 2: E1 -> E2
    my(M1 = ellisomat(E1, p), E2 = 0, u2 = 0, r2 = 0, sig2 = 0);
    for(k = 1, #M1[1],
      if(M1[2][1, k] != p, next);
      my(f = M1[1][k][2][3]);
      my([Ev_a, phi_v] = ellisogeny(E1, f));
      my(ur, Em = ellminimalmodel(ellinit(Ev_a), &ur));
      if(valuation(ur[1], p) == 0,
        E2 = Em; u2 = ur[1]; r2 = ur[2];
        sig2 = -2 * polcoef(f, poldegree(f)-1) / pollead(f);
        break;
      );
    );
    if(E2 == 0, next);
    my(n = 20, s2_0 = ellpadics2(E0, p, n), s2_2 = ellpadics2(E2, p, n));
    my(alg_mod_p2 = (sig2 + r2)/u2^2 + (p / (u1^2 * u2^2)) * (sig1 + r1));
    my(exact_pred = (p^2 / (u1^2 * u2^2)) * s2_0 + alg_mod_p2);
    my(v_modp2 = valuation(s2_2 - alg_mod_p2, p));
    my(v_exact = valuation(s2_2 - exact_pred, p));
    check(v_modp2 >= 2 && v_exact >= n - 2, Str("2-step s2 failed on ", name));
    ok_cnt++;
    printf("TWOSTEP,%s,p=%d,u1=%Ps,u2=%Ps,v_modp2=%d,v_exact=%d,s2_2_mod_p2=%d,alg_mod_p2=%d\n",
      name, p, u1, u2, v_modp2, v_exact, lift(Mod(s2_2, p^2)), lift(Mod(alg_mod_p2, p^2)));
  );
  print("Two-step s_2 mod p^2 verified: ", ok_cnt);
};

{
  test_class_group_twists();
  test_twostep_s2();
  print("DONE");
}
quit;
'''


def main() -> None:
    audit_existing_logs()
    (HERE / "test_descent_theorem.gp").write_text(GP_TWIST_AND_CHAIN, encoding="ascii")
    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", "test_descent_theorem.gp"],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or "DONE" not in proc.stdout:
        print("STDERR:", proc.stderr[-2000:])
        print("STDOUT:", proc.stdout[-2000:])
        raise SystemExit(1)
    (HERE / "test_descent_theorem.log").write_text(proc.stdout, encoding="utf-8")
    print(proc.stdout)


if __name__ == "__main__":
    main()
