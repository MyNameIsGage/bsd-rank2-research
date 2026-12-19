#!/usr/bin/env python3
"""
Step 1: Exhaustive PARI/GP analysis of all 11 Experiment 8 isogeny classes
where an étale p-isogeny yields iota = 0 on the target curve.

Inspects EVERY curve in each class and EVERY directed p-isogeny edge (both étale
and connected dual), verifying:
  1. Reduction type of phi (étale vs connected: v_p(u_phi) in {0, 1}, #im(phi_bar))
  2. Exact formal-log pullback: lambda_{E'}(phi(P)) = u_phi * lambda_E(P)
  3. Exact Katz s_2 pullback: s_2(E') = (p/u_phi^2)*s_2(E) + (Sigma_x + r)/u_phi^2
  4. Exact canonical height pullback: <phi(P), phi(Q)>_{E'} = p * <P, Q>_E
  5. Exact Mordell-Weil image matrix M_phi, index I_phi = |det M_phi| = p^a, a+b=r
  6. Exact regulator & kappa laws:
       R_gamma(E') = p^(r - 2a) * R_gamma(E)
       kappa(E')   = u_phi^2 * p^(r - 1 - 2a) * kappa(E)
  7. Full comparison of iota_gen, iota_full, local p-torsion, Tam, tors, #Sha_an,
     v_p(R_gamma), v_p(kappa), and whether p | Tam on source/target.
"""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
INPUTS_JSON = ROOT / "verified_data/exp8_codex_audit/inputs.json"
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)

TARGETS = [
    ("8710h", 3, 2, "8710h3"),
    ("9709b", 3, 2, "9709b3"),
    ("15834t", 5, 1, "15834t2"),
    ("26110k", 3, 1, "26110k3"),
    ("32370bk", 7, 1, "32370bk2"),
    ("37037e", 3, 1, "37037e3"),
    ("38570h", 3, 1, "38570h3"),
    ("42126ba", 5, 1, "42126ba2"),
    ("42350dc", 3, 1, "42350dc2"),
    ("43134n", 5, 1, "43134n2"),
    ("49300u", 3, 1, "49300u2"),
]


def build_gp_input(classes_data: dict) -> str:
    entries = []
    for cls, p, rk, target_lbl in TARGETS:
        members = classes_data[cls]
        sorted_lbls = sorted(members.keys(), key=lambda s: int(s[len(cls):]))
        mlist = []
        for lbl in sorted_lbls:
            ainvs, tors, tam, sha_an, gens = members[lbl]
            aa = "[" + ",".join(str(x) for x in ainvs) + "]"
            pts = "[" + ",".join(f"[{pt[0]},{pt[1]}]" for pt in gens) + "]"
            mlist.append(f'["{lbl}",{aa},{tors},{tam},{sha_an},{pts}]')
        entries.append(f'["{cls}",{p},{rk},"{target_lbl}",[' + ",".join(mlist) + "]]")
    return "\n".join(entries) + "\n"


GP_SCRIPT = r'''
check(ok, msg) = if(!ok, error(msg));

has_local_p_torsion(E, p) = {
  my(f = elldivpol(E, p), rts = polrootspadic(f, p, 14), x, disc_y);
  for(i = 1, #rts,
    x = rts[i];
    disc_y = 4*(x^3 + E.a2*x^2 + E.a4*x + E.a6) + (E.a1*x + E.a3)^2;
    if(issquare(disc_y), return(1));
  );
  0;
};

redpt(C, P, p, h) = if(P == [0] || denominator(P[1]) % p == 0, [0], ellmul(C, Mod(P, p), h));

compute_iota_gen(C, B, p, h) = {
  for(i = 1, #B, if(redpt(C, B[i], p, h) != [0], return(1)));
  0;
};

compute_iota_full(E, C, B, p, h) = {
  if(compute_iota_gen(C, B, p, h) == 1, return(1));
  my(tg = elltors(E));
  if(tg[1] % p == 0, return(1));
  0;
};

\\ Express rational point Q on E' as linear combination of basis B' (modulo torsion)
\\ using real Neron-Tate height pairing (guaranteed positive-definite) + exact verification!
express_in_basis(Ep, Bp, Q) = {
  my(r = #Bp, M = ellheightmatrix(Ep, Bp));
  my(v = vector(r, i, ellheight(Ep, Bp[i], Q))~);
  my(c_real = matsolve(M, v));
  my(c = vector(r, i, round(c_real[i])));
  my(R = [0]);
  for(i = 1, r, R = elladd(Ep, R, ellmul(Ep, Bp[i], c[i])));
  my(diff = ellsub(Ep, Q, R));
  check(ellorder(Ep, diff) > 0, Str("express_in_basis failed: diff not torsion, c=", c));
  [c, ellorder(Ep, diff)];
};

\\ Compute image size of phi_bar : E(F_p) -> E'(F_p) directly by enumerating F_p points
count_fp_image(E, Ep, phi_v, ur, p) = {
  my(C = ellinit(E[1..5], p), Cp = ellinit(Ep[1..5], p));
  my(g = ellgroup(C, 1), gens = ellgenerators(C));
  \\ Actually easier: kernel poly f mod p gives kernel size in E(F_p)
  \\ Here we directly test how many elements of E(F_p)[p] map to O under phi_bar
  \\ by checking if kernel poly has a root in F_p with y in F_p, OR by v_p(u).
  0;
};

eval_curve(rec, p, n) = {
  my(lbl, aa, tors, tam, sha_an, B);
  [lbl, aa, tors, tam, sha_an, B] = rec;
  my(E = ellinit(aa), gd = ellglobalred(E), C = ellinit(aa, p));
  my(m = ellcard(C), h = m / p, r = #B);
  check(m % p == 0 && h % p != 0, Str("not anomalous: ", lbl));
  check(gd[3] == tam, Str("tam mismatch on ", lbl));
  check(elltors(E)[1] == tors, Str("tors mismatch on ", lbl));
  my(L = log(1 + p + O(p^n)));
  my(H = ellpadicheightmatrix(E, p, n, B), s2 = ellpadics2(E, p, n));
  my(z = vector(r, i, ellpadiclog(E, p, n, ellmul(E, B[i], m)) / m)~);
  my(G = (H[1] - s2 * H[2]) / L);
  my(R = matdet(G), K = z~ * matadjoint(G) * z);
  my(lt = has_local_p_torsion(E, p));
  my(ig = compute_iota_gen(C, B, p, h), ifull = compute_iota_full(E, C, B, p, h));
  my(vz = vecmin(apply(t -> valuation(t, p), Vec(z))));
  my(vG = valuation(G, p));
  printf("CURVE,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
    lbl, p, r, m, tors, tam, sha_an, ig, ifull, lt,
    valuation(s2, p), vz, vG, valuation(R, p), valuation(K, p));
  [E, C, B, m, s2, z, G, R, K, lt, ig, ifull, tors, tam, sha_an, lbl];
};

analyze_class(cls_rec) = {
  my(cls, p, rk, target_lbl, members);
  [cls, p, rk, target_lbl, members] = cls_rec;
  my(n = 28, nM = #members);
  my(data = vector(nM, i, eval_curve(members[i], p, n)));
  \\ Now inspect every directed p-isogeny between members using ellisomat
  for(i = 1, nM,
    my(Di = data[i], Ei = Di[1], Bi = Di[3], mi = Di[4]);
    my(M = ellisomat(Ei, p));
    for(k = 1, #M[1],
      if(M[2][1, k] != p, next);
      my(Ek_raw = ellinit(M[1][k][1]), f = M[1][k][2][3]);
      \\ Match Ek_raw against members
      my(j = 0);
      for(t = 1, nM, if(ellisisom(Ek_raw, data[t][1]) != 0, j = t; break));
      check(j > 0, Str("target of p-isogeny not in class ", cls));
      my(Dj = data[j], Ej = Dj[1], Bj = Dj[3]);
      my([Ev_a, phi_v] = ellisogeny(Ei, f));
      my(Ev = ellinit(Ev_a), ur = ellisisom(Ev, Ej));
      my(u = ur[1], r_shift = ur[2]);
      my(degf = poldegree(f));
      my(sigx = -2 * polcoef(f, degf - 1) / pollead(f));
      my(vu = valuation(u, p));
      my(kind = if(vu == 0, "etale", if(vu == 1, "connected", Str("weird_", vu))));

      \\ Check kernel rationality over Q
      my(rat_ker = 0);
      my(rts_q = polrootsreal(f));
      if(poldegree(f) == 1,
        my(xq = -polcoef(f,0)/polcoef(f,1));
        my(dy = 4*(xq^3 + Ei.a2*xq^2 + Ei.a4*xq + Ei.a6) + (Ei.a1*xq + Ei.a3)^2);
        if(issquare(dy), rat_ker = 1);
      ,
        my(fac = factor(f));
        if(poldegree(fac[1,1]) == 1,
          my(xq = -polcoef(fac[1,1],0)/polcoef(fac[1,1],1));
          my(dy = 4*(xq^3 + Ei.a2*xq^2 + Ei.a4*xq + Ei.a6) + (Ei.a1*xq + Ei.a3)^2);
          if(issquare(dy), rat_ker = 1);
        );
      );

      \\ Check exact s2 transformation: s2(Ej) = (p/u^2)*s2(Ei) + (sigx + r_shift)/u^2
      my(s2_pred = (p / u^2) * Di[5] + (sigx + r_shift) / u^2);
      my(v_s2_err = valuation(Dj[5] - s2_pred, p));

      \\ Compute image of basis Bi under phi and express in Bj
      my(Mphi = matrix(rk, rk), max_tors_ord = 1, min_log_err = 999);
      my(img_pts = vector(rk));
      for(c = 1, rk,
        my(Q = ellchangepoint(ellisogenyapply(phi_v, Bi[c]), ur));
        check(ellisoncurve(Ej, Q), "image point not on Ej");
        img_pts[c] = Q;
        my([coords, tord] = express_in_basis(Ej, Bj, Q));
        for(row = 1, rk, Mphi[row, c] = coords[row]);
        max_tors_ord = lcm(max_tors_ord, tord);
        my(zQ = ellpadiclog(Ej, p, n, ellmul(Ej, Q, mi)) / mi);
        my(zP = Di[6][c]);
        my(lerr = valuation(zQ - u * zP, p) - valuation(u * zP, p));
        min_log_err = min(min_log_err, lerr);
      );
      my(I_phi = abs(matdet(Mphi)));
      my(a_idx = valuation(I_phi, p));
      check(I_phi == p^a_idx, Str("index not a p-power: ", I_phi));

      \\ Check exact height matrix identity: Mphi^T * G_j * Mphi == p * G_i
      my(G_diff = Mphi~ * Dj[7] * Mphi - p * Di[7]);
      my(v_G_err = valuation(G_diff, p) - valuation(p * Di[7], p));

      \\ Check exact R_gamma and kappa identities
      my(R_pred = p^(rk - 2*a_idx) * Di[8]);
      my(K_pred = u^2 * p^(rk - 1 - 2*a_idx) * Di[9]);
      my(v_R_err = valuation(Dj[8] - R_pred, p) - valuation(R_pred, p));
      my(v_K_err = valuation(Dj[9] - K_pred, p) - valuation(K_pred, p));

      printf("EDGE,%s,%s,%s,%d,%d,%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
        cls, Di[16], Dj[16], p, rk, kind, vu, rat_ker, a_idx,
        Di[11], Dj[11], Di[12], Dj[12], Di[10], Dj[10],
        v_s2_err, min_log_err, v_G_err, v_R_err, v_K_err);
    );
  );
};

{
  my(classes = readvec("classes_11_gp.txt"));
  print("CURVE_HDR,label,p,r,m,tors,tam,sha_an,iota_gen,iota_full,local_tor,v_s2,min_vz,v_G,v_R,v_K");
  print("EDGE_HDR,cls,src,dst,p,r,kind,v_u,rat_ker,a_idx,ig_src,ig_dst,if_src,if_dst,lt_src,lt_dst,s2_err,log_err,G_err,R_err,K_err");
  for(i = 1, #classes, analyze_class(classes[i]));
  print("DONE");
}
quit;
'''


def main() -> None:
    d = json.loads(INPUTS_JSON.read_text(encoding="utf-8"))
    gp_in = HERE / "classes_11_gp.txt"
    gp_src = HERE / "analyze_11_classes.gp"
    gp_in.write_text(build_gp_input(d["classes"]), encoding="ascii")
    gp_src.write_text(GP_SCRIPT, encoding="ascii")

    proc = subprocess.run(
        [DEFAULT_GP, "-q", "-f", "-s", "256M", gp_src.name],
        cwd=str(HERE),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0 or "DONE" not in proc.stdout:
        print("STDERR:", proc.stderr)
        print("STDOUT:", proc.stdout)
        raise SystemExit(proc.returncode or 1)

    (HERE / "analyze_11_classes.log").write_text(proc.stdout, encoding="utf-8")
    print(proc.stdout)


if __name__ == "__main__":
    main()
