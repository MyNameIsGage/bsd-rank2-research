#!/usr/bin/env python3
"""
Task SS-7 Clean-Room Exploratory Probe:
  1. Independent PARI/GP cross-audit of 446d1 (p = 19, 61) and 433a1 (p = 89, 191)
     plus 389a1 (p = 107) control:
       - minimal model, ellglobalred, elltors, ellrootno, ellisomat, ellrank
       - measured period factor kappa via Birch quadratic twists
       - direct msfromell(E, 1) + mseval layer-1 theta_1(T) computation
       - ellpadicregulator(E, p, 4, [P, Q]) / log_p(1+p)^2
       - check c_{2,full}^+ === -(Tam / tors^2) * R_{gamma, omega} (mod p)
  2. Direct PARI/GP verification of the Manin constant c_E = 1 on 389a1 (and 433a1, 446d1)
     via BOTH:
       (A) ellmoddegree(E) (= deg(phi_E)/c_E^2) vs algebraic intersection pairing
           mspetersson(M, x+, x-) on cuspidal homology H_1(X_0(N), Z)
       (B) Birch quadratic-twist period ratio against primitive cuspidal homology symbol.
"""

import json
import os
import subprocess
import time

GP_EXE = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

GP_SCRIPT = r"""
default(realprecision, 38);
default(parisizemax, 512000000);

kronecker_twist_sum(M, xp, D) = {
  my(s = 0);
  for(a = 1, D - 1,
    my(chi = kronecker(D, a));
    if(chi != 0, s += chi * mseval(M, xp, [oo, a/D]));
  );
  s;
};

check_curve_and_primes(name, model, twist_Ds, primes) = {
  my(E = ellinit(model));
  my(gr = ellglobalred(E));
  my(N = gr[1], Tam = gr[3], disc = E.disc);
  my(c_inf = if(disc > 0, 2, 1));
  my(tors = elltors(E)[1]);
  my(w = ellrootno(E));
  my(n_iso = #ellisomat(E)[1]);
  my(rk = ellrank(E));
  my(pts = ellratpoints(E, 20));
  \\ Pick pair [P, Q] from small rational points minimizing nonzero canonical height determinant
  my(best_det = 1e99, P = 0, Q = 0);
  for(i = 1, #pts,
    for(j = i + 1, #pts,
      my(d = matdet(ellheightmatrix(E, [pts[i], pts[j]])));
      if(d > 1e-6 && d < best_det - 1e-9,
        best_det = d;
        P = pts[i];
        Q = pts[j];
      );
    );
  );
  my(reg_real = best_det);
  my(L2_half = ellL1(E, 2) / 2);
  my(sha_an = L2_half / (ellbsd(E) * reg_real));
  my(omega0 = real(E.omega[1]));
  my(Omega_full = c_inf * omega0);

  \\ Modular symbols (full sign=0 for intersection/Manin check, and sign=+1 for theta_1)
  my([M0, xpm] = msfromell(E, 0));
  my(xp0 = xpm[1], xm0 = xpm[2]);
  my(ip = mspetersson(M0, xp0, xm0));
  my(md = ellmoddegree(E));

  \\ Exact image lattice Phi(H_1(X_0(N), Z)) inside Q^2 under (xp0, xm0)
  my(C = mscuspidal(M0));
  my(Lcusp = mslattice(M0, C));
  my(Pmat = mspetersson(M0, Mat([xp0, xm0]), Lcusp));
  my(den_P = denominator(Pmat));
  my(gcd_p = content(Pmat[1,]));
  my(gcd_m = content(Pmat[2,]));
  my(snf = matsnf(den_P * Pmat));
  my(edivs = select(x -> x != 0, snf));
  my(covol = vecprod(edivs) / den_P^2);
  my(deg_alg = abs(ip) / covol);
  my(cE_sq_moddeg = deg_alg / md);

  \\ Sign +1 modular symbol for theta_1
  my([M1, xp1] = msfromell(E, 1));

  \\ Measure kappa_full = (xp1 twist sum) / (sqrt(D) * L(E_D, 1) / Omega_full)
  \\ and kappa_omega0 = (xp1 twist sum) / (sqrt(D) * L(E_D, 1) / omega0)
  my(kappa_full_list = List(), kappa_omega0_list = List());
  for(idx = 1, #twist_Ds,
    my(D = twist_Ds[idx]);
    if(gcd(D, N) == 1,
      my(tsum = kronecker_twist_sum(M1, xp1, D));
      my(ED = elltwist(E, D));
      my(LD1 = lfun(ED, 1));
      if(abs(LD1) > 1e-10 && tsum != 0,
        my(kf = tsum / (sqrt(D) * LD1 / Omega_full));
        my(k0 = tsum / (sqrt(D) * LD1 / omega0));
        listput(kappa_full_list, [D, tsum, kf, k0]);
      );
    );
  );
  my(kappa_int = round(abs(kappa_full_list[1][3])));
  my(kappa_sign = if(kappa_full_list[1][3] > 0, 1, -1));

  print("CURVE_BEGIN ", name);
  print("META N=", N, " Tam=", Tam, " disc=", disc, " c_inf=", c_inf,
        " tors=", tors, " w=", w, " n_iso=", n_iso,
        " rk_bounds=[", rk[1], ",", rk[2], "]",
        " sha_an=", precision(sha_an, 12),
        " P=", P, " Q=", Q);
  print("MANIN md=", md, " ip=", ip, " den_P=", den_P, " gcd_p=", gcd_p, " gcd_m=", gcd_m,
        " edivs=", edivs, " covol=", covol,
        " deg_alg=", deg_alg, " cE_sq_moddeg=", cE_sq_moddeg);
  for(idx = 1, #kappa_full_list,
    my(rec = kappa_full_list[idx]);
    print("TWIST D=", rec[1], " tsum=", rec[2],
          " kappa_full=", precision(rec[3], 15),
          " kappa_omega0=", precision(rec[4], 15));
  );

  \\ Check each supersingular prime p
  for(pi = 1, #primes,
    my(p = primes[pi]);
    my(ap = ellap(E, p));
    my(p2 = p * p);
    my(H = vector(p, j, 0));
    my(den_lcm = 1);
    \\ Loop over paired units a in [1, (p^2 - 1)/2] coprime to p
    for(a = 1, (p2 - 1)\2,
      if(a % p != 0,
        \\ j(a) in [0, p-1] such that <a_teich^-1 * a> === (1+p)^j (mod p^2)
        \\ Since a^(p-1) === (1+p)^(-j*p) === 1 - j*p (mod p^2) wait:
        \\ a/omega(a) === a^(1-p) === (1+p)^j === 1 + j*p (mod p^2)
        \\ => a^(p-1) === 1 - j*p (mod p^2) => j === -(a^(p-1) - 1)/p (mod p)
        my(ap1 = lift(Mod(a, p2)^(p - 1)));
        my(j = (-(ap1 - 1) / p) % p);
        my(val = mseval(M1, xp1, [oo, a/p2]));
        den_lcm = lcm(den_lcm, denominator(val));
        \\ Pair +a and -a (even plus symbol, j(-a) = j(a))
        H[j + 1] += 2 * val;
      );
    );
    \\ Compute binomial moments S0, S1, S2, S3
    my(S0 = 0, S1 = 0, S2 = 0, S3 = 0);
    for(j = 0, p - 1,
      my(hj = H[j + 1]);
      S0 += hj;
      S1 += j * hj;
      S2 += (j * (j - 1) / 2) * hj;
      S3 += (j * (j - 1) * (j - 2) / 6) * hj;
    );
    \\ Signed c2^+ in PARI normalization: theta_1(T) === -L_p^+(T) (mod omega_1)
    my(c2_pari = lift(Mod(-kappa_sign * S2, p)));
    my(c2_full = lift(Mod(c2_pari / kappa_int, p)));
    my(S1_modp = lift(Mod(S1, p)));

    \\ Independent PARI p-adic regulator
    my(reg_vec = ellpadicregulator(E, p, 4, [P, Q]));
    my(L2 = log(1 + p + O(p^5))^2);
    my(R_omega = reg_vec[1] / L2);
    my(R_phi   = reg_vec[2] / L2);
    my(v_omega = valuation(R_omega, p));
    my(v_phi   = valuation(R_phi, p));
    my(R_omega_modp = lift(Mod(truncate(R_omega), p)));
    my(R_phi_modp   = lift(Mod(truncate(R_phi), p)));
    my(pred_tam = lift(Mod(-(Tam / tors^2) * R_omega_modp, p)));
    my(pred_lit = lift(Mod(-R_omega_modp, p)));

    print("PRIME p=", p, " ap=", ap, " den_lcm=", den_lcm,
          " S0=", S0, " S1_modp=", S1_modp,
          " c2_pari=", c2_pari, " c2_full=", c2_full,
          " v_omega=", v_omega, " v_phi=", v_phi,
          " R_omega=", R_omega_modp, " R_phi=", R_phi_modp,
          " pred_tam=", pred_tam, " pred_lit=", pred_lit,
          " match_tam=", (c2_full == pred_tam),
          " match_lit=", (c2_full == pred_lit));
  );
  print("CURVE_END ", name);
};

{
  check_curve_and_primes("389a1", [0, 1, 1, -2, 0], [5, 8, 12], [107]);
  check_curve_and_primes("433a1", [1, 0, 0, 0, 1],  [5, 8, 12], [89, 191]);
  check_curve_and_primes("446d1", [1, -1, 0, -4, 4],[5, 13, 17], [19, 61]);
}
quit;
"""

def main():
    t0 = time.perf_counter()
    gp_path = os.path.join(OUT_DIR, "cleanroom_ss7_probe.gp")
    with open(gp_path, "w", encoding="utf-8") as f:
        f.write(GP_SCRIPT)

    proc = subprocess.run(
        [GP_EXE, "-fq", "-s", "128M", gp_path],
        capture_output=True,
        text=True,
        timeout=85,
    )
    elapsed = time.perf_counter() - t0
    log_path = os.path.join(OUT_DIR, "cleanroom_ss7_probe.log")
    with open(log_path, "w", encoding="utf-8") as f:
        f.write(proc.stdout)
        if proc.stderr:
            f.write("\n--- STDERR ---\n" + proc.stderr)

    print(f"Elapsed: {elapsed:.3f}s  ReturnCode: {proc.returncode}")
    print(proc.stdout)
    if proc.stderr:
        print("STDERR:", proc.stderr)

    # Parse structured receipt
    curves = {}
    cur = None
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line.startswith("CURVE_BEGIN "):
            cur = line.split()[1]
            curves[cur] = {"twists": [], "primes": []}
        elif line.startswith("META ") and cur:
            curves[cur]["meta_raw"] = line[5:]
        elif line.startswith("MANIN ") and cur:
            kv = dict(tok.split("=", 1) for tok in line[6:].split() if "=" in tok)
            curves[cur]["manin"] = kv
        elif line.startswith("TWIST ") and cur:
            kv = dict(tok.split("=", 1) for tok in line[6:].split() if "=" in tok)
            curves[cur]["twists"].append(kv)
        elif line.startswith("PRIME ") and cur:
            kv = dict(tok.split("=", 1) for tok in line[6:].split() if "=" in tok)
            curves[cur]["primes"].append(kv)
        elif line.startswith("CURVE_END "):
            cur = None

    receipt = {
        "task": "SS-7 clean-room cross-audit (446d1, 433a1, 389a1) + Manin constant c_E verification",
        "elapsed_seconds": round(elapsed, 3),
        "gp_returncode": proc.returncode,
        "curves": curves,
    }
    json_path = os.path.join(OUT_DIR, "cleanroom_ss7_receipt.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print(f"Wrote receipt: {json_path}")

if __name__ == "__main__":
    main()
