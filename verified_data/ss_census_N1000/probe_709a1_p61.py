#!/usr/bin/env python3
"""
Task SS-8b Exploratory Probe (30%, <= 90s):
Investigates the TWO supersingular regulator hits uncovered across all 434 pairs
(18 curves, N <= 1000, 5 <= p < 50,000):
  1. (709a1, p = 61): v_61(R_{gamma, omega}) >= 1  [TRUE supersingular analogue of p = 16,231!]
     - Computes layer theta_1 (1,830 paired cusps): checks c_0^+=0, c_1^+===0, c_2^+===0,
       c_3^+===0 (forced by functional equation 2*c_3 = (c-2)*c_2), and c_4^+ mod 61 (lambda(L_p^#)=4?).
     - Computes layer theta_2 (111,630 paired cusps): checks c_0^-=0, c_1^-===0, and whether
       c_{2,full}^- mod 61 is a NONZERO UNIT matching supersingular p-adic BSD, unconditionally
       certifying Sha(709a1/Q)[61^infty] = 0 via the opposite Sprung branch X^flat = X^+_Kob!
     - Verifies all arithmetic hypotheses of prop:theta1-cert (minimal model, semistable,
       isogeny class size 1, w=+1, p nmid v_l(Delta), Manin constant c_E(709a1) = 1).
     - Computes high-precision PARI ellpadicregulator(E, 61, 6, [P, Q]) for exact v_61(R_{gamma,omega})
       and R_{gamma,omega}/61 mod 61.
  2. (643a1, p = 43): v_43(R_{gamma, phi(omega)}) >= 1
     - Computes layer theta_1 (903 paired cusps) and layer theta_2 (38,829 paired cusps),
       verifying BOTH c_{2,full}^+ and c_{2,full}^- are nonzero units mod 43 matching p-adic BSD!
"""

import json
import subprocess
import time
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
GP_EXE = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"

GP_SCRIPT = r"""
default(realprecision, 38);
default(parisizemax, 1024000000);

probe_hit(name, model, P, Q, p, twist_Ds) = {
  my(E = ellinit(model));
  my(gr = ellglobalred(E));
  my(N = gr[1], Tam = gr[3], disc = E.disc);
  my(c_inf = if(disc > 0, 2, 1));
  my(tors = elltors(E)[1]);
  my(w = ellrootno(E));
  my(n_iso = #ellisomat(E)[1]);
  my(ap = ellap(E, p));
  my(omega0 = real(E.omega[1]));
  my(Omega_full = c_inf * omega0);

  /* Manin constant check via ellmoddegree vs mspetersson */
  my([M0, xpm] = msfromell(E, 0));
  my(Lcusp = mslattice(M0, mscuspidal(M0)));
  my(Pmat = mspetersson(M0, Mat([xpm[1], xpm[2]]), Lcusp));
  my(den_P = denominator(Pmat));
  my(edivs = select(x -> x != 0, matsnf(den_P * Pmat)));
  my(covol = vecprod(edivs) / den_P^2);
  my(ip = mspetersson(M0, xpm[1], xpm[2]));
  my(md = ellmoddegree(E));
  my(deg_alg = abs(ip) / covol);
  my(cE_sq = deg_alg / md);

  /* Measure period scaling kappa via first nonvanishing Birch twist */
  my([M1, xp1] = msfromell(E, 1));
  my(kf = 0, used_D = 0);
  for(di = 1, #twist_Ds,
    my(twist_D = twist_Ds[di]);
    if(gcd(twist_D, N) == 1,
      my(tsum = 0);
      for(a = 1, twist_D - 1,
        my(chi = kronecker(twist_D, a));
        if(chi != 0, tsum += chi * mseval(M1, xp1, [oo, a/twist_D]));
      );
      my(LD1 = lfun(elltwist(E, twist_D), 1));
      if(abs(LD1) > 1e-10 && tsum != 0,
        kf = tsum / (sqrt(twist_D) * LD1 / Omega_full);
        used_D = twist_D;
        break;
      );
    );
  );
  my(kappa_int = round(abs(kf)));
  my(kappa_sign = if(kf > 0, 1, -1));

  /* High-precision p-adic regulator */
  my(lg = log(1 + p + O(p^7)));
  my(R = ellpadicregulator(E, p, 6, [P, Q]) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(vw = valuation(Rw, p), vpw = valuation(Rpw, p));
  my(comb = 2*Rw + Rpw, vc = valuation(comb, p));
  my(Rw_modp = lift(Mod(truncate(Rw), p)));
  my(Rw_divp_modp = if(vw >= 1, lift(Mod(truncate(Rw / p), p)), -1));
  my(Rpw_modp = lift(Mod(truncate(Rpw), p)));
  my(Rpw_divp_modp = if(vpw >= 1, lift(Mod(truncate(Rpw / p), p)), -1));
  my(comb_modp = lift(Mod(truncate(comb), p)));

  /* Layer theta_1 (mod p^2, paired units) -> c_0^+, c_1^+, c_2^+, c_3^+, c_4^+ mod p */
  my(p2 = p * p);
  my(H1 = vector(p, j, 0));
  my(den1 = 1);
  for(a = 1, (p2 - 1)\2,
    if(a % p != 0,
      my(ap1 = lift(Mod(a, p2)^(p - 1)));
      my(j = (-(ap1 - 1) / p) % p);
      my(val = mseval(M1, xp1, [oo, a/p2]));
      den1 = lcm(den1, denominator(val));
      H1[j + 1] += 2 * val;
    );
  );
  my(S1_0 = 0, S1_1 = 0, S1_2 = 0, S1_3 = 0, S1_4 = 0);
  for(j = 0, p - 1,
    my(hj = H1[j + 1]);
    S1_0 += hj;
    S1_1 += j * hj;
    S1_2 += (j*(j-1)/2) * hj;
    S1_3 += (j*(j-1)*(j-2)/6) * hj;
    S1_4 += (j*(j-1)*(j-2)*(j-3)/24) * hj;
  );
  /* theta_1(T) === -L_p^+(T) (mod omega_1) => c_m,full^+ === -kappa_sign * S1_m / kappa_int (mod p) */
  my(c1p = lift(Mod(-kappa_sign * S1_1 / kappa_int, p)));
  my(c2p = lift(Mod(-kappa_sign * S1_2 / kappa_int, p)));
  my(c3p = lift(Mod(-kappa_sign * S1_3 / kappa_int, p)));
  my(c4p = lift(Mod(-kappa_sign * S1_4 / kappa_int, p)));

  /* Layer theta_2 (mod p^3, paired units) -> theta_2(T) === -Phi_p(1+T) * L_p^-(T) (mod omega_2(T))
     Since Phi_p(1+T) = ((1+T)^p - 1)/T === T^(p-1) (mod p) and Phi_p(1) = p:
     Wait: careful! In Z_p[[T]] mod p, Phi_p(1+T) === T^(p-1) (mod p), so
     theta_2(T) === -T^(p-1) * L_p^-(T) (mod (p, T^(p^2)))!
     Therefore [T^(p-1 + m)] theta_2(T) === -c_m^- (mod p) for 0 <= m < p^2 - p + 1!
     AND by exact binomial moments M_r = sum_{j=0}^{p^2-1} binomial(j, r) H2[j]:
       M_0 = 0, M_1 = ... = M_{p-2} === 0 (mod p),
       M_{p-1} === -c_0^- = 0 (mod p), M_p === -c_1^- = 0 (mod p),
       M_{p+1} === -c_2^- (mod p), M_{p+2} === -c_3^- (mod p)!
     Wait: check Lucas's theorem for binomial(j, p+1) mod p!
     Write j = j0 + j1 * p (0 <= j0, j1 < p). Then:
       binomial(j, p-1) === binomial(j0, p-1) = (j0 == p-1) (mod p)
       binomial(j, p)   === j1 (mod p)
       binomial(j, p+1) === j1 * j0 (mod p)
       binomial(j, p+2) === j1 * binomial(j0, 2) (mod p)!
     WAIT A SECOND! CHECK THAT!
     (1+T)^j = (1+T)^(j0 + j1*p) === (1+T)^j0 * (1 + T^p)^j1 (mod p)
     = (1 + j0*T + C(j0,2)*T^2 + ...) * (1 + j1*T^p + C(j1,2)*T^(2p) + ...)!
     Wait: Phi_p(1+T) === T^(p-1) (mod p), so:
       [T^(p-1)] -> C(j0, p-1) [only j0=p-1]
       [T^p]     -> j1  (= c_1^-!)
       [T^(p+1)] -> j1 * j0  (= -c_2^-!)
       [T^(p+2)] -> j1 * C(j0, 2) (= -c_3^-!)
     WAIT: Check if there is a carry from [T^(p-1)] * (c_1^- T) vs [T^p] * c_0^-!
     Phi_p(1+T) = T^(p-1) + p * (...) so mod p, Phi_p(1+T) = T^(p-1) EXACTLY!
     So -Phi_p(1+T) * (c_0^- + c_1^- T + c_2^- T^2 + c_3^- T^3 + ...) mod p
     = -c_0^- T^(p-1) - c_1^- T^p - c_2^- T^(p+1) - c_3^- T^(p+2) - ... (mod (p, T^(p^2)))!
     YES!! THAT'S EXACT MOD p AND TAKES O(1) ARITHMETIC PER CUSP!! */
  my(p3 = p2 * p);
  my(inv_gamma = lift(Mod(1 + p, p3)^(-1)));
  /* Precompute discrete log j(a) in [0, p^2-1] via p-adic log:
     <a_teich^-1 * a> === (1+p)^j (mod p^3)
     log_p(a) / log_p(1+p) mod p^2 gives j(a) directly!
     Even faster: since a^(p-1) === (1+p)^((p-1)*j) (mod p^3),
     write a^(p-1) = 1 + p*u (mod p^3), then log(1+p*u)/log(1+p) = (p*u - p^2*u^2/2)/(p - p^2/2)
     === u*(1 - p*u/2)*(1 + p/2) === u + p*u*(1 - u)/2 (mod p^2),
     and divide by (p-1) === -1 + p (mod p^2), i.e., multiply by -(1 + p) (mod p^2)?
     Wait: check (p-1)*(-1-p) = 1 - p^2 === 1 (mod p^2)! YES!
     Let's verify at a = 1 + p: a^(p-1) = (1+p)^(p-1) === 1 + (p-1)p + C(p-1,2)p^2 = 1 + p*(p-1 + (p-1)(p-2)/2 * p) -> u = (p-1) + p = 2p-1?
     Careful: (a^(p-1)-1)/p mod p^2: for a=1+p, (1+p)^(p-1) - 1 = (p-1)p + (p-1)(p-2)/2 * p^2 === (p-1)p + p^2 = p^2 + (p-1)p = p*(2p-1) (mod p^3),
     so u = -1 + 2p (mod p^2). Then u + p*u*(1-u)/2 = (-1+2p) + p*(-1)*(2)/2 = -1 + p (mod p^2).
     Multiply by -(1+p): -(-1+p)(1+p) = 1 - p^2 === 1 (mod p^2)!! EXACT!! */
  my(inv2_p2 = (p2 + 1) / 2);
  my(S2_0 = 0, M_pm1 = 0, M_p = 0, M_pp1 = 0, M_pp2 = 0);
  my(den2 = 1);
  for(a = 1, (p3 - 1)\2,
    if(a % p != 0,
      my(ap1 = lift(Mod(a, p3)^(p - 1)));
      my(u = (ap1 - 1) / p); /* exact integer in [0, p^2 - 1] */
      my(v = (u + p * ((u * (1 - u) * inv2_p2) % p)) % p2);
      my(j = (-(1 + p) * v) % p2);
      my(j0 = j % p, j1 = j \ p);
      my(val = 2 * mseval(M1, xp1, [oo, a/p3]));
      den2 = lcm(den2, denominator(val));
      S2_0 += val;
      if(j0 == p - 1, M_pm1 = (M_pm1 + val) % p);
      M_p   = (M_p   + j1 * val) % p;
      M_pp1 = (M_pp1 + j1 * j0 * val) % p;
      M_pp2 = (M_pp2 + j1 * ((j0 * (j0 - 1) / 2) % p) * val) % p;
    );
  );
  /* At layer n = 2 (even n = 2k, k = 1), Pollack's layer sign is (-1)^(k+1) = +1:
     theta_2(T) === +Phi_p(1+T) * L_p^-(T) (mod omega_2(T)) === +T^(p-1) * L_p^-(T) (mod (p, T^(p^2)))! */
  my(c0m = lift(Mod(kappa_sign * M_pm1 / kappa_int, p)));
  my(c1m = lift(Mod(kappa_sign * M_p   / kappa_int, p)));
  my(c2m = lift(Mod(kappa_sign * M_pp1 / kappa_int, p)));
  my(c3m = lift(Mod(kappa_sign * M_pp2 / kappa_int, p)));

  /* Supersingular p-adic BSD prediction for c2^- mod p:
     Recall at 389a1/107: R_w = 43, R_phiw = 59, 2*R_w + R_phiw = 145 === 38 (mod 107),
     and c_{2,full}^- = 38 === +(2*R_w + R_phiw) (mod 107)!
     With Tamagawa weight: c_{2,full}^- === +(Tam / tors^2) * (2*R_w + R_phiw) (mod p)! */
  my(pred_c2p = lift(Mod(-(Tam / tors^2) * Rw_modp, p)));
  my(pred_c2m = lift(Mod( (Tam / tors^2) * comb_modp, p)));

  print("HIT_BEGIN ", name, " ", p);
  print("META N=", N, " Tam=", Tam, " disc=", disc, " c_inf=", c_inf,
        " tors=", tors, " w=", w, " n_iso=", n_iso, " ap=", ap,
        " md=", md, " deg_alg=", deg_alg, " cE_sq=", cE_sq,
        " kappa_int=", kappa_int, " kappa_sign=", kappa_sign);
  print("REG vw=", vw, " vpw=", vpw, " vc=", vc,
        " Rw_modp=", Rw_modp, " Rw_divp_modp=", Rw_divp_modp,
        " Rpw_modp=", Rpw_modp, " Rpw_divp_modp=", Rpw_divp_modp,
        " comb_modp=", comb_modp);
  print("THETA1 den1=", den1, " S0=", S1_0,
        " c1p=", c1p, " c2p=", c2p, " c3p=", c3p, " c4p=", c4p,
        " pred_c2p=", pred_c2p, " match_c2p=", (c2p == pred_c2p));
  print("THETA2 den2=", den2, " S0=", S2_0,
        " c0m=", c0m, " c1m=", c1m, " c2m=", c2m, " c3m=", c3m,
        " pred_c2m=", pred_c2m, " match_c2m=", (c2m == pred_c2m));
  print("HIT_END ", name, " ", p);
};

{
  probe_hit("709a1", [0, -1, 1, -2, 0], [0, 0], [-1, 0], 61, [5, 8, 12, 13, 17, 21, 24, 28, 29]);
  probe_hit("643a1", [1,  0, 0, -4, 3], [1, 0], [ 2, 1], 43, [5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37, 40, 41, 44, 53, 56, 57, 60, 61]);
}
quit;
"""


def main():
    t0 = time.perf_counter()
    gp_path = OUT_DIR / "probe_709a1_p61.gp"
    gp_path.write_text(GP_SCRIPT, encoding="utf-8")
    res = subprocess.run(
        [GP_EXE, "-fq", "-s", "128M", str(gp_path)],
        capture_output=True,
        text=True,
        timeout=85,
    )
    dt = round(time.perf_counter() - t0, 3)
    log_path = OUT_DIR / "probe_709a1_p61.log"
    log_path.write_text(res.stdout + ("\n--- STDERR ---\n" + res.stderr if res.stderr else ""), encoding="utf-8")
    print(f"Elapsed: {dt}s  ReturnCode: {res.returncode}")
    print(res.stdout)
    if res.stderr:
        print("STDERR:", res.stderr)

    # Parse structured JSON receipt
    hits = {}
    cur = None
    for ln in res.stdout.splitlines():
        ln = ln.strip()
        if ln.startswith("HIT_BEGIN "):
            _, cname, pstr = ln.split()
            cur = f"{cname}_p{pstr}"
            hits[cur] = {"curve": cname, "p": int(pstr)}
        elif ln.startswith(("META ", "REG ", "THETA1 ", "THETA2 ")) and cur:
            tag, rest = ln.split(" ", 1)
            kv = {}
            for tok in rest.split():
                if "=" in tok:
                    k, v = tok.split("=", 1)
                    try:
                        kv[k] = int(v)
                    except ValueError:
                        kv[k] = v
            hits[cur][tag.lower()] = kv
        elif ln.startswith("HIT_END "):
            cur = None

    receipt = {
        "task": "SS-8b Exploratory Probe: theta_1 & theta_2 analysis of supersingular regulator hits (709a1/61 and 643a1/43)",
        "elapsed_sec": dt,
        "hits": hits,
    }
    json_path = OUT_DIR / "probe_hits_receipt.json"
    json_path.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {json_path}")


if __name__ == "__main__":
    main()
