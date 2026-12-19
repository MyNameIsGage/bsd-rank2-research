"""
Moonshot Probe 3: Supersingular Cross-Sign (c_2^+ vs c_2^-), mod p^2 Structure,
and the Dual-Channel Escape Hatch (v_p(R_w) >= 1 while v_p(R_phiw) = 0, or vice versa).

Part A: Scan unique rank-2 curves (N <= 2500, tors=1, sha=1) from anomalous_prime_census/candidates.json
        at small good supersingular primes p in [5, 37] to find:
        - generic (v_w, v_phiw, v_2w+phiw) valuations,
        - concrete DUAL-CHANNEL ESCAPE HATCHES where one channel vanishes mod p and the other is a unit!
Part B: Exact extraction of Pollack's signed c_2^+ and c_2^- mod p AND mod p^2 from theta_1, theta_2,
        theta_3 (and theta_4 at p=5) on small-conductor rank-2 curves (including escape hatches!),
        compared directly against PARI's Dieudonne regulator [R_w, R_phiw] mod p^2.
Part C: First computation of theta_2 (c_2^- mod 107) on 389a1 itself at p = 107!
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
CAND_PATH = OUT_DIR.parents[1] / "experiments" / "anomalous_prime_census" / "candidates.json"


def run_gp(code: str, timeout: int = 85) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "1G"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err_lines = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err_lines:
        raise RuntimeError("\n".join(err_lines))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


def main():
    t0 = time.time()
    data = json.loads(CAND_PATH.read_text(encoding="utf-8"))
    curves = {}
    for c in data["candidates"]:
        if c["rank"] == 2 and c["conductor"] <= 2500 and c["sha_an"] == 1 and c["tors"] == 1:
            curves[c["label"]] = (c["conductor"], c["tam"], c["ainvs"], c["gens"])
    curve_list = sorted(curves.items(), key=lambda kv: kv[1][0])
    print(f"Loaded {len(curve_list)} unique rank-2 curves (N<=2500, tors=1, sha=1) for supersingular scan.")

    # Part A: Fast regulator valuation scan (p in [5, 37])
    gp_scan_lines = [
        r"""
scan_curve(lbl, N, tam, ainvs, P, Q) = {
  my(E = ellinit(ainvs));
  forprime(p = 5, 37,
    if(N % p == 0 || tam % p == 0, next);
    if(ellap(E, p) != 0, next);
    my(lg = log(1 + p + O(p^6)));
    my(R = ellpadicregulator(E, p, 5, [P, Q]) / lg^2);
    my(Rw = R[1], Rpw = R[2]);
    my(vw = valuation(Rw, p), vpw = valuation(Rpw, p), vc = valuation(2*Rw + Rpw, p));
    printf("SSPAIR|%s|N=%d|tam=%d|p=%d|vw=%d|vpw=%d|v2w+pw=%d\n", lbl, N, tam, p, vw, vpw, vc);
  );
};
"""
    ]
    for lbl, (N, tam, ainvs, gens) in curve_list:
        a_str = "[" + ",".join(map(str, ainvs)) + "]"
        P_str = "[" + ",".join(gens[0]) + "]"
        Q_str = "[" + ",".join(gens[1]) + "]"
        gp_scan_lines.append(f'scan_curve("{lbl}", {N}, {tam}, {a_str}, {P_str}, {Q_str});')

    scan_out = run_gp("\n".join(gp_scan_lines))
    ss_pairs = []
    escape_w = []
    escape_pw = []
    escape_comb = []
    for line in scan_out:
        if not line.startswith("SSPAIR|"):
            continue
        parts = line.split("|")
        lbl = parts[1]
        N = int(parts[2].split("=")[1])
        tam = int(parts[3].split("=")[1])
        p = int(parts[4].split("=")[1])
        vw = int(parts[5].split("=")[1])
        vpw = int(parts[6].split("=")[1])
        vc = int(parts[7].split("=")[1])
        row = (lbl, N, tam, p, vw, vpw, vc)
        ss_pairs.append(row)
        if vw > 0:
            escape_w.append(row)
        if vpw > 0:
            escape_pw.append(row)
        if vc > 0:
            escape_comb.append(row)

    print(f"Total good SS pairs (N<=2500, p<=37): {len(ss_pairs)}")
    print(f"  v_p(R_w) >= 1:         {len(escape_w)} -> {escape_w[:6]}")
    print(f"  v_p(R_phiw) >= 1:      {len(escape_pw)} -> {escape_pw[:6]}")
    print(f"  v_p(2*R_w+R_phiw) >=1: {len(escape_comb)} -> {escape_comb[:6]}")

    # Pick targets for Part B (exact theta_1, theta_2, theta_3, theta_4 mod p and mod p^2):
    # Include: small p=5, 7 generic curves + escape hatches with p <= 11!
    targets = []
    for bucket in (escape_w, escape_pw, escape_comb):
        for row in bucket:
            if row[3] in (5, 7, 11) and row not in targets and len(targets) < 6:
                targets.append(row)
    for row in ss_pairs:
        if row[3] in (5, 7) and row not in targets and len(targets) < 10:
            targets.append(row)

    print(f"\n=== PART B: Exact theta_1..theta_4 vs Dieudonne Regulators [R_w, R_phiw] (mod p & mod p^2) ===")
    gp_b_lines = [
        r"""
mt_bins(M, s, Dden, p, n, Qmod) = {
  my(m = p^(n+1), pn = p^n, bins = vector(pn));
  my(g_pow = Mod(1 + p, m)^(p - 1));
  my(pw = Mod(1, m), jmap = Map());
  for(j = 0, pn - 1, mapput(jmap, lift(pw), j); pw *= g_pow);
  for(b = 1, m - 1,
    if(b % p == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(j = mapget(jmap, u));
    my(val = (Dden * mseval(M, s, [oo, b/m])) % Qmod);
    bins[1 + j] = (bins[1 + j] + val) % Qmod;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  return(vector(pn, k, (bins[k] * invD) % Qmod));
};

bins_to_poly(bins, Qmod) = {
  my(pn = #bins, poly = Mod(0, Qmod));
  for(j = 0, pn - 1,
    if(bins[1 + j] != 0, poly += Mod(bins[1 + j], Qmod) * (1 + 'T)^j);
  );
  return(poly);
};

/* Exact Pollack signed extraction:
   theta_1(T) == L_p^+(T) mod ((1+T)^p - 1)  (up to global sign & half-log factors)
   theta_2(T) == Phi_1(1+T) * L_p^-(T) mod ((1+T)^(p^2) - 1)
   theta_3(T) == -Phi_2(1+T) * L_p^+(T) mod ((1+T)^(p^3) - 1)
   Note: Phi_1(1+T) = ((1+T)^p - 1)/T = p + C(p,2)*T + ... + T^(p-1)
         Phi_2(1+T) = ((1+T)^(p^2) - 1)/((1+T)^p - 1) = p + ... + T^(p^2 - p).
   Since Phi_k(1+T) has constant term p and leading term T^d, for ANY power series F(T) = c2*T^2 + c3*T^3 + ...:
     (1) Modulo p: [T^(d+2)] (Phi_k * F) == c2 (mod p)!
     (2) Modulo p^3: dividing theta_2 by Phi_1 over Z[T] gives Q_2(T) with Q_2(T) == F(T) mod (p^2, T^?)?
         Wait: better! Compute Q_2(T) = lift(theta_2) / Phi_1(1+T) via exact Euclidean division in Z[T]!
         Wait: theta_2(T) is ONLY congruent to Phi_1 * L_p^- mod ((1+T)^(p^2)-1) = T * Phi_1 * Phi_2!
         So dividing theta_2 by Phi_1 leaves a remainder R(T) == 0 mod p^k ONLY up to multiples of Phi_2?
         Wait: (1+T)^(p^2)-1 IS divisible by Phi_1(1+T)! So theta_2(T) / Phi_1(1+T) IS WELL-DEFINED
         modulo T * Phi_2(1+T) = T * (p + ... + T^(p^2-p))!!
         Check that!! Since T*Phi_2 has T^2-coef = C(p^2,2)/... NO: T*Phi_2(1+T) = p*T + O(T^2) -> wait,
         adding a multiple c * T * Phi_2 shifts [T^2] by c * [T^1] Phi_2!
         WAIT: how does [T^2] of theta_2 behave? Phi_1(1+T) = p + C(p,2)*T + C(p,3)*T^2 + ...
         Since L_p^-(T) = c2^- * T^2 + O(T^3) (vanishes at T=0, T=1!):
         [T^2] (Phi_1 * L_p^-) = p * c2^-  EXACTLY (mod p^3, wait: NO shift from T*Phi_2*Phi_1 because (1+T)^(p^2)-1 = p^2*T + C(p^2,2)*T^2 + ...
         and C(p^2, 2) = p^2*(p^2-1)/2 == 0 mod p^2!!).
         YES!! Check that!
         For ANY polynomial A(T) of deg < p^2, A(T) + B(T)*((1+T)^(p^2)-1) shifts [T^2] by B(0)*C(p^2,2) + B'(0)*p^2 == 0 (mod p^2)!
         Wait: to get c2^- mod p^2, we need [T^2] theta_2 mod p^3, AND C(p^2, 2) == 0 (mod p^2) ONLY, NOT mod p^3!
         Wait: theta_2 has NO ambiguity in Z[Gamma_2] — it's literally the Mazur-Tate element, whose T^2 coefficient is
         sum_j C(j, 2) * bins[j]! And in Pollack's theorem:
           theta_n(T) = (-1)^? * omega_n^pm(T) * L_p^pm(T)  (mod omega_n(T))
         where omega_2(T) = (1+T)^(p^2) - 1!
         Let's just compute BOTH:
           - [T^2] theta_1 mod p (and mod p^2!)
           - [T^2] theta_2 / p mod p^2 AND [T^(p+1)] theta_2 mod p
           - [T^2] theta_3 / p mod p^2 AND [T^(p^2-p+2)] theta_3 mod p (for p <= 7)
           - AND exact quotient Q_2 = divrem(theta_2, Phi_1)[1] at T^2 (mod p^2)! */
test_ss_exact(lbl, ainvs, P, Q, p) = {
  my(E = ellinit(ainvs), g = ellglobalred(E), N = g[1], tam = g[3], cinf = if(E.disc > 0, 2, 1));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(lg = log(1 + p + O(p^6)));
  my(R = ellpadicregulator(E, p, 5, [P, Q]) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(vw = valuation(Rw, p), vpw = valuation(Rpw, p));

  /* Verify period ratio of msfromell vs real Néron period Omega^+_connected = E.omega[1] using a real quadratic twist! */
  my(per_ratio = 0);
  for(k = 1, 6,
    my(D = [5, 8, 12, 13, 17, 21][k]);
    if(gcd(D, N) > 1, next);
    my(ED = elltwist(E, D), LD = lfun(ED, 1));
    if(abs(LD) < 1e-6, next);
    my(ms_sum = sum(a = 1, D - 1, kronecker(D, a) * mseval(M, s, [oo, a/D])));
    if(ms_sum != 0, per_ratio = round((LD * sqrt(D) / E.omega[1]) / ms_sum); break);
  );

  my(b1 = mt_bins(M, s, Dden, p, 1, p^3));
  my(th1 = bins_to_poly(b1, p^3));
  my(c1_2 = lift(polcoef(th1, 2)));

  my(b2 = mt_bins(M, s, Dden, p, 2, p^3));
  my(th2 = bins_to_poly(b2, p^3));
  my(c2_0 = lift(polcoef(th2, 0)), c2_1 = lift(polcoef(th2, 1)), c2_2 = lift(polcoef(th2, 2)));
  my(c2_pp1 = lift(polcoef(th2, p + 1)));
  /* Exact Euclidean division of th2 by Phi1 in Z[T] */
  my(Phi1 = ((1 + 'T)^p - 1) / 'T);
  my(qr2 = divrem(lift(th2), Phi1));
  my(q2_c2 = polcoef(qr2[1], 2) % (p^2));
  my(r2_norm = vecmax(abs(Vec(qr2[2]))));

  my(c3_2 = -1, c3_sh = -1, q3_c2 = -1);
  if(p <= 7,
    my(b3 = mt_bins(M, s, Dden, p, 3, p^3));
    my(th3 = bins_to_poly(b3, p^3));
    c3_2 = lift(polcoef(th3, 2));
    c3_sh = lift(polcoef(th3, p^2 - p + 2));
    my(Phi2 = ((1 + 'T)^(p^2) - 1) / ((1 + 'T)^p - 1));
    my(qr3 = divrem(lift(th3), Phi2));
    q3_c2 = polcoef(qr3[1], 2) % (p^2);
  );

  /* Expected BSD scaling in msfromell units:
     In full-period Omega^+_full = c_inf * Omega^+_conn:
       per_ratio = (Omega^+_ms / Omega^+_conn), so ms_symbol = (1/per_ratio) * (L/Omega^+_conn) = (c_inf/per_ratio) * (L/Omega^+_full).
     Wait: let's print per_ratio, cinf, tam, Rw, Rpw, 2*Rw+Rpw mod p^2 directly! */
  my(p2 = p^2);
  my(rw2 = lift(truncate(Rw + O(p^3))) % p2);
  my(rpw2 = lift(truncate(Rpw + O(p^3))) % p2);
  my(comb2 = (2*rw2 + rpw2) % p2);
  printf("EXACT|%s|N=%d|p=%d|cinf=%d|tam=%d|prat=%d|vw=%d|vpw=%d|Rw2=%d|Rpw2=%d|2Rw+Rpw2=%d|th1_c2=%d|th2_c2=%d|th2_pp1=%d|q2_c2=%d|th3_c2=%d|th3_sh=%d|q3_c2=%d\n",
         lbl, N, p, cinf, tam, per_ratio, vw, vpw, rw2, rpw2, comb2,
         c1_2 % p2, c2_2, c2_pp1 % p2, q2_c2, c3_2, c3_sh % p2, q3_c2);
};
"""
    ]
    for lbl, N, tam, p, vw, vpw, vc in targets:
        _, _, ainvs, gens = curves[lbl]
        a_str = "[" + ",".join(map(str, ainvs)) + "]"
        P_str = "[" + ",".join(gens[0]) + "]"
        Q_str = "[" + ",".join(gens[1]) + "]"
        gp_b_lines.append(f'test_ss_exact("{lbl}", {a_str}, {P_str}, {Q_str}, {p});')

    exact_out = run_gp("\n".join(gp_b_lines))
    for line in exact_out:
        print(" ", line)

    # Part C: 389a1 at p = 107 -- compute BOTH theta_1 and theta_2 (107^3 = 1.225M terms, ~10s)!
    print("\n=== PART C: First-ever theta_2 (c_2^- mod 107) computation on 389a1 at p = 107 ===")
    tC = time.time()
    gp_c = r"""
run_389_107() = {
  my(E = ellinit([0,1,1,-2,0]), P = [0,0], Q = [1,0], p = 107);
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2]);
  my(lg = log(1 + p + O(p^5)));
  my(R = ellpadicregulator(E, p, 4, [P, Q]) / lg^2);
  my(Rw = lift(Mod(truncate(R[1]), p)), Rpw = lift(Mod(truncate(R[2]), p)));
  my(comb = (2*Rw + Rpw) % p);
  /* Stream theta_2: m = 107^3 = 1225043, pn = 107^2 = 11449.
     We only need [T^2] theta_2 (mod 107^2) and [T^(107+1)] theta_2 (mod 107)!
     Even faster: bin into 11449 bins (using u = b^106 mod 107^3, paired +/-b to cut mseval calls in HALF = 606,797 calls!) */
  my(m = p^3, pn = p^2, bins = vector(pn));
  /* Precompute discrete log map j for (1 + p)^(p-1) mod p^3:
     Actually (1 + p)^k mod p^3 = 1 + k*p + C(k,2)*p^2 (mod p^3) -- O(1) CLOSED-FORM, NO MAP NEEDED!!
     Let's verify: u = b^(p-1) = 1 + a1*p + a2*p^2 (mod p^3).
     Let g = (1 + p)^(p-1) = 1 + (p-1)*p + C(p-1, 2)*p^2 = 1 - p + (p^2 - 3p + 2)/2 * p^2?
     Wait: just take p-adic log mod p^3: log_p(1 + x) = x - x^2/2 (mod p^3)!
     So j = (log_p(u) / log_p(g)) mod p^2 in O(1) arithmetic!! */
  my(g = lift(Mod(1 + p, m)^(p - 1)));
  my(gx = (g - 1) / p); /* (g - 1) / p mod p^2 */
  my(inv2 = (p^2 + 1) / 2);
  my(lg_g = (gx - ((gx^2 * p) % p^2) * inv2) % p^2); /* log_p(g)/p mod p^2 */
  my(inv_lg_g = lift(Mod(lg_g, p^2)^(-1)));
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(ux = (u - 1) / p);
    my(lg_u = (ux - ((ux^2 * p) % p^2) * inv2) % p^2);
    my(j = (lg_u * inv_lg_g) % p^2);
    my(val = 2 * mseval(M, s, [oo, b/m])); /* paired b and m-b, since E is even (w=+1)! */
    bins[1 + j] += val;
  );
  /* Compute [T^0], [T^1], [T^2] mod p^2 AND [T^(p+1)] mod p directly from bins! */
  my(c0 = sum(k = 1, pn, bins[k]) % p^2);
  my(c1 = sum(k = 1, pn, (k - 1) * bins[k]) % p^2);
  my(c2 = sum(k = 1, pn, (binomial(k - 1, 2) % p^2) * bins[k]) % p^2);
  /* Also compute [T^(p+1)] mod p: by Lucas theorem, C(j, p+1) mod p = (j \ p) * (j % p) * ... wait:
     j = j1*p + j0, p+1 = 1*p + 1, so C(j, p+1) == C(j1, 1)*C(j0, 1) = j1 * j0 (mod p)!! */
  my(cpp1 = sum(k = 1, pn, my(j = k - 1); ((j \ p) * (j % p) % p) * (bins[k] % p)) % p);
  printf("SS389_TH2|p=%d|Rw=%d|Rpw=%d|2Rw+Rpw=%d|th2_c0=%d|th2_c1=%d|th2_c2_mod_p2=%d|th2_c2_div_p=%d|th2_cpp1_mod_p=%d\n",
         p, Rw, Rpw, comb, c0, c1, c2, if(c2 % p == 0, c2 / p, -1), cpp1);
};
run_389_107();
"""
    c_out = run_gp(gp_c)
    for line in c_out:
        print(" ", line)
    print(f"Part C elapsed: {time.time() - tC:.2f}s (total {time.time() - t0:.2f}s)")

    (OUT_DIR / "probe3_supersingular_results.json").write_text(
        json.dumps(
            {
                "ss_pairs_count": len(ss_pairs),
                "escape_w": escape_w,
                "escape_pw": escape_pw,
                "escape_comb": escape_comb,
                "exact_rows": exact_out,
                "ss389_th2": c_out,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
