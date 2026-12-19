"""
Moonshot Probe 3B: Exact mod p^2 Verification of the Coupled Dieudonne Mixing Law
for BOTH Pollack signed leading terms (c_2^+ from theta_3, c_2^- from theta_4):
  theta_3: [T^2] theta_3 / p   == c_inf * ((p - 1)*R_w + 2*p*R_phiw)  (mod p^2)
  theta_4: [T^2] theta_4 / p^2 == -c_inf * (2*R_w + (1 - p)*R_phiw)   (mod p^2)
Tested on p = 5 (1613a1, 1483a1, 2117a1) and p = 7 (2059a1, 1933a1) -- including
the stunning 2059a1 case where v_7(2*R_w + R_phiw) = 2 yet v_7(c_2^-) = 1 due to
the -p*R_phiw crystalline carry!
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
    gp_code = r"""
/* Fast [T^2] theta_n mod Qmod (paired b, m-b for even curves w=+1) */
mt_c2(M, s, Dden, p, n, Qmod) = {
  my(m = p^(n+1), pn = p^n);
  my(g_pow = Mod(1 + p, m)^(p - 1));
  my(pw = Mod(1, m), jmap = Map());
  for(j = 0, pn - 1, mapput(jmap, lift(pw), j); pw *= g_pow);
  my(c2 = 0);
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(j = mapget(jmap, u));
    my(w = binomial(j, 2) % Qmod);
    if(w == 0, next);
    my(val = (2 * Dden * mseval(M, s, [oo, b/m])) % Qmod);
    c2 = (c2 + w * val) % Qmod;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  return((c2 * invD) % Qmod);
};

verify_modp2(lbl, ainvs, P, Q, p) = {
  my(E = ellinit(ainvs), cinf = if(E.disc > 0, 2, 1));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(lg = log(1 + p + O(p^6)));
  my(R = ellpadicregulator(E, p, 5, [P, Q]) / lg^2);
  my(p2 = p^2);
  my(Rw = lift(truncate(R[1] + O(p^3))) % p2);
  my(Rpw = lift(truncate(R[2] + O(p^3))) % p2);

  /* Compute [T^2] theta_3 mod p^3 and [T^2] theta_4 mod p^4! */
  my(th3_c2 = mt_c2(M, s, Dden, p, 3, p^3));
  my(th4_c2 = mt_c2(M, s, Dden, p, 4, p^4));
  my(obs_plus = if(th3_c2 % p == 0, (th3_c2 / p) % p2, -1));
  my(obs_minus = if(th4_c2 % p2 == 0, (th4_c2 / p2) % p2, -1));

  /* Predictions from (1 - 1/alpha)^2 * (R_w - alpha * R_phiw) with alpha^2 = -p:
     plus:  +cinf * ((p - 1)*Rw + 2*p*Rpw) mod p^2
     minus: -cinf * (2*Rw + (1 - p)*Rpw)   mod p^2 (check sign!) */
  my(pred_plus = (cinf * ((p - 1)*Rw + 2*p*Rpw)) % p2);
  my(pred_minus_neg = (-cinf * (2*Rw + (1 - p)*Rpw)) % p2);
  my(pred_minus_pos = (cinf * (2*Rw + (1 - p)*Rpw)) % p2);

  printf("MODP2|%s|p=%d|cinf=%d|Rw=%d|Rpw=%d|obs_p=%d|pred_p=%d|match_p=%d|obs_m=%d|pred_m_neg=%d|pred_m_pos=%d|match_m=%d\n",
         lbl, p, cinf, Rw, Rpw, obs_plus, pred_plus, obs_plus == pred_plus,
         obs_minus, pred_minus_neg, pred_minus_pos, obs_minus == pred_minus_neg);
};

verify_modp2("1613a1", [1,0,0,-3,1],   [0,1],  [1,0],  5);
verify_modp2("1483a1", [1,0,1,-10,16], [2,2],  [-3,2], 5);
verify_modp2("2117a1", [0,0,1,-7,6],   [1,0],  [2,0],  5);
verify_modp2("2059a1", [1,0,1,-6,-2],  [3,2],  [-1,2], 7);
verify_modp2("1933a1", [1,0,0,-13,19], [2,1],  [-2,5], 7);
"""
    # Wait: let's inject exact ainvs & gens from candidates.json so we don't guess models!
    import json
    cand = json.loads((OUT_DIR.parents[1] / "experiments/anomalous_prime_census/candidates.json").read_text(encoding="utf-8"))
    by_lbl = {c["label"]: c for c in cand["candidates"] if c["rank"] == 2}
    calls = []
    for lbl, p in [("1613a1", 5), ("1483a1", 5), ("2117a1", 5), ("2059a1", 7), ("1933a1", 7)]:
        c = by_lbl[lbl]
        a_str = "[" + ",".join(map(str, c["ainvs"])) + "]"
        P_str = "[" + ",".join(c["gens"][0]) + "]"
        Q_str = "[" + ",".join(c["gens"][1]) + "]"
        calls.append(f'verify_modp2("{lbl}", {a_str}, {P_str}, {Q_str}, {p});')
    gp_code = gp_code.split('verify_modp2("1613a1"')[0] + "\n".join(calls)

    lines = run_gp(gp_code)
    for line in lines:
        print(line)
    print(f"Elapsed: {time.time() - t0:.2f}s")
    (OUT_DIR / "probe3b_theta4_modp2.log").write_text(
        "\n".join(lines) + f"\nElapsed: {time.time() - t0:.2f}s\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
