"""
Target 3: Wave 3 Supersingular Dieudonne Mixing Tamagawa & Torsion Erratum Verification.

Re-checks Wave 3's supersingular coupled Dieudonne mixing law on:
  - 794a1 at p = 11 (Tam = 2, T = 1, c_inf = 1) at layers theta_1, theta_2, theta_3 (mod 11 and mod 121)
  - 446d1 at p = 19 (Tam = 2, T = 1, c_inf = 2) at layers theta_1, theta_2 (mod 19)
  - 664a1 at p = 23 (Tam = 4, T = 1, c_inf = 1) at layer theta_1 (mod 23)
  - All 5 Wave 3 mod-p^3 table curves (1613a1/5, 1483a1/5, 2117a1/5, 2059a1/7, 1933a1/7; all Tam = 1, T = 1)
  - Three nontrivial torsion + Tamagawa supersingular controls:
      1443c1/41 (Tam = 2, T = 2, c_inf = 2 -> Tam/T^2 = 1/2)
      1615a1/41 (Tam = 8, T = 2, c_inf = 2 -> Tam/T^2 = 2)
      2175c1/47 (Tam = 8, T = 4, c_inf = 2 -> Tam/T^2 = 1/2)

Confirms that restoring the full BSD arithmetic factor (c_inf * #Sha * Tam / T^2)
resolves the factor-of-2 discrepancy (3 predicted vs 6 exact on 794a1/11 and 446d1/19)
and all nontrivial Tamagawa/torsion cases while leaving the coupled Dieudonne mixing
matrix M_p = [[p-1, 2p], [2, 1-p]] completely intact (including mod 11^2 on 794a1/11).

Deliverables:
  - exp3_wave3_tamagawa_erratum.json
  - exp3_wave3_tamagawa_erratum.log
"""
import hashlib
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


def run_gp(code: str, timeout: int = 120) -> list[str]:
    p = subprocess.run(
        [GP, "-fq", "-s", "1G"],
        input=code + "\nquit\n",
        text=True,
        capture_output=True,
        timeout=timeout,
        check=True,
    )
    err = [l for l in p.stderr.splitlines() if l.strip() and "Warning:" not in l]
    if err:
        raise RuntimeError("\n".join(err))
    return [line.strip() for line in p.stdout.splitlines() if line.strip()]


GP_SCRIPT = r"""
mt_c2_fast(M, s, Dden, p, n, Qmod) = {
  my(m = p^(n+1), pn = p^n);
  my(g_step = Mod(1 + p, m)^(p - 1));
  my(lg_g = log(lift(g_step) + O(p^(n+1))) / p);
  my(inv_lg_g = lift(truncate(1 / lg_g + O(p^n))) % pn);
  my(c2 = 0);
  for(b = 1, (m - 1) / 2,
    if(b % p == 0, next);
    my(val = (2 * Dden * mseval(M, s, [oo, b/m])) % Qmod);
    if(val == 0, next);
    my(u = lift(Mod(b, m)^(p - 1)));
    my(lg_u = lift(truncate(log(u + O(p^(n+1))) / p + O(p^n))) % pn);
    my(j = (lg_u * inv_lg_g) % pn);
    my(w = binomial(j, 2) % Qmod);
    c2 = (c2 + w * val) % Qmod;
  );
  my(invD = lift(Mod(Dden, Qmod)^(-1)));
  return((c2 * invD) % Qmod);
};

check_ss(lbl, ainvs, gens, p, layers) = {
  my(E = ellinit(ainvs));
  my(gred = ellglobalred(E), N = gred[1], tam = gred[3]);
  my(cinf = if(E.disc > 0, 2, 1), T = elltors(E)[1]);
  my(ap = ellap(E, p));
  my(Ms = msfromell(E, 1), M = Ms[1], s = Ms[2], Dden = denominator(s));
  my(lg = log(1 + p + O(p^6)));
  my(R = ellpadicregulator(E, p, 5, gens) / lg^2);
  my(Rw = R[1], Rpw = R[2]);
  my(Cplus = (p - 1)*Rw + 2*p*Rpw, Cminus = 2*Rw + (1 - p)*Rpw);
  printf("SS_CURVE|%s|N=%d|p=%d|ap=%d|cinf=%d|tam=%d|T=%d|Dden=%d|Rw_p=%d|Rpw_p=%d\n",
         lbl, N, p, ap, cinf, tam, T, Dden,
         lift(truncate(Rw + O(p^2))) % p, lift(truncate(Rpw + O(p^2))) % p);
  for(k = 1, #layers,
    my(n = layers[k]);
    my(prec = if(n % 2 == 1, (n + 1)/2, n/2));
    my(divpow = if(n % 2 == 1, (n - 1)/2, n/2));
    my(Qmod = p^(divpow + prec));
    my(c2 = mt_c2_fast(M, s, Dden, p, n, Qmod));
    my(obs = (c2 / p^divpow) % p^prec);
    my(sgn = if(n % 2 == 1, (-1)^((n+1)/2), (-1)^(n/2 - 1)));
    my(Cbase = if(n % 2 == 1, Cplus, Cminus));
    my(pred_noTam = lift(truncate(sgn * cinf * Cbase + O(p^(prec+1)))) % p^prec);
    my(pred_withTamNoT = lift(truncate(sgn * cinf * tam * Cbase + O(p^(prec+1)))) % p^prec);
    my(pred_full = lift(truncate(sgn * cinf * (tam / T^2) * Cbase + O(p^(prec+1)))) % p^prec);
    printf("SS_LAYER|%s|p=%d|n=%d|prec=%d|mod=%d|obs=%d|pred_noTam=%d|pred_withTamNoT=%d|pred_full=%d|ok_noTam=%d|ok_withTamNoT=%d|ok_full=%d\n",
           lbl, p, n, prec, p^prec, obs, pred_noTam, pred_withTamNoT, pred_full,
           obs==pred_noTam, obs==pred_withTamNoT, obs==pred_full);
  );
};

{
  /* Primary Target 3 curves (Tam > 1, T = 1) */
  check_ss("794a1",  [1, 0, 1, -3, 2],      [[1, 0], [-1, 2]],   11, [1, 2, 3]);
  check_ss("446d1",  [1, -1, 0, -4, 4],     [[2, 0], [1, 0]],    19, [1, 2]);
  check_ss("664a1",  [0, 0, 0, -7, 10],     [[1, 2], [2, 2]],    23, [1]);
  /* Wave 3 table curves (all Tam = 1, T = 1) */
  check_ss("1613a1", [0, 1, 1, -3, 0],      [[0, 0], [-2, 1]],    5, [1, 2, 3, 4]);
  check_ss("1483a1", [0, 1, 1, 2, 2],       [[-1, 0], [0, 1]],    5, [1, 2, 3, 4]);
  check_ss("2117a1", [0, 1, 1, -8, 6],      [[1, 0], [2, 1]],     5, [1, 2, 3, 4]);
  check_ss("2059a1", [0, 1, 1, -36, 72],    [[3, 0], [5, 6]],     7, [1, 2, 3]);
  check_ss("1933a1", [1, 0, 0, 1, -2],      [[1, 0], [2, 2]],     7, [1, 2, 3]);
  /* Nontrivial torsion + Tamagawa supersingular controls */
  check_ss("1443c1", [1, 1, 1, -9, 6],      [[2, 0], [4, 5]],    41, [1]);
  check_ss("1615a1", [1, 0, 0, -215, 1192], [[9, -2], [-1, 38]], 41, [1]);
  check_ss("2175c1", [1, 1, 1, -688, 6656], [[14, -3], [11, 18]],47, [1]);
}
"""


def main():
    t0 = time.time()
    lines = run_gp(GP_SCRIPT, timeout=120)
    log_path = OUT_DIR / "exp3_wave3_tamagawa_erratum.log"
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    curves = {}
    layers = []
    for line in lines:
        parts = line.split("|")
        if parts[0] == "SS_CURVE":
            curves[parts[1]] = dict(tok.split("=", 1) for tok in parts[2:])
        elif parts[0] == "SS_LAYER":
            row = {"curve": parts[1]}
            row.update(dict(tok.split("=", 1) for tok in parts[2:]))
            layers.append(row)

    summary = {
        "curves_tested": len(curves),
        "total_layers": len(layers),
        "ok_noTam": sum(1 for r in layers if r["ok_noTam"] == "1"),
        "ok_withTamNoT": sum(1 for r in layers if r["ok_withTamNoT"] == "1"),
        "ok_full_Tam_div_T2": sum(1 for r in layers if r["ok_full"] == "1"),
        "target_erratum_rows": [
            r for r in layers if r["curve"] in ("794a1", "446d1", "664a1", "1443c1", "1615a1", "2175c1")
        ],
    }

    receipt = {
        "experiment": "exp3_wave3_tamagawa_erratum",
        "elapsed_s": round(time.time() - t0, 3),
        "summary": summary,
        "curves": curves,
        "layers": layers,
    }
    out_json = OUT_DIR / "exp3_wave3_tamagawa_erratum.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"exp3 DONE in {receipt['elapsed_s']}s | SHA-256: {hashlib.sha256(raw).hexdigest()}")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
