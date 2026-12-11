#!/usr/bin/env python3
"""
Step 3 Audit: Compare our generalized Cartier + sigma_q(t_Y) census script against
PARI/GP's ellap, ellpadics2, and ellpadicregulator for ALL good ordinary primes
5 <= q <= 200 on:
  1. 389a1 (control)
  2. 433a1, 446d1, 563a1, 571b1, 643a1 (the 5 target curves)

Checks 100% exact match on:
  - reduction type (bad / supersingular / ordinary / anomalous)
  - trace a_q
  - Katz E_2(E, omega) mod q  (vs PARI's b2 - 12*ellpadics2(E, q))
  - regulator valuation v_q(R_gamma)
  - regulator residue mod q (and mod q^2 for nonanomalous; mod q^3 scaled for anomalous)
  - weighted Weierstrass equation on every evaluated division-polynomial coordinate.
"""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import tempfile
import time

from census import CURVES, compile_cartier, find_gp, sweep_curve

HERE = Path(__file__).resolve().parent
AUDIT_LIMIT = 200


def pari_audit_curve(name: str, model: list[int], basis: list[list[int]], limit: int, gp_exe: str):
    code = f"""
default(parisizemax, 1500000000);
E = ellinit({model});
B = {basis};
N = ellglobalred(E)[1];
b2 = E.b2;
ures(x, p, k) = {{
  if(padicprec(x, p) < k || valuation(x, p) < 0, error("unresolved at ", p));
  lift(Mod(lift(x), p^k))
}};
{{
forprime(p = 5, {limit},
  my(ap = ellap(E, p));
  if(N % p == 0,
    print([p, ap, "bad", 0, 0, 0, 0]); next
  );
  if(ap % p == 0,
    print([p, ap, "supersingular", 0, 0, 0, 0]); next
  );
  my(anom = ((p + 1 - ap) % p == 0));
  my(n = 6, R, v, k, s, e2);
  while(1,
    R = ellpadicregulator(E, p, n, B) / log(1 + p + O(p^(n+10)))^2;
    v = valuation(R, p);
    k = padicprec(R, p) - v;
    if(k >= 3, break);
    n += 2;
    if(n > 14, error("inconclusive at ", p));
  );
  s = ellpadics2(E, p, 3);
  e2 = ures(b2 - 12*s, p, 1);
  if(anom,
    my(r_scaled = ures(p^4 * R, p, 3));
    my(lead_mod_p = ures(R / p^v, p, 1));
    print([p, ap, "anomalous", e2, v, r_scaled, lead_mod_p]);
  ,
    my(r_mod_p2 = ures(R, p, 2));
    my(r_mod_p = r_mod_p2 % p);
    print([p, ap, "ordinary", e2, v, r_mod_p2, r_mod_p]);
  );
);
}}
quit(0);
"""
    proc = subprocess.run([gp_exe, "-fq", "-s", "128M"], input=code, text=True, capture_output=True)
    if proc.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc.stderr.splitlines()):
        raise RuntimeError(f"PARI audit failed on {name}:\n{proc.stderr[-800:]}")
    out = {}
    for ln in proc.stdout.splitlines():
        ln = ln.strip()
        if ln.startswith("["):
            p, ap, red, e2, v, r_hi, r_lo = json.loads(ln)
            out[p] = {
                "q": p,
                "a_q": ap,
                "reduction": red,
                "E2_mod_q": e2,
                "valuation": v,
                "R_hi": r_hi,
                "R_lo": r_lo,
            }
    return out


def main():
    t0 = time.perf_counter()
    gp_exe = find_gp()
    target_curves = ["389a1", "433a1", "446d1", "563a1", "571b1", "643a1"]
    report = {}
    total_checked = 0
    total_ord = 0
    total_anom = 0
    total_mismatches = 0

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        lib, compiler = compile_cartier(Path(tmp))
        for name in target_curves:
            info = CURVES[name]
            rows, _, summary = sweep_curve(
                name,
                AUDIT_LIMIT,
                workers=4,
                lib=lib,
                compiler=compiler,
                gp_exe=gp_exe,
                outdir=None,
                verify_weierstrass=True,
            )
            pari_data = pari_audit_curve(name, info["model"], info["basis"], AUDIT_LIMIT, gp_exe)

            mismatches = []
            ord_count = 0
            anom_count = 0
            ss_count = 0
            bad_count = 0
            exc_hits = []

            for r in rows:
                p = r["q"]
                pd = pari_data[p]
                total_checked += 1
                if r["reduction"] != pd["reduction"]:
                    mismatches.append((p, "reduction", r["reduction"], pd["reduction"]))
                    continue
                if r["reduction"] == "bad":
                    bad_count += 1
                    continue
                if r["a_q"] != pd["a_q"]:
                    mismatches.append((p, "a_q", r["a_q"], pd["a_q"]))
                if r["reduction"] == "supersingular":
                    ss_count += 1
                    continue
                # Good ordinary (nonanomalous or anomalous)
                ord_count += 1
                if r["E2_mod_q"] != pd["E2_mod_q"]:
                    mismatches.append((p, "E2_mod_q", r["E2_mod_q"], pd["E2_mod_q"]))
                if r["valuation"] != pd["valuation"]:
                    mismatches.append((p, "valuation", r["valuation"], pd["valuation"]))
                if r["reduction"] == "ordinary":
                    if r["R_scaled"] != pd["R_hi"]:
                        mismatches.append((p, "R_mod_q2", r["R_scaled"], pd["R_hi"]))
                    if (r["R_scaled"] % p) != pd["R_lo"]:
                        mismatches.append((p, "R_mod_q", r["R_scaled"] % p, pd["R_lo"]))
                else:
                    anom_count += 1
                    if r["R_scaled"] != pd["R_hi"]:
                        mismatches.append((p, "anomalous_q4R_mod_q3", r["R_scaled"], pd["R_hi"]))
                if isinstance(r["valuation"], int) and r["valuation"] >= 1:
                    exc_hits.append((p, r["valuation"]))

            total_ord += ord_count
            total_anom += anom_count
            total_mismatches += len(mismatches)
            report[name] = {
                "primes_5_to_200": len(rows),
                "good_ordinary_checked": ord_count,
                "anomalous_checked": anom_count,
                "supersingular": ss_count,
                "bad": bad_count,
                "exceptional_hits_le_200": exc_hits,
                "mismatches": mismatches,
                "status": "PASS" if not mismatches else "FAIL",
            }
            print(
                f"AUDIT {name:5s}: good_ord={ord_count:2d} (anom={anom_count:2d}), ss={ss_count:2d}, "
                f"exc={exc_hits}, mismatches={len(mismatches)} -> {report[name]['status']}"
            )
            if mismatches:
                for m in mismatches[:10]:
                    print("   MISMATCH:", m)

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "audit_range": [5, AUDIT_LIMIT],
        "curves": report,
        "total_pairs_checked": total_checked,
        "total_good_ordinary_checked": total_ord,
        "total_anomalous_checked": total_anom,
        "total_mismatches": total_mismatches,
        "elapsed_sec": elapsed,
        "overall_status": "PASS" if total_mismatches == 0 else "FAIL",
    }
    audit_path = HERE / "results" / "audit_5_200.json"
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    audit_path.write_text(json.dumps(out, indent=2) + "\n", encoding="ascii")
    print(f"\nOVERALL AUDIT: {out['overall_status']} ({total_ord} good ordinary pairs, {total_mismatches} mismatches, {elapsed}s)")
    if total_mismatches > 0:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
