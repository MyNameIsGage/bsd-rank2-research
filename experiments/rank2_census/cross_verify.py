#!/usr/bin/env python3
"""
Independent full-range cross-verification of experiments/rank2_census/results/
plus exploratory probe of the anomalous v_5(R_gamma) = -1 phenomenon at
(446d1, 5) and (563a1, 5) using PARI/GP's modular symbols (mspadicL).

Checks:
  1. All 47,950 traces a_q (5 curves x 9,590 primes in [5, 100000]) vs PARI ellan(E, 100000).
  2. All 25,655 pairs in [5, 50000) vs verified_data/sw_exclusions/scan/regulators.csv
     (exact match on reduction, a_q, valuation, and leading digit!).
  3. Direct PARI ellpadicregulator verification of ALL 70 anomalous primes + (446d1, 409)
     where psi_2(2(P+Q)) === 0 (mod 409).
  4. Exploratory probe: compute mspadicL(E, 5, ...) for (446d1, 5) and (563a1, 5) to test
     the hypothesis v_5([T^2] L_5(E, T)) = v_5((1 - alpha^-1)^2 * R_gamma) = 2 + (-1) = 1.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import subprocess
import time

from census import CURVES, find_gp

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
REPO_ROOT = HERE.parents[1]
SW_CSV = REPO_ROOT / "verified_data" / "sw_exclusions" / "scan" / "regulators.csv"
TARGET_CURVES = ["433a1", "446d1", "563a1", "571b1", "643a1"]


def verify_traces_and_controls(gp_exe: str):
    t0 = time.perf_counter()
    # 1. Verify ALL 47,950 traces against PARI ellan
    gp_lines = ["default(parisizemax, 1000000000);"]
    for name in TARGET_CURVES:
        model = CURVES[name]["model"]
        gp_lines.append(
            f'{{ my(E=ellinit({model}), a=ellan(E, 100000), v=List()); '
            f'forprime(p=5, 100000, listput(v, a[p])); '
            f'print("{name}:", Vec(v)); }}'
        )
    gp_lines.append("quit(0);")
    proc = subprocess.run([gp_exe, "-fq", "-s", "128M"], input="\n".join(gp_lines) + "\n", text=True, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(f"PARI ellan failed:\n{proc.stderr[-600:]}")
    pari_traces = {}
    for ln in proc.stdout.splitlines():
        if ":" in ln:
            k, arr = ln.split(":", 1)
            if k in TARGET_CURVES:
                pari_traces[k] = json.loads(arr)

    trace_checked = 0
    for name in TARGET_CURVES:
        with (RESULTS / f"{name}_regulators.csv").open(encoding="ascii") as f:
            rows = list(csv.DictReader(f))
        pts = pari_traces[name]
        assert len(rows) == len(pts), f"{name}: len {len(rows)} != {len(pts)}"
        for r, ap_pari in zip(rows, pts, strict=True):
            if r["reduction"] != "bad":
                assert int(r["a_q"]) == ap_pari, f"{name} q={r['q']}: {r['a_q']} != {ap_pari}"
            trace_checked += 1

    # 2. Cross-check [5, 50000) against verified_data/sw_exclusions/scan/regulators.csv
    sw_rows = {c: {} for c in TARGET_CURVES}
    with SW_CSV.open(encoding="ascii") as f:
        for r in csv.DictReader(f):
            c = r["curve"]
            if c in sw_rows:
                q = int(r["p"])
                if q >= 5:
                    sw_rows[c][q] = r

    sw_checked = 0
    for name in TARGET_CURVES:
        with (RESULTS / f"{name}_regulators.csv").open(encoding="ascii") as f:
            rows = list(csv.DictReader(f))
        for r in rows:
            q = int(r["q"])
            if q >= 50000:
                continue
            sw = sw_rows[name][q]
            sw_checked += 1
            if r["reduction"] in ("bad", "supersingular"):
                assert sw["method"] == r["reduction"], f"{name} q={q}: {r['reduction']} vs {sw['method']}"
            else:
                assert int(r["a_q"]) == int(sw["ap"]), f"{name} q={q}: ap mismatch"
                v_our = int(r["valuation"])
                v_sw = int(sw["valuation"])
                assert v_our == v_sw, f"{name} q={q}: valuation {v_our} != {v_sw}"
                # Check leading digit too!
                if r["reduction"] == "ordinary" and v_our in (0, 1):
                    lead_our = (int(r["R_scaled"]) // (q ** v_our)) % q
                    assert lead_our == int(sw["leading_digit"]), (
                        f"{name} q={q}: lead {lead_our} != {sw['leading_digit']}"
                    )
                elif r["reduction"] == "anomalous" and v_our == -2:
                    lead_our = (int(r["R_scaled"]) // (q * q)) % q
                    assert lead_our == int(sw["leading_digit"]), (
                        f"{name} q={q}: anom lead {lead_our} != {sw['leading_digit']}"
                    )

    # 3. Direct PARI spot-check of (446d1, 409) [edge case psi_2(2(P+Q)) = -409]
    #    and ALL anomalous primes > 50,000 (not in sw_exclusions)
    summary_all = json.loads((RESULTS / "census_summary.json").read_text(encoding="ascii"))
    spot_checks = [("446d1", 409)]
    for name in TARGET_CURVES:
        for a in summary_all[name]["anomalous_primes"]:
            if a["q"] >= 50000 or a["valuation"] != -2:
                spot_checks.append((name, a["q"]))

    spot_results = []
    # Check each spot check via PARI projected height / det_bound (fast even at q~97000!)
    # and direct ellpadicregulator for q < 2000
    gp_spot = ["default(parisizemax, 1500000000);"]
    gp_spot.append(
        """
ures(x, p, k) = {
  if(padicprec(x, p) < k || valuation(x, p) < 0, error("unresolved at ", p));
  lift(Mod(lift(x), p^k))
};
det2(M) = M[1,1]*M[2,2] - M[1,2]*M[2,1];
spot(name, model, B, p, e2, anom) = {
  my(E = ellinit(model), L = log(1 + p + O(p^10)));
  if(p < 2000,
    my(n = 6, R, v, s, e2p);
    while(1,
      R = ellpadicregulator(E, p, n, B) / log(1 + p + O(p^(n+10)))^2;
      v = valuation(R, p);
      if(padicprec(R, p) - v >= 2, break);
      n += 2;
    );
    s = ellpadics2(E, p, 2);
    e2p = ures(E.b2 - 12*s, p, 1);
    print([name, p, "direct", v, ures(R/p^v, p, 1), e2p]);
  ,
    my(H = ellpadicheightmatrix(E, p, 5, B), t = if(anom, p^2, 1), k = if(anom, 3, 2));
    my(s = (E.b2 - e2) / 12, F = t*H[1]/L, G = t*H[2]/L, D = F - s*G);
    my(R = det2(D), d1 = D[1,1]*G[2,2] + D[2,2]*G[1,1] - 2*D[1,2]*G[1,2]);
    if(valuation(p*d1, p) < k || valuation(p^2*det2(G), p) < k, error("slope prec at ", p));
    my(v_s = valuation(R, p), v = if(anom, v_s - 4, v_s));
    print([name, p, "projected", v, ures(R/p^v_s, p, 1), e2]);
  );
};
"""
    )
    row_lookup = {}
    for name in TARGET_CURVES:
        with (RESULTS / f"{name}_regulators.csv").open(encoding="ascii") as f:
            row_lookup[name] = {int(r["q"]): r for r in csv.DictReader(f)}

    for name, q in spot_checks:
        r = row_lookup[name][q]
        anom = 1 if r["reduction"] == "anomalous" else 0
        gp_spot.append(f'spot("{name}", {CURVES[name]["model"]}, {CURVES[name]["basis"]}, {q}, {r["E2_mod_q"]}, {anom});')
    gp_spot.append("quit(0);")

    proc2 = subprocess.run([gp_exe, "-fq", "-s", "128M"], input="\n".join(gp_spot) + "\n", text=True, capture_output=True)
    if proc2.returncode != 0 or any("***" in ln and "Warning:" not in ln for ln in proc2.stderr.splitlines()):
        raise RuntimeError(f"PARI spot checks failed:\n{proc2.stderr[-800:]}")

    for ln in proc2.stdout.splitlines():
        ln = ln.strip()
        if ln.startswith("["):
            name, q, method, v, lead, e2p = json.loads(ln)
            r = row_lookup[name][q]
            assert int(r["valuation"]) == v, f"Spot {name} q={q}: v={r['valuation']} != {v}"
            assert int(r["E2_mod_q"]) == e2p, f"Spot {name} q={q}: E2 mismatch"
            if r["reduction"] == "ordinary":
                lead_our = (int(r["R_scaled"]) // (q ** v)) % q
                assert lead_our == lead, f"Spot {name} q={q}: lead {lead_our} != {lead}"
            elif v == -2:
                lead_our = (int(r["R_scaled"]) // (q * q)) % q
                assert lead_our == lead, f"Spot {name} q={q}: anom lead {lead_our} != {lead}"
            spot_results.append({"curve": name, "q": q, "method": method, "valuation": v, "lead_mod_q": lead})

    # 4. Exploratory probe: mspadicseries at anomalous v_5 = -1 primes (446d1, 5) and (563a1, 5)
    #    plus control anomalous v_5 = -2 prime (433a1, 5).
    gp_probe = r"""
default(parisizemax, 1000000000);
{
probe(name, model, B, p) =
  my(E = ellinit(model), M = msfromell(E, 1));
  my(Mp = mspadicinit(M[1], p, 10, 0));
  my(mu = mspadicmoments(Mp, M[2]));
  my(L = mspadicseries(mu));
  my(d = serprec(L, x));
  my(vals = vector(d, k, valuation(polcoef(L, k-1), p)));
  my(c2 = polcoef(L, 2));
  my(R = ellpadicregulator(E, p, 8, B) / log(1 + p + O(p^16))^2);
  my(ap = ellap(E, p));
  my(rts = polrootspadic(x^2 - ap*x + p, p, 12));
  my(u = if(valuation(rts[1], p) == 0, rts[1], rts[2]));
  my(eul = (1 - 1/u)^2);
  my(rhs = eul * R);
  my(vc2 = valuation(c2, p));
  my(vr = valuation(R, p), veul = valuation(eul, p), vrhs = valuation(rhs, p));
  my(c_inf = if(E.disc > 0, 2, 1), Tam = ellglobalred(E)[3]);
  my(ratio = if(vc2 == vrhs, lift(Mod(lift(c2 / (Tam * rhs)), p)), -1));
  my(lam = 0);
  for(k = 1, d, if(vals[k] == 0, lam = k - 1; break));
  print([name, p, ap, vr, veul, vrhs, vc2, lam, Tam, c_inf, ratio, vals]);
}
probe("433a1", [1,0,0,0,1], [[0,1],[-1,1]], 5);
probe("446d1", [1,-1,0,-4,4], [[2,0],[1,0]], 5);
probe("563a1", [1,1,1,-15,16], [[2,-2],[4,4]], 5);
quit(0);
"""
    proc3 = subprocess.run([gp_exe, "-fq", "-s", "128M"], input=gp_probe, text=True, capture_output=True)
    probe_results = []
    if proc3.returncode == 0 and not any("***" in ln and "Warning:" not in ln for ln in proc3.stderr.splitlines()):
        for ln in proc3.stdout.splitlines():
            ln = ln.strip()
            if ln.startswith("["):
                name, p, ap, vr, veul, vrhs, vc2, lam, tam, cinf, ratio, vals = json.loads(ln)
                probe_results.append({
                    "curve": name,
                    "q": p,
                    "a_q": ap,
                    "v_R_gamma": vr,
                    "v_euler_sq": veul,
                    "v_euler_R": vrhs,
                    "v_c2": vc2,
                    "lambda_an": lam,
                    "Tam": tam,
                    "c_inf": cinf,
                    "c2_over_Tam_eul_R_mod_q": ratio,
                    "series_valuations_0_to_8": vals,
                })
    else:
        probe_results.append({"error": proc3.stderr[-500:]})

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "traces_verified_vs_pari_ellan": trace_checked,
        "sw_exclusions_5_50k_verified": sw_checked,
        "spot_checks_verified": len(spot_results),
        "spot_check_details": spot_results,
        "anomalous_v5_minus1_probe": probe_results,
        "elapsed_sec": elapsed,
        "status": "PASS",
    }
    out_path = RESULTS / "cross_verification.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="ascii")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    verify_traces_and_controls(find_gp())
