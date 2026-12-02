#!/usr/bin/env python3
"""
Step 1 of Task SS-8b:
Verify all 18 Cremona rank-two optimal curves (N <= 1000) in PARI/GP and
enumerate EVERY good supersingular pair (A, p) for 5 <= p < 50,000.
Also counts good ordinary and bad primes to cross-check Section 6.2 (91,918 good ordinary pairs).
"""

import json
import os
import subprocess
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CURVES_JSON = ROOT / "verified_data" / "sw_exclusions" / "curves.json"
OUT_DIR = Path(__file__).resolve().parent
GP_EXE = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"


def parse_pt(pt):
    return [str(Fraction(x)) for x in pt]


def main():
    t0 = time.perf_counter()
    curves = json.loads(CURVES_JSON.read_text(encoding="utf-8"))
    assert len(curves) == 18, f"Expected 18 curves, got {len(curves)}"

    # Build GP script to check all 18 curves and enumerate all primes 5 <= p < 50000
    lines = [
        "default(realprecision, 28);",
        "default(parisizemax, 512000000);",
        "P50K = primes([5, 49999]);",
        "print(\"NPRIMES_5_50K=\", #P50K);",
    ]
    for name, info in curves.items():
        m = info["model"]
        P = parse_pt(info["basis"][0])
        Q = parse_pt(info["basis"][1])
        lines.append(
            f"""{{
my(E = ellinit([{m[0]},{m[1]},{m[2]},{m[3]},{m[4]}]));
my(gr = ellglobalred(E));
my(N = gr[1], Tam = gr[3], disc = E.disc);
my(c_inf = if(disc > 0, 2, 1));
my(tors = elltors(E)[1]);
my(n_iso = #ellisomat(E)[1]);
my(P = [{P[0]}, {P[1]}], Q = [{Q[0]}, {Q[1]}]);
my(PQ = elladd(E, P, Q));
my(reg = matdet(ellheightmatrix(E, [P, Q])));
my(sha_an = (ellL1(E, 2)/2) / (ellbsd(E) * reg));
/* Compute local Tamagawa exponent (lcm of c_l) and check bad primes */
my(bad_f = factor(N)[,1]~);
my(tam_list = vector(#bad_f, i, elllocalred(E, bad_f[i])[4]));
my(tam_exp = lcm(tam_list));
my(ss = List(), n_bad = 0, n_ord = 0);
for(i = 1, #P50K,
  my(p = P50K[i]);
  if(N % p == 0,
    n_bad++;
  ,
    my(ap = ellap(E, p));
    if(ap % p == 0, listput(ss, p), n_ord++);
  );
);
/* Also check p=2 and p=3 status to reconcile exact count with 91,918 */
my(ord2 = if(N % 2 != 0 && ellap(E, 2) % 2 != 0, 1, 0));
my(ord3 = if(N % 3 != 0 && ellap(E, 3) % 3 != 0, 1, 0));
my(ss2  = if(N % 2 != 0 && ellap(E, 2) % 2 == 0, 1, 0));
my(ss3  = if(N % 3 != 0 && ellap(E, 3) % 3 == 0, 1, 0));
print("CURVE|", "{name}", "|N=", N, "|Tam=", Tam, "|tam_exp=", tam_exp,
      "|c_inf=", c_inf, "|tors=", tors, "|n_iso=", n_iso,
      "|sha_an=", precision(sha_an, 10),
      "|PQ=", PQ, "|n_bad=", n_bad, "|n_ord=", n_ord,
      "|ord2=", ord2, "|ord3=", ord3, "|ss2=", ss2, "|ss3=", ss3,
      "|n_ss=", #ss, "|ss=", Vec(ss));
}}"""
        )
    lines.append("quit;")
    gp_path = OUT_DIR / "enumerate_ss_pairs.gp"
    gp_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    res = subprocess.run(
        [GP_EXE, "-fq", "-s", "128M", str(gp_path)],
        capture_output=True,
        text=True,
        timeout=90,
    )
    elapsed = round(time.perf_counter() - t0, 3)
    if res.returncode != 0:
        raise RuntimeError(f"GP failed: {res.stderr}")

    out_curves = {}
    tot_ss_5 = 0
    tot_ord_all = 0
    tot_ord_5 = 0
    tot_bad_5 = 0
    tot_ss2 = 0
    tot_ss3 = 0
    n_primes_5_50k = 0
    for ln in res.stdout.splitlines():
        if ln.startswith("NPRIMES_5_50K="):
            n_primes_5_50k = int(ln.split("=")[1])
        elif ln.startswith("CURVE|"):
            parts = ln.split("|")
            name = parts[1]
            kv = dict(p.split("=", 1) for p in parts[2:])
            ss_list = json.loads(kv["ss"])
            tot_ss_5 += int(kv["n_ss"])
            tot_ord_5 += int(kv["n_ord"])
            tot_bad_5 += int(kv["n_bad"])
            tot_ord_all += int(kv["n_ord"]) + int(kv["ord2"]) + int(kv["ord3"])
            tot_ss2 += int(kv["ss2"])
            tot_ss3 += int(kv["ss3"])
            out_curves[name] = {
                "conductor": int(kv["N"]),
                "model": curves[name]["model"],
                "basis": curves[name]["basis"],
                "P_plus_Q_raw": kv["PQ"],
                "Tam": int(kv["Tam"]),
                "tam_exp": int(kv["tam_exp"]),
                "c_inf": int(kv["c_inf"]),
                "tors": int(kv["tors"]),
                "n_iso": int(kv["n_iso"]),
                "sha_an": float(kv["sha_an"]),
                "n_bad_5_50k": int(kv["n_bad"]),
                "n_ord_5_50k": int(kv["n_ord"]),
                "ord2": int(kv["ord2"]),
                "ord3": int(kv["ord3"]),
                "ss2": int(kv["ss2"]),
                "ss3": int(kv["ss3"]),
                "n_ss_5_50k": int(kv["n_ss"]),
                "ss_primes_5_50k": ss_list,
            }

    payload = {
        "range": "5 <= p < 50,000",
        "num_curves": len(out_curves),
        "num_primes_5_50k": n_primes_5_50k,
        "total_good_ss_pairs_5_50k": tot_ss_5,
        "total_good_ord_pairs_5_50k": tot_ord_5,
        "total_good_ord_pairs_2_50k": tot_ord_all,
        "total_good_ss_p2": tot_ss2,
        "total_good_ss_p3": tot_ss3,
        "total_bad_pairs_5_50k": tot_bad_5,
        "elapsed_sec": elapsed,
        "curves": out_curves,
    }
    out_path = OUT_DIR / "ss_pairs_N1000.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(f"Enumerated 18 curves in {elapsed}s:")
    print(f"  Primes in [5, 50000): {n_primes_5_50k} (18 * {n_primes_5_50k} = {18 * n_primes_5_50k})")
    print(f"  Good supersingular pairs (5 <= p < 50,000): {tot_ss_5}")
    print(f"  Good supersingular at p=2: {tot_ss2}, at p=3: {tot_ss3}")
    print(f"  Good ordinary pairs (5 <= p < 50,000): {tot_ord_5}")
    print(f"  Good ordinary pairs (2 <= p < 50,000): {tot_ord_all} (paper Sec 6.2 reports 91,918!)")
    print(f"  Bad pairs (5 <= p < 50,000): {tot_bad_5}")
    for name, c in out_curves.items():
        print(
            f"  {name:6s}: N={c['conductor']:3d}, c_inf={c['c_inf']}, Tam={c['Tam']:2d} (exp={c['tam_exp']}), "
            f"tors={c['tors']}, sha_an={c['sha_an']:.6f}, #ss={c['n_ss_5_50k']:2d}, "
            f"max_ss={c['ss_primes_5_50k'][-1] if c['ss_primes_5_50k'] else None}"
        )


if __name__ == "__main__":
    main()
