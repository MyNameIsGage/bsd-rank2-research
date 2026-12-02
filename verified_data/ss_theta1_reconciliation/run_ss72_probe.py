#!/usr/bin/env python3
"""
Exploratory Probe (30%, strictly <= 90s wall-clock budget):
Falsifiable hypothesis:
  Among all 72 good supersingular primes 5 <= p <= 10^6 of 389a1, does any prime
  have v_p(R_{gamma,omega}) >= 1 or v_p(2*R_{gamma,omega} + R_{gamma,phi(omega)}) >= 1
  (a supersingular analogue of p = 16,231)?

Uses PARI/GP 2.19.1 (gp.exe) across parallel workers with an explicit per-prime
stack cap (-s 512M) and a strict total wall-clock budget of 82 seconds so the
entire probe always finishes under 90 seconds. Logs every completed prime, every
PARI stack overflow, and every prime skipped due to the runtime budget honestly.
"""

import concurrent.futures
import json
import subprocess
import time
from pathlib import Path

GP_EXE = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
OUT_DIR = Path(__file__).resolve().parent
BUDGET_SEC = 80.0
WORKERS = 8
STACK_OPT = "64M"
STACK_MAX = 2000000000  # 2 GB per worker dynamic ceiling (parisizemax)
PREC = 3  # Gives R_p to O(p^3), hence R_gamma = R_p/log(1+p)^2 to O(p), sufficient to test v_p >= 1!


def list_72_supersingular_primes():
    gp_code = r"""{
E = ellinit([0,1,1,-2,0]);
ss = List();
forprime(p = 5, 1000000,
  if(p != 389,
    ap = ellap(E, p);
    if(ap % p == 0, listput(ss, p));
  );
);
print(Vec(ss));
quit;
}"""
    t0 = time.perf_counter()
    res = subprocess.run(
        [GP_EXE, "-fq", "-s", "128M"],
        input=gp_code,
        capture_output=True,
        text=True,
        check=True,
    )
    dt = time.perf_counter() - t0
    line = res.stdout.strip().splitlines()[-1].strip()
    primes = [int(x.strip()) for x in line.strip("[]").split(",") if x.strip()]
    return primes, dt


def run_one_prime(p: int, deadline: float):
    rem = deadline - time.perf_counter()
    if rem <= 1.5:
        return {"p": p, "status": "skipped_budget"}
    gp_code = f"""default(parisizemax, {STACK_MAX});
{{
E = ellinit([0,1,1,-2,0]);
P = [0,0]; Q = [1,0];
lg = log(1 + {p} + O({p}^{PREC+1}));
R = ellpadicregulator(E, {p}, {PREC}, [P, Q]);
Rg = R / lg^2;
Rw = Rg[1];
Rpw = Rg[2];
vw = valuation(Rw, {p});
vpw = valuation(Rpw, {p});
comb = 2*Rw + Rpw;
vcomb = valuation(comb, {p});
neg_rw = if(vw >= 0, lift(Mod(-truncate(Rw), {p})), -1);
c_mod = if(vcomb >= 0, lift(Mod(truncate(comb), {p})), -1);
printf("OK,%d,%d,%d,%d,%d,%d\\n", {p}, vw, vpw, vcomb, neg_rw, c_mod);
quit;
}}"""
    t0 = time.perf_counter()
    try:
        res = subprocess.run(
            [GP_EXE, "-fq", "-s", STACK_OPT],
            input=gp_code,
            capture_output=True,
            text=True,
            timeout=max(1.0, rem),
        )
        dt = round(time.perf_counter() - t0, 3)
        out = res.stdout.strip()
        err = res.stderr.strip()
        for line in out.splitlines():
            if line.startswith("OK,"):
                parts = line.split(",")
                return {
                    "p": int(parts[1]),
                    "status": "ok",
                    "v_Rw": int(parts[2]),
                    "v_Rphiw": int(parts[3]),
                    "v_2Rw_plus_Rphiw": int(parts[4]),
                    "neg_Rw_mod_p": int(parts[5]),
                    "two_Rw_plus_Rphiw_mod_p": int(parts[6]),
                    "elapsed_sec": dt,
                }
        # Otherwise check stack overflow or error
        combined_err = (err + "\n" + out).lower()
        reason = "stack_overflow" if ("overflows" in combined_err or "parisizemax" in combined_err) else "gp_error"
        return {
            "p": p,
            "status": reason,
            "elapsed_sec": dt,
            "stderr_tail": (err or out)[-300:],
        }
    except subprocess.TimeoutExpired:
        dt = round(time.perf_counter() - t0, 3)
        return {"p": p, "status": "timeout_budget", "elapsed_sec": dt}


def main():
    t_start = time.perf_counter()
    deadline = t_start + BUDGET_SEC
    primes, enum_dt = list_72_supersingular_primes()
    print(f"Enumerated {len(primes)} good supersingular primes in [5, 10^6] in {enum_dt:.2f}s")
    assert len(primes) == 72, f"Expected 72 supersingular primes, got {len(primes)}"

    results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as ex:
        fut_to_p = {ex.submit(run_one_prime, p, deadline): p for p in primes}
        for fut in concurrent.futures.as_completed(fut_to_p):
            r = fut.result()
            results[r["p"]] = r

    ordered = [results[p] for p in primes]
    ok_rows = [r for r in ordered if r["status"] == "ok"]
    stack_rows = [r for r in ordered if r["status"] == "stack_overflow"]
    timeout_rows = [r for r in ordered if r["status"] in ("timeout_budget", "skipped_budget")]
    other_rows = [r for r in ordered if r["status"] == "gp_error"]

    pos_rw = [r for r in ok_rows if r["v_Rw"] >= 1]
    pos_comb = [r for r in ok_rows if r["v_2Rw_plus_Rphiw"] >= 1]
    neg_val = [r for r in ok_rows if r["v_Rw"] < 0 or r["v_Rphiw"] < 0]

    total_dt = round(time.perf_counter() - t_start, 2)
    payload = {
        "curve": "389a1",
        "range": "5 <= p <= 10^6",
        "total_supersingular_primes": len(primes),
        "primes_72": primes,
        "gp_precision": PREC,
        "gp_stack": STACK_OPT,
        "workers": WORKERS,
        "wall_clock_sec": total_dt,
        "counts": {
            "completed_ok": len(ok_rows),
            "stack_overflow": len(stack_rows),
            "timeout_or_budget": len(timeout_rows),
            "gp_error": len(other_rows),
        },
        "hits_v_Rw_ge_1": pos_rw,
        "hits_v_2Rw_plus_Rphiw_ge_1": pos_comb,
        "negative_valuations": neg_val,
        "max_p_completed": max((r["p"] for r in ok_rows), default=None),
        "rows": ordered,
    }

    out_path = OUT_DIR / "ss72_regulator_probe.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Done in {total_dt}s: completed={len(ok_rows)}/72, stack_overflow={len(stack_rows)}, "
          f"timeout/budget={len(timeout_rows)}, gp_error={len(other_rows)}")
    print(f"  max_p_completed = {payload['max_p_completed']}")
    print(f"  v(R_w) >= 1 hits: {[r['p'] for r in pos_rw]}")
    print(f"  v(2R_w + R_phiw) >= 1 hits: {[r['p'] for r in pos_comb]}")
    if stack_rows:
        print(f"  stack_overflow primes (first 10): {[r['p'] for r in stack_rows[:10]]}")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
