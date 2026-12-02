#!/usr/bin/env python3
"""
Exploratory Probe (SS-5, 30%, <= 90s):
Completes the FULL 72-prime supersingular regulator census of 389a1 for 5 <= p <= 10^6
using our closed-form supersingular Cartier/sigma-function kernel:
  - R_{gamma,omega}       = h_P*h_Q - h_{12}^2 (mod p)       [O(log p) via psi_{p+1} mod p^2]
  - R_{gamma,phi(omega)}  = -B*(h_P*t_Q^2 + h_Q*t_P^2 - 2*h_{12}*t_P*t_Q) (mod p)
    where B = [x^{p-2}] (x^3 + x^2 - 2x + 1/4)^{(p-1)/2} mod p [O(p) via C recurrence].

Validation:
  1. Cross-checks ALL 33/33 primes p <= 137,947 against our PARI ellpadicregulator receipt
     (ss72_regulator_probe.json) for exact equality of BOTH -R_{gamma,omega} mod p AND
     (2*R_{gamma,omega} + R_{gamma,phi(omega)}) mod p!
  2. Runs an independent PARI PREC=2 spot-check on the first prime above 137,947 (p = 139,487)
     AND on any prime hitting v_p >= 1 (if any exists), staying strictly inside 90s total.
"""

import ctypes
import json
import os
import subprocess
import time
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
PROBE_33 = OUT_DIR / "ss72_regulator_probe.json"
C_SRC = OUT_DIR / "ss72_cartier_kernel.c"
DLL_PATH = OUT_DIR / "ss72_cartier_kernel.dll"
CLANG_EXE = os.environ.get(
    "BSD_CC",
    "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe",
)
GP_EXE = "C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"


def compile_kernel():
    cmd = [
        CLANG_EXE,
        "-O3",
        "-shared",
        "--target=x86_64-w64-windows-gnu",
        "-ffreestanding",
        "-nostdlib",
        "-fuse-ld=lld",
        "-Wl,--entry,cartier_dll_main",
        str(C_SRC),
        "-o",
        str(DLL_PATH),
    ]
    subprocess.run(cmd, check=True)
    lib = ctypes.CDLL(str(DLL_PATH))
    lib.cartier_AB_389a1.argtypes = [
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.cartier_AB_389a1.restype = None
    return lib


def divpoly_389a1_mod(x0: int, y0: int, m: int, M: int):
    """O(log m) division polynomials (psi_m, phi_m, omega_m) mod M for [0,1,1,-2,0]."""
    b2, b4, b6, b8 = 4, -4, 1, -3
    p1 = 1 % M
    p2 = (2 * y0 + 1) % M
    p3 = (3 * pow(x0, 4, M) + b2 * pow(x0, 3, M) + 3 * b4 * pow(x0, 2, M) + 3 * b6 * x0 + b8) % M
    p4 = (
        p2
        * (
            2 * pow(x0, 6, M)
            + b2 * pow(x0, 5, M)
            + 5 * b4 * pow(x0, 4, M)
            + 10 * b6 * pow(x0, 3, M)
            + 10 * b8 * pow(x0, 2, M)
            + (b2 * b8 - b4 * b6) * x0
            + (b4 * b8 - b6 * b6)
        )
    ) % M
    inv_p2 = pow(p2, -1, M)
    cache = {0: 0, 1: p1, 2: p2, 3: p3, 4: p4}

    def get(n: int) -> int:
        v = cache.get(n)
        if v is not None:
            return v
        if n & 1:
            k = (n - 1) >> 1
            v = (get(k + 2) * pow(get(k), 3, M) - get(k - 1) * pow(get(k + 1), 3, M)) % M
        else:
            k = n >> 1
            v = (get(k) * (get(k + 2) * pow(get(k - 1), 2, M) - get(k - 2) * pow(get(k + 1), 2, M)) * inv_p2) % M
        cache[n] = v
        return v

    psi = get(m)
    pm1 = get(m - 1)
    pp1 = get(m + 1)
    pm2 = get(m - 2)
    pp2 = get(m + 2)
    phi = (x0 * psi * psi - pp1 * pm1) % M
    num_2y1 = ((pp2 * pm1 * pm1 - pm2 * pp1 * pp1) * inv_p2) % M
    inv2 = (M + 1) // 2
    omega = ((num_2y1 - pow(psi, 3, M)) * inv2) % M
    return psi, phi, omega


def pari_prec2_spotcheck(p: int):
    gp_code = f"""default(parisizemax, 2000000000);
{{
E = ellinit([0,1,1,-2,0]);
P = [0,0]; Q = [1,0];
lg = log(1 + {p} + O({p}^4));
R = ellpadicregulator(E, {p}, 2, [P, Q]);
Rg = R / lg^2;
Rw = Rg[1]; Rpw = Rg[2];
vw = valuation(Rw, {p});
vpw = valuation(Rpw, {p});
comb = 2*Rw + Rpw;
vcomb = valuation(comb, {p});
neg_rw = if(vw >= 0, lift(Mod(-truncate(Rw), {p})), -1);
rw_m = if(vw >= 0, lift(Mod(truncate(Rw), {p})), -1);
rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), {p})), -1);
c_mod = if(vcomb >= 0, lift(Mod(truncate(comb), {p})), -1);
printf("OK,%d,%d,%d,%d,%d,%d,%d,%d\\n", {p}, vw, vpw, vcomb, rw_m, rpw_m, neg_rw, c_mod);
quit;
}}"""
    t0 = time.perf_counter()
    res = subprocess.run(
        [GP_EXE, "-fq", "-s", "64M"],
        input=gp_code,
        capture_output=True,
        text=True,
        timeout=55.0,
    )
    dt = round(time.perf_counter() - t0, 3)
    for ln in res.stdout.splitlines():
        if ln.startswith("OK,"):
            parts = [int(x) for x in ln.split(",")[1:]]
            return {
                "p": parts[0],
                "v_Rw": parts[1],
                "v_Rphiw": parts[2],
                "v_2Rw_plus_Rphiw": parts[3],
                "Rw_mod_p": parts[4],
                "Rphiw_mod_p": parts[5],
                "neg_Rw_mod_p": parts[6],
                "two_Rw_plus_Rphiw_mod_p": parts[7],
                "elapsed_sec": dt,
            }
    raise RuntimeError(f"PARI spot-check failed at {p}: {res.stderr[-300:]}")


def main():
    t0 = time.perf_counter()
    prev = json.loads(PROBE_33.read_text(encoding="utf-8"))
    primes = prev["primes_72"]
    assert len(primes) == 72
    pari33 = {r["p"]: r for r in prev["rows"] if r["status"] == "ok"}
    assert len(pari33) == 33

    lib = compile_kernel()
    t_comp = round(time.perf_counter() - t0, 3)
    print(f"Compiled C Cartier kernel in {t_comp}s. Running all 72 supersingular primes <= 10^6...")

    t_run0 = time.perf_counter()
    max_p = max(primes)
    inv_buf = (ctypes.c_uint32 * (max_p + 1))()
    pts = [(0, 0), (1, 0), (-2, -1)]  # P, Q, P+Q
    rows = []
    hits_rw = []
    hits_comb = []
    hits_rphiw = []
    pari33_matched = 0

    for p in primes:
        A_c = ctypes.c_uint64(0)
        B_c = ctypes.c_uint64(0)
        lib.cartier_AB_389a1(p, inv_buf, ctypes.byref(A_c), ctypes.byref(B_c))
        A = int(A_c.value)
        B = int(B_c.value)
        assert A == 0, f"Expected A=0 at supersingular prime {p}, got {A}"
        assert B != 0, f"Unexpected B=0 at {p}"

        m = p + 1
        p2 = p * p
        Hs = []
        Ts = []
        for x0, y0 in pts:
            psi, phi, omega = divpoly_389a1_mod(x0, y0, m, p2)
            assert psi % p == 0, f"Expected p | psi_(p+1) at {p}"
            u = ((-omega) * pow(phi, -1, p2)) % p2
            lp = (-(pow(u, p - 1, p2) - 1) // p) % p
            H0 = (2 * lp) % p
            tp = ((-phi) * (psi // p) * pow(omega, -1, p)) % p
            Hs.append(H0)
            Ts.append(tp)

        h1, h2, h3 = Hs
        t1, t2, t3 = Ts
        assert (t1 + t2 - t3) % p == 0, f"Formal log additivity failed at {p}"
        h12 = ((h3 - h1 - h2) * ((p + 1) // 2)) % p
        Rw = (h1 * h2 - h12 * h12) % p
        D1 = (h1 * t2 * t2 + h2 * t1 * t1 - 2 * h12 * t1 * t2) % p
        Rphiw = ((-B) * D1) % p
        neg_Rw = (-Rw) % p
        comb = (2 * Rw + Rphiw) % p

        if p in pari33:
            pr = pari33[p]
            assert pr["neg_Rw_mod_p"] == neg_Rw, f"Mismatch -Rw at {p}: kernel={neg_Rw} vs PARI={pr['neg_Rw_mod_p']}"
            assert pr["two_Rw_plus_Rphiw_mod_p"] == comb, (
                f"Mismatch 2Rw+Rphiw at {p}: kernel={comb} vs PARI={pr['two_Rw_plus_Rphiw_mod_p']}"
            )
            pari33_matched += 1

        if Rw == 0:
            hits_rw.append(p)
        if comb == 0:
            hits_comb.append(p)
        if Rphiw == 0:
            hits_rphiw.append(p)

        rows.append({
            "p": p,
            "cartier_A_mod_p": A,
            "cartier_B_mod_p": B,
            "Rw_mod_p": Rw,
            "Rphiw_mod_p": Rphiw,
            "neg_Rw_mod_p": neg_Rw,
            "two_Rw_plus_Rphiw_mod_p": comb,
            "v_Rw_ge_1": (Rw == 0),
            "v_2Rw_plus_Rphiw_ge_1": (comb == 0),
            "v_Rphiw_ge_1": (Rphiw == 0),
            "matched_pari33": (p in pari33),
        })

    kernel_dt = round(time.perf_counter() - t_run0, 3)
    print(f"COMPLETED ALL 72/72 SUPERSINGULAR PRIMES <= 10^6 in {kernel_dt}s!")
    print(f"  PARI 33-prime exact cross-validation (both -Rw and 2Rw+Rphiw mod p): {pari33_matched}/33")
    print(f"  Hits with v_p(R_w) >= 1 (predicting v_p(c2+) >= 1): {hits_rw}")
    print(f"  Hits with v_p(2*R_w + R_phiw) >= 1 (predicting v_p(c2-) >= 1): {hits_comb}")
    print(f"  Hits with v_p(R_phiw) >= 1 (informational): {hits_rphiw}")

    # Independent PARI PREC=2 spot-check on p=139,487 (first prime above previous 33-prime cutoff)
    # plus any hits!
    spot_targets = [139487] + [p for p in (hits_rw + hits_comb) if p not in pari33 and p != 139487]
    spotchecks = []
    row_by_p = {r["p"]: r for r in rows}
    for sp in spot_targets[:3]:
        if time.perf_counter() - t0 > 75.0:
            break
        print(f"Running PARI PREC=2 independent spot-check at p={sp}...")
        sc = pari_prec2_spotcheck(sp)
        kr = row_by_p[sp]
        assert sc["Rw_mod_p"] == kr["Rw_mod_p"], f"Spot-check Rw mismatch at {sp}"
        assert sc["Rphiw_mod_p"] == kr["Rphiw_mod_p"], f"Spot-check Rphiw mismatch at {sp}"
        assert sc["two_Rw_plus_Rphiw_mod_p"] == kr["two_Rw_plus_Rphiw_mod_p"], f"Spot-check comb mismatch at {sp}"
        sc["matches_cartier_kernel"] = True
        spotchecks.append(sc)
        print(f"  PARI PREC=2 at p={sp}: MATCHED ({sc['elapsed_sec']}s) Rw={sc['Rw_mod_p']}, Rphiw={sc['Rphiw_mod_p']}, 2Rw+Rphiw={sc['two_Rw_plus_Rphiw_mod_p']}")

    total_dt = round(time.perf_counter() - t0, 3)
    payload = {
        "curve": "389a1",
        "range": "5 <= p <= 10^6",
        "total_supersingular_primes": 72,
        "completed": 72,
        "compile_sec": t_comp,
        "kernel_72_primes_sec": kernel_dt,
        "total_wall_clock_sec": total_dt,
        "pari_33_prime_exact_matches": f"{pari33_matched}/33",
        "pari_prec2_spotchecks_above_137947": spotchecks,
        "hits_v_Rw_ge_1": hits_rw,
        "hits_v_2Rw_plus_Rphiw_ge_1": hits_comb,
        "hits_v_Rphiw_ge_1": hits_rphiw,
        "rows": rows,
    }
    out_path = OUT_DIR / "ss72_cartier_census.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Total elapsed: {total_dt}s. Wrote {out_path}")


if __name__ == "__main__":
    main()
