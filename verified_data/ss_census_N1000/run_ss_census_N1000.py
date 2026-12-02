#!/usr/bin/env python3
"""
Task SS-8b: Complete 18-Curve Supersingular Regulator Census (N <= 1000, 5 <= p < 50,000).

Computes R_{gamma, omega} mod p, R_{gamma, phi(omega)} mod p, and
2*R_{gamma, omega} + R_{gamma, phi(omega)} mod p for ALL 434 good supersingular
pairs (A, p) across the 18 Cremona rank-two optimal curves of conductor N <= 1000,
using:
  - General Weierstrass division-polynomial doubling mod p^2 for O(log p) heights
    (working on k*P, k*Q, k*(P+Q) with k = lcm(c_l) in {1,2,3,4} so all points lie
    in E^0(Q_l) at every bad prime l, and using Y = y + (a1*x + a3)/2 so a1'=a3'=0).
  - General freestanding C Cartier recurrence (ss_cartier_general.c) for B = [X^(p-2)] g(X)^((p-1)/2) mod p.
  - Exact PARI ellpadicregulator cross-validation on >= 2 pairs per curve (36+ spot-checks,
    including largest p on 389a1, c_inf=1, Tam>1) PLUS 100% of any hits where
    v_p(R_{gamma,omega}) >= 1, v_p(R_{gamma,phi(omega)}) >= 1, or v_p(2R_w + R_phiw) >= 1.
"""

import ctypes
import json
import math
import os
import subprocess
import time
from fractions import Fraction
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent
PAIRS_JSON = OUT_DIR / "ss_pairs_N1000.json"
C_SRC = OUT_DIR / "ss_cartier_general.c"
DLL_PATH = OUT_DIR / "ss_cartier_general.dll"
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
    lib.cartier_AB_general.argtypes = [
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
    ]
    lib.cartier_AB_general.restype = None
    return lib


def ell_add_Q(model, P, Q):
    """Exact affine group law on y^2 + a1*xy + a3*y = x^3 + a2*x^2 + a4*x + a6 over Q."""
    if P is None:
        return Q
    if Q is None:
        return P
    a1, a2, a3, a4, a6 = [Fraction(c) for c in model]
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if y1 + y2 + a1 * x1 + a3 == 0:
            return None
        lam = (3 * x1 * x1 + 2 * a2 * x1 + a4 - a1 * y1) / (2 * y1 + a1 * x1 + a3)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = lam * lam + a1 * lam - a2 - x1 - x2
    y3 = -(lam + a1) * x3 - (y1 - lam * x1) - a3
    return (x3, y3)


def ell_mul_Q(model, n, P):
    res = None
    cur = P
    k = n
    while k > 0:
        if k & 1:
            res = ell_add_Q(model, res, cur)
        cur = ell_add_Q(model, cur, cur)
        k >>= 1
    return res


def point_denom_d0(pt):
    """For U = (A0/d0^2, B0/d0^3) in lowest terms, return integer d0 >= 1."""
    x, y = pt
    dx = x.denominator
    dy = y.denominator
    d0 = math.isqrt(dx)
    assert d0 * d0 == dx and d0 * d0 * d0 == dy, f"Non-standard point denominator: {pt}"
    return d0


def frac_mod(f: Fraction, M: int) -> int:
    return (f.numerator * pow(f.denominator, -1, M)) % M


def divpoly_general_mod(model, x0: int, y0: int, m: int, M: int):
    """
    O(log m) division polynomials (psi_m, phi_m, Ynum_m) mod M for general Weierstrass
    model [a1, a2, a3, a4, a6], where:
      x(mU) = phi_m / psi_m^2,
      2*y(mU) + a1*x(mU) + a3 = 2 * Ynum_m / psi_m^3.
    Requires gcd(2*y0 + a1*x0 + a3, M) == 1.
    """
    a1, a2, a3, a4, a6 = model
    b2 = (a1 * a1 + 4 * a2) % M
    b4 = (2 * a4 + a1 * a3) % M
    b6 = (a3 * a3 + 4 * a6) % M
    b8 = (a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4) % M

    p1 = 1 % M
    p2 = (2 * y0 + a1 * x0 + a3) % M
    p3 = (
        3 * pow(x0, 4, M)
        + b2 * pow(x0, 3, M)
        + 3 * b4 * pow(x0, 2, M)
        + 3 * b6 * x0
        + b8
    ) % M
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
            v = (
                get(k)
                * (get(k + 2) * pow(get(k - 1), 2, M) - get(k - 2) * pow(get(k + 1), 2, M))
                * inv_p2
            ) % M
        cache[n] = v
        return v

    psi = get(m)
    pm1 = get(m - 1)
    pp1 = get(m + 1)
    pm2 = get(m - 2)
    pp2 = get(m + 2)
    phi = (x0 * psi * psi - pp1 * pm1) % M
    num_2Y = ((pp2 * pm1 * pm1 - pm2 * pp1 * pp1) * inv_p2) % M
    inv2 = (M + 1) // 2
    Ynum = (num_2Y * inv2) % M
    return psi, phi, Ynum


def compute_ht_mod_p(model, pt_Q, p: int):
    """
    Compute (H_U mod p, t_U mod p) for U in E^0(Q) at a good supersingular prime p >= 5 (m = p+1),
    where:
      H_U = (2 / (m^2 * log_p(1+p))) * log_p(d_m / sigma_p(t_short(mU))) mod p,
      t_U = (t_short(mU) / p) mod p  (in the completed-square parameter t_short = -X/Y = -2x/(2y+a1x+a3)).
    Handles both the generic case (p nmid d0 and p nmid psi2) AND the rare edge cases
    (p | d0 -> U already in formal group; p | psi2 -> 2U in formal group).
    """
    a1, a2, a3, a4, a6 = model
    p2 = p * p
    d0 = point_denom_d0(pt_Q)

    # Edge case 1: p | d0 (U is ALREADY in E_hat(p Z_p)!)
    if d0 % p == 0:
        # Write x = A0/d0^2, y = B0/d0^3; then 2*Y = (2*B0 + a1*A0*d0 + a3*d0^3)/d0^3
        # t_short(U) = -2*x / (2*y + a1*x + a3) = -2*A0*d0 / (2*B0 + a1*A0*d0 + a3*d0^3)
        # Note: since U is already in formal group, we use m=1 directly!
        A0 = pt_Q[0].numerator
        B0 = pt_Q[1].numerator
        num_2Y = 2 * B0 + a1 * A0 * d0 + a3 * (d0 ** 3)
        # Since d0 = p^v * d_unit (v >= 1), d0 / (-t_short(U)) = num_2Y / (2 * A0)
        # Wait: t_short(U) = -2*A0*d0 / num_2Y => -d0 / t_short(U) = num_2Y / (2*A0) (a p-adic unit!)
        # Wait: check sign & factor of m^2! Here m=1, and m=p+1 === 1 (mod p), so 1/m^2 === 1 (mod p)!
        # And t_short((p+1)U) / p === ((p+1) * t_short(U)) / p === t_short(U) / p (mod p)!
        u = (num_2Y * pow(2 * A0, -1, p2)) % p2
        lp = (-(pow(u, p - 1, p2) - 1) // p) % p
        H0 = (2 * lp) % p
        tp = ((-2 * A0 * (d0 // p)) * pow(num_2Y, -1, p)) % p
        return H0, tp, "edge_p_div_d0"

    x0 = frac_mod(pt_Q[0], p2)
    y0 = frac_mod(pt_Q[1], p2)
    psi2_mod_p = (2 * y0 + a1 * x0 + a3) % p

    # Edge case 2: p | psi2 (U is a 2-torsion point mod p, so 2*U is in E_hat(p Z_p)!)
    if psi2_mod_p == 0:
        pt2 = ell_mul_Q(model, 2, pt_Q)
        h2, t2, _ = compute_ht_mod_p(model, pt2, p)
        # H(2U) = 4 H(U), t(2U) = 2 t(U) (mod p)
        inv2 = (p + 1) // 2
        inv4 = (inv2 * inv2) % p
        return (h2 * inv4) % p, (t2 * inv2) % p, "edge_p_div_psi2"

    # Generic case: p nmid d0 and p nmid psi2
    m = p + 1
    psi, phi, Ynum = divpoly_general_mod(model, x0, y0, m, p2)
    assert psi % p == 0, f"Expected p | psi_(p+1) at p={p}, got {psi % p}"
    # u = -d_m / t_short(mU) = d0^(m^2) * (-Ynum / phi), and d0^(m^2) === d0^(2p+1) (mod p^2)
    # Wait: (d0^(m^2))^(p-1) === d0^(p-1) (mod p^2) since m^2 = p^2 + 2p + 1!
    u = ((d0 % p2) * (-Ynum) * pow(phi, -1, p2)) % p2
    lp = (-(pow(u, p - 1, p2) - 1) // p) % p
    H0 = (2 * lp) % p
    # t_short(mU) = -phi * psi / Ynum, so t_U = (t_short(mU) / p) mod p
    tp = ((-phi) * (psi // p) * pow(Ynum, -1, p)) % p
    return H0, tp, "generic"


def run_pari_crosschecks(targets):
    """
    Batch PARI ellpadicregulator cross-checks for list of
    (name, model, P_str, Q_str, p) tuples.
    """
    lines = ["default(parisizemax, 1500000000);"]
    for name, model, P_s, Q_s, p in targets:
        m = model
        lines.append(
            f"""{{
my(E = ellinit([{m[0]},{m[1]},{m[2]},{m[3]},{m[4]}]));
my(P = [{P_s[0]}, {P_s[1]}], Q = [{Q_s[0]}, {Q_s[1]}]);
my(lg = log(1 + {p} + O({p}^5)));
my(R = ellpadicregulator(E, {p}, 3, [P, Q]) / lg^2);
my(Rw = R[1], Rpw = R[2], comb = 2*Rw + Rpw);
my(vw = valuation(Rw, {p}), vpw = valuation(Rpw, {p}), vc = valuation(comb, {p}));
my(rw_m = if(vw >= 0, lift(Mod(truncate(Rw), {p})), -1));
my(rpw_m = if(vpw >= 0, lift(Mod(truncate(Rpw), {p})), -1));
my(c_m = if(vc >= 0, lift(Mod(truncate(comb), {p})), -1));
print("PARI|", "{name}", "|", {p}, "|", vw, "|", vpw, "|", vc, "|", rw_m, "|", rpw_m, "|", c_m);
}}"""
        )
    lines.append("quit;")
    gp_path = OUT_DIR / "pari_crosschecks.gp"
    gp_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    t0 = time.perf_counter()
    res = subprocess.run(
        [GP_EXE, "-fq", "-s", "128M", str(gp_path)],
        capture_output=True,
        text=True,
        timeout=180,
    )
    dt = round(time.perf_counter() - t0, 3)
    if res.returncode != 0 or any(
        ln.strip().startswith("***") and "Warning:" not in ln for ln in res.stderr.splitlines()
    ):
        raise RuntimeError(f"PARI cross-check error: {res.stderr[-500:]}")
    out = {}
    for ln in res.stdout.splitlines():
        if ln.startswith("PARI|"):
            parts = ln.split("|")
            key = (parts[1], int(parts[2]))
            out[key] = {
                "v_Rw": int(parts[3]),
                "v_Rphiw": int(parts[4]),
                "v_2Rw_plus_Rphiw": int(parts[5]),
                "Rw_mod_p": int(parts[6]),
                "Rphiw_mod_p": int(parts[7]),
                "two_Rw_plus_Rphiw_mod_p": int(parts[8]),
            }
    return out, dt


def main():
    t0 = time.perf_counter()
    data = json.loads(PAIRS_JSON.read_text(encoding="utf-8"))
    curves = data["curves"]

    lib = compile_kernel()
    t_comp = round(time.perf_counter() - t0, 3)
    print(f"Compiled general C Cartier kernel in {t_comp}s.")

    max_p = max(max(c["ss_primes_5_50k"]) for c in curves.values())
    inv_buf = (ctypes.c_uint32 * (max_p + 1))()

    t_run0 = time.perf_counter()
    all_rows = []
    hits_rw = []
    hits_rphiw = []
    hits_comb = []
    edge_counts = {"generic": 0, "edge_p_div_d0": 0, "edge_p_div_psi2": 0}
    edge_pairs = []
    per_curve_summary = {}

    for name, c in curves.items():
        model = c["model"]
        a1, a2, a3, a4, a6 = model
        b2 = a1 * a1 + 4 * a2
        b4 = 2 * a4 + a1 * a3
        b6 = a3 * a3 + 4 * a6
        k_tam = c["tam_exp"]

        P_raw = (Fraction(c["basis"][0][0]), Fraction(c["basis"][0][1]))
        Q_raw = (Fraction(c["basis"][1][0]), Fraction(c["basis"][1][1]))
        PQ_raw = ell_add_Q(model, P_raw, Q_raw)
        # Scale by k_tam in {1,2,3,4} so all points lie in E^0(Q_l) at every bad prime l!
        Pk = ell_mul_Q(model, k_tam, P_raw)
        Qk = ell_mul_Q(model, k_tam, Q_raw)
        PQk = ell_mul_Q(model, k_tam, PQ_raw)
        assert ell_add_Q(model, Pk, Qk) == PQk

        pts_k = [Pk, Qk, PQk]
        c_hits_rw = []
        c_hits_rphiw = []
        c_hits_comb = []

        for p in c["ss_primes_5_50k"]:
            A_c = ctypes.c_uint64(0)
            B_c = ctypes.c_uint64(0)
            lib.cartier_AB_general(
                p, b2 % p, b4 % p, b6 % p, inv_buf, ctypes.byref(A_c), ctypes.byref(B_c)
            )
            A = int(A_c.value)
            B = int(B_c.value)
            assert A == 0, f"{name} p={p}: expected Cartier A=0, got {A}"
            assert B != 0, f"{name} p={p}: unexpected B=0"

            Hs = []
            Ts = []
            for U in pts_k:
                h_u, t_u, mode = compute_ht_mod_p(model, U, p)
                edge_counts[mode] += 1
                if mode != "generic":
                    edge_pairs.append((name, p))
                Hs.append(h_u)
                Ts.append(t_u)

            h1, h2, h3 = Hs
            t1, t2, t3 = Ts
            assert (t1 + t2 - t3) % p == 0, f"{name} p={p}: formal log additivity failed ({t1}+{t2}!={t3})"

            h12 = ((h3 - h1 - h2) * ((p + 1) // 2)) % p
            inv_k4 = pow(k_tam, -4, p)
            Rw = ((h1 * h2 - h12 * h12) * inv_k4) % p
            D1 = (h1 * t2 * t2 + h2 * t1 * t1 - 2 * h12 * t1 * t2) % p
            Rphiw = (((-B) * D1) * inv_k4) % p
            neg_Rw = (-Rw) % p
            comb = (2 * Rw + Rphiw) % p

            row = {
                "curve": name,
                "conductor": c["conductor"],
                "c_inf": c["c_inf"],
                "Tam": c["Tam"],
                "p": p,
                "cartier_A_mod_p": A,
                "cartier_B_mod_p": B,
                "Rw_mod_p": Rw,
                "Rphiw_mod_p": Rphiw,
                "neg_Rw_mod_p": neg_Rw,
                "two_Rw_plus_Rphiw_mod_p": comb,
                "v_Rw_ge_1": (Rw == 0),
                "v_Rphiw_ge_1": (Rphiw == 0),
                "v_2Rw_plus_Rphiw_ge_1": (comb == 0),
            }
            all_rows.append(row)
            if Rw == 0:
                hits_rw.append((name, p))
                c_hits_rw.append(p)
            if Rphiw == 0:
                hits_rphiw.append((name, p))
                c_hits_rphiw.append(p)
            if comb == 0:
                hits_comb.append((name, p))
                c_hits_comb.append(p)

        per_curve_summary[name] = {
            "conductor": c["conductor"],
            "model": model,
            "c_inf": c["c_inf"],
            "Tam": c["Tam"],
            "tam_exp": k_tam,
            "n_ss_5_50k": c["n_ss_5_50k"],
            "min_ss": c["ss_primes_5_50k"][0],
            "max_ss": c["ss_primes_5_50k"][-1],
            "hits_v_Rw_ge_1": c_hits_rw,
            "hits_v_Rphiw_ge_1": c_hits_rphiw,
            "hits_v_2Rw_plus_Rphiw_ge_1": c_hits_comb,
        }

    kernel_dt = round(time.perf_counter() - t_run0, 3)
    print(f"Completed ALL {len(all_rows)}/434 supersingular pairs across 18 curves in {kernel_dt}s!")
    print(f"  Point evaluation modes: {edge_counts}")
    print(f"  Hits v_p(R_w) >= 1 ({len(hits_rw)}): {hits_rw}")
    print(f"  Hits v_p(R_phiw) >= 1 ({len(hits_rphiw)}): {hits_rphiw}")
    print(f"  Hits v_p(2*R_w + R_phiw) >= 1 ({len(hits_comb)}): {hits_comb}")

    # Build PARI cross-check set:
    #   - at least 2 pairs per curve (smallest + mid/largest; explicitly include 389a1 max p=45161)
    #   - PLUS 100% of ALL hits in hits_rw, hits_rphiw, hits_comb!
    check_set = set()
    for name, c in curves.items():
        ps = c["ss_primes_5_50k"]
        check_set.add((name, ps[0]))
        # Choose a second prime (largest for 389a1; median/upper-mid <= 25000 for speed, or largest if fast!)
        if name == "389a1":
            check_set.add((name, ps[-1]))  # 45161!
        else:
            # pick largest prime <= 15000 (or second prime if none) so PARI cross-check runs in a few seconds
            le15k = [p for p in ps if p <= 15000]
            p2 = le15k[-1] if len(le15k) >= 2 else ps[1]
            check_set.add((name, p2))
    for pair in hits_rw + hits_rphiw + hits_comb + edge_pairs:
        check_set.add(pair)

    targets = []
    for name, p in sorted(check_set):
        c = curves[name]
        P_s = [str(Fraction(x)) for x in c["basis"][0]]
        Q_s = [str(Fraction(x)) for x in c["basis"][1]]
        targets.append((name, c["model"], P_s, Q_s, p))

    print(f"Running PARI ellpadicregulator cross-check on {len(targets)} pairs (36+ baseline + 100% of all hits)...")
    pari_res, pari_dt = run_pari_crosschecks(targets)
    row_by_key = {(r["curve"], r["p"]): r for r in all_rows}
    crosscheck_records = []
    mismatches = 0
    for (name, p), pr in sorted(pari_res.items()):
        kr = row_by_key[(name, p)]
        ok = (
            pr["Rw_mod_p"] == kr["Rw_mod_p"]
            and pr["Rphiw_mod_p"] == kr["Rphiw_mod_p"]
            and pr["two_Rw_plus_Rphiw_mod_p"] == kr["two_Rw_plus_Rphiw_mod_p"]
            and (pr["v_Rw"] >= 1) == kr["v_Rw_ge_1"]
            and (pr["v_Rphiw"] >= 1) == kr["v_Rphiw_ge_1"]
            and (pr["v_2Rw_plus_Rphiw"] >= 1) == kr["v_2Rw_plus_Rphiw_ge_1"]
        )
        if not ok:
            mismatches += 1
            print(f"  MISMATCH at {name} p={p}: kernel={kr} vs PARI={pr}")
        crosscheck_records.append({
            "curve": name,
            "p": p,
            "is_hit": ((name, p) in set(hits_rw + hits_rphiw + hits_comb)),
            "kernel_Rw": kr["Rw_mod_p"],
            "kernel_Rphiw": kr["Rphiw_mod_p"],
            "kernel_comb": kr["two_Rw_plus_Rphiw_mod_p"],
            "pari": pr,
            "exact_match": ok,
        })
    print(f"PARI cross-check finished in {pari_dt}s: {len(crosscheck_records) - mismatches}/{len(crosscheck_records)} EXACT MATCHES (mismatches={mismatches})!")
    assert mismatches == 0, f"Found {mismatches} PARI mismatches!"

    # Poisson expectation sum_{(A,p)} 1/p
    poisson_expected = sum(1.0 / r["p"] for r in all_rows)
    poisson_p0 = math.exp(-poisson_expected)
    print(f"Poisson expectation sum(1/p) across all 434 pairs = {poisson_expected:.6f} (P(0 hits) = {poisson_p0:.4f})")

    total_dt = round(time.perf_counter() - t0, 3)
    summary = {
        "task": "SS-8b: 18-Curve Supersingular Regulator Census (N <= 1000, 5 <= p < 50,000)",
        "range": "5 <= p < 50,000",
        "num_curves": 18,
        "total_good_ss_pairs_5_50k": len(all_rows),
        "total_good_ord_pairs_2_50k": data["total_good_ord_pairs_2_50k"],
        "compile_sec": t_comp,
        "kernel_434_pairs_sec": kernel_dt,
        "pari_crosscheck_count": len(crosscheck_records),
        "pari_crosscheck_exact_matches": len(crosscheck_records) - mismatches,
        "pari_crosscheck_sec": pari_dt,
        "total_wall_clock_sec": total_dt,
        "point_evaluation_modes": edge_counts,
        "hits_v_Rw_ge_1": [{"curve": c, "p": p} for c, p in hits_rw],
        "hits_v_Rphiw_ge_1": [{"curve": c, "p": p} for c, p in hits_rphiw],
        "hits_v_2Rw_plus_Rphiw_ge_1": [{"curve": c, "p": p} for c, p in hits_comb],
        "poisson_stats": {
            "sum_1_over_p": round(poisson_expected, 8),
            "prob_zero_hits_poisson": round(poisson_p0, 6),
            "observed_hits_Rw": len(hits_rw),
            "observed_hits_Rphiw": len(hits_rphiw),
            "observed_hits_2Rw_plus_Rphiw": len(hits_comb),
        },
        "per_curve_summary": per_curve_summary,
        "pari_crosschecks": crosscheck_records,
        "rows": all_rows,
    }
    summary_path = OUT_DIR / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {summary_path} (total wall clock {total_dt}s).")


if __name__ == "__main__":
    main()
