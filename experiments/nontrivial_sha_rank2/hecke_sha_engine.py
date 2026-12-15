#!/usr/bin/env python3
"""
Season 2 Experiment 6: Non-trivial Sha[p^infty] detection in rank 2 via
paired Hecke-row (mod p^2), raw-moment (mod p^2), direct depth-3 (mod p^2),
and higher-precision depth-4 / depth-5 (mod p^3, mod p^4) Mazur-Tate integration.

Uses exact Atkin-Lehner W_N Fourier evaluation of modular symbols (valid for
arbitrary conductor N, squarefree or non-squarefree, and all m coprime to N)
with 100% integer Hecke T_p self-tests at every parent and independent PARI/GP
p-adic BSD verification.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_GP = str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
)

CURVES = [
    {
        "id": "389a1_p5",
        "label": "389a1",
        "role": "control_sha1_vR0",
        "p": 5,
        "ainvs": [0, 1, 1, -2, 0],
        "pts": [["0", "0"], ["1", "0"]],
        "max_depth": 4,
    },
    {
        "id": "563a1_p3",
        "label": "563a1",
        "role": "control_sha1_vR0",
        "p": 3,
        "ainvs": [1, 1, 1, -15, 16],
        "pts": [["2", "-2"], ["4", "4"]],
        "max_depth": 5,
    },
    {
        "id": "10906l_D77_c2_p5",
        "label": "10906l^(77)#2",
        "role": "control_same_family_sha1_vR1",
        "p": 5,
        "ainvs": [1, 0, 1, -133593502859, -18794309558221760],
        "pts": [
            ["-197075903294692295/933867111424", "97394237325776485297533/902459292732588032"],
            ["223970380/169", "3206297018595/2197"],
        ],
        "max_depth": 4,
    },
    {
        "id": "10906l_D57_c2_p5",
        "label": "10906l^(57)#2",
        "role": "target_sha25",
        "p": 5,
        "ainvs": [1, -1, 1, -73207166603, -7623904850095795],
        "pts": [
            ["-10524498535872551115671/67374396223534656", "1430064618944630752410574267159/17488087977288412235810304"],
            ["2532283/4", "-3578019243/8"],
        ],
        "max_depth": 4,
    },
    {
        "id": "8778x_Dm143_c2_p5",
        "label": "8778x^(-143)#2",
        "role": "target_sha25",
        "p": 5,
        "ainvs": [1, 0, 0, -3389277380486, 2401644557095018104],
        "pts": [["1062852", "-619272"], ["4177780/9", "26008828436/27"]],
        "max_depth": 4,
    },
    {
        "id": "2590c_D44_c3_p3",
        "label": "2590c^(44)#3",
        "role": "target_sha9",
        "p": 3,
        "ainvs": [0, -1, 0, -147818480, -1115224720960],
        "pts": [["5645962/361", "-4328334318/6859"], ["27243496/81", "142103019520/729"]],
        "max_depth": 5,
    },
]


def find_gp() -> str:
    return os.environ.get("BSD_GP") or DEFAULT_GP


def pari_arithmetic_and_an(curve: dict, nmax_override: int | None = None) -> tuple[dict, np.ndarray]:
    """Compute exact PARI arithmetic invariants, p-adic BSD predictions, and a_n[1..nmax]."""
    gp_exe = find_gp()
    p = curve["p"]
    ainvs = curve["ainvs"]
    pts_str = "[" + ", ".join(f"[{x}, {y}]" for x, y in curve["pts"]) + "]"
    max_depth = curve["max_depth"]

    with tempfile.TemporaryDirectory() as td:
        an_path = Path(td) / "an.txt"
        gp_script = Path(td) / "run.gp"
        an_posix = str(an_path).replace("\\", "/")
        gp_code = f"""
default(parisizemax, "2G");
{{
  E = ellinit({ainvs});
  N = ellglobalred(E)[1];
  tam = ellglobalred(E)[3];
  tor = elltors(E)[1];
  cinf = if(E.disc > 0, 2, 1);
  w_root = ellrootno(E);
  ap = ellap(E, {p});
  omega1 = E.omega[1];
  pts = {pts_str};
  on_E = [ellisoncurve(E, pts[1]), ellisoncurve(E, pts[2])];
  L2 = lfun(E, 1, 2) / 2;
  reg_arch = matdet(ellheightmatrix(E, pts));
  bsd_arch = ellbsd(E);
  sha_an = L2 / (bsd_arch * reg_arch);

  roots = polrootspadic(x^2 - ap*x + {p}, {p}, 10);
  alpha = 0;
  for(k = 1, #roots, if(valuation(roots[k], {p}) == 0, alpha = roots[k]));
  eps_p = (1 - alpha^(-1))^2;
  R_pari = ellpadicregulator(E, {p}, 8, pts);
  log_g = log(1 + {p} + O({p}^9));
  R_gamma = R_pari / log_g^2;
  pred_full = tam * eps_p * round(sha_an) * R_gamma / tor^2;

  /* Isogeny class period ratios */
  iso = ellisomat(E);
  Miso = iso[1];
  iso_info = vector(#Miso, i, my(Ei = ellminimalmodel(ellinit(Miso[i][1]))); [ellglobalred(Ei)[3], elltors(Ei)[1], Ei.omega[1]]);

  m_max = {p}^{max_depth};
  K = 4.2;
  nmax = {nmax_override if nmax_override is not None else "ceil(K * m_max * sqrt(N))"};
  an = ellan(E, nmax);
  write("{an_posix}", Str(an));

  print("META_JSON_START");
  print("N=", N);
  print("tam=", tam);
  print("tor=", tor);
  print("cinf=", cinf);
  print("w_root=", w_root);
  print("ap=", ap);
  print("omega1=", Strprintf("%.30f", omega1));
  print("on_E=", on_E);
  print("sha_an_float=", Strprintf("%.15f", sha_an));
  print("sha_an_round=", round(sha_an));
  print("alpha_mod_p5=", truncate(alpha + O({p}^5)) % {p}^5);
  print("eps_p_mod_p5=", truncate(eps_p + O({p}^5)) % {p}^5);
  print("v_p_R_gamma=", valuation(R_gamma, {p}));
  print("R_gamma_mod_p5=", truncate(R_gamma + O({p}^5)) % {p}^5);
  print("v_p_pred_full=", valuation(pred_full, {p}));
  print("pred_full_mod_p2=", truncate(pred_full + O({p}^2)) % {p}^2);
  print("pred_full_mod_p3=", truncate(pred_full + O({p}^3)) % {p}^3);
  print("pred_full_mod_p4=", truncate(pred_full + O({p}^4)) % {p}^4);
  print("iso_size=", #Miso);
  print("iso_tams=", vector(#Miso, i, iso_info[i][1]));
  print("iso_omega_ratios=", vector(#Miso, i, round(iso_info[i][3] / omega1)));
  print("nmax=", nmax);
  print("META_JSON_END");
}}
quit;
"""
        gp_script.write_text(gp_code, encoding="ascii")
        t0 = time.perf_counter()
        proc = subprocess.run(
            [gp_exe, "-q", "-f", "-s", "256M", str(gp_script)],
            capture_output=True,
            text=True,
            check=True,
        )
        t_gp = time.perf_counter() - t0
        meta = {"gp_time_s": round(t_gp, 3)}
        in_meta = False
        for line in proc.stdout.splitlines():
            s = line.strip()
            if s == "META_JSON_START":
                in_meta = True
                continue
            if s == "META_JSON_END":
                in_meta = False
                continue
            if in_meta and "=" in s:
                k, v = s.split("=", 1)
                meta[k.strip()] = v.strip()

        raw = an_path.read_text(encoding="ascii").strip()
        assert raw.startswith("[") and raw.endswith("]")
        an = np.fromstring(raw[1:-1], dtype=np.int64, sep=",")
        meta["an_len"] = int(len(an))
        return meta, an


def eval_scaled_symbols_fourier(
    m: int, N: int, omega1: float, w_N: int, an_over_n: np.ndarray, K: float = 4.2
) -> tuple[np.ndarray, float]:
    """
    Evaluate 2 * s_conn(a/m) = 2 * Re(lambda(a/m)) / omega1 for all a mod m coprime to m
    via Atkin-Lehner W_N Fourier series (exact for arbitrary conductor N with gcd(m, N) = 1).

    Multiplying by 2 handles both rectangular (c_inf = 2, den = 1) and rhombic (c_inf = 1, den = 2)
    curves cleanly with exact integer outputs!
    """
    assert math.gcd(m, N) == 1, f"gcd(m={m}, N={N}) != 1"
    Y = 1.0 / (m * math.sqrt(N))
    nmax = min(len(an_over_n), int(math.ceil(K / Y)))
    n = np.arange(1, nmax + 1, dtype=np.float64)
    w = an_over_n[:nmax] * np.exp(-2.0 * math.pi * Y * n)
    B = np.bincount(np.arange(1, nmax + 1, dtype=np.int64) % m, weights=w, minlength=m)
    G = (m * np.fft.ifft(B)).real if m > 1 else np.array([B.sum()])

    vals = np.zeros(m, dtype=np.int64)
    max_res = 0.0
    for a in range(m):
        if m > 1 and math.gcd(a, m) != 1:
            continue
        a2 = (-pow(N * a, -1, m)) % m if m > 1 else 0
        x_val = 2.0 * (G[a] - w_N * G[a2]) / omega1
        r_val = round(x_val)
        res = abs(x_val - r_val)
        if res > max_res:
            max_res = res
        vals[a] = int(r_val)
    if max_res > 1e-4:
        raise ValueError(f"Fourier rounding residual {max_res:.3e} too large at m={m}, N={N}")
    return vals, max_res


def build_dlog_table(p: int, depth: int) -> dict[int, int]:
    """
    Build exact discrete log y(a) in Z / p^(depth-1) Z such that
      a / omega(a) == (1 + p)^y(a) (mod p^depth)
    for all a in (Z / p^depth Z)^x, for odd prime p >= 3.
    """
    mod = p ** depth
    order = p ** (depth - 1)
    gamma = 1 + p
    # Precompute powers of gamma mod p^depth
    pow_map = {}
    cur = 1
    for y in range(order):
        pow_map[cur] = y
        cur = (cur * gamma) % mod
    # Teichmuller representative omega(a) = a^(p^(depth-1)) mod p^depth
    dlog = {}
    for a in range(1, mod):
        if a % p == 0:
            continue
        teich = pow(a, order, mod)
        u = (a * pow(teich, -1, mod)) % mod
        dlog[a] = pow_map[u]
    return dlog


def check_hecke_and_evenness(
    s_by_depth: dict[int, np.ndarray], p: int, ap: int, max_depth: int
) -> dict:
    """Verify exact integer evenness s(-a/m) = s(a/m) and Hecke T_p identities across all depths."""
    even_checks = 0
    for d in range(1, max_depth + 1):
        m = p ** d
        s = s_by_depth[d]
        for a in range(1, m):
            if a % p == 0:
                continue
            if int(s[a]) != int(s[m - a]):
                raise AssertionError(f"Evenness failed at depth {d}, a={a}: {s[a]} vs {s[m-a]}")
            even_checks += 1

    hecke_checks = 0
    for d in range(1, max_depth):
        m = p ** d
        s_prev = s_by_depth[d - 1]
        s_cur = s_by_depth[d]
        s_next = s_by_depth[d + 1]
        for b in range(1, m):
            if b % p == 0:
                continue
            child_sum = sum(int(s_next[b + j * m]) for j in range(p))
            prev_val = int(s_prev[b % (p ** (d - 1))]) if d >= 2 else int(s_prev[0])
            lhs = child_sum + prev_val
            rhs = ap * int(s_cur[b])
            if lhs != rhs:
                raise AssertionError(
                    f"Hecke T_{p} identity failed at depth {d}, b={b}: lhs={lhs} != rhs={rhs}"
                )
            hecke_checks += 1
    return {"even_checks": even_checks, "hecke_checks": hecke_checks}


def compute_mod_p2_three_ways(
    s_by_depth: dict[int, np.ndarray], p: int, alpha_mod_p5: int, cinf: int
) -> dict:
    """
    Compute c_2_full mod p^2 via THREE independent integrators:
      1. Paired depth-2 Hecke-row integrator (Section 3.4)
      2. Raw-moment depth-2 integrator (Section 3.5) with M_0, M_1 vanishing checks
      3. Direct depth-3 brute-force Mazur-Tate sum over (Z/p^3 Z)^x
    Note: s_by_depth holds 2 * s_conn, so we divide final connected sum by 2 * c_inf.
    """
    Q = p * p
    inv2 = pow(2, -1, Q)
    inv_scale = pow(2 * cinf, -1, Q)
    inv_alpha = pow(alpha_mod_p5, -1, Q)
    a2 = pow(inv_alpha, 2, Q)
    a3 = pow(inv_alpha, 3, Q)
    a4 = pow(inv_alpha, 4, Q)

    s1 = s_by_depth[1]
    s2 = s_by_depth[2]
    s3 = s_by_depth[3]

    dlog2 = build_dlog_table(p, 2)  # y in Z/pZ? Wait: need y mod p^2 -> use depth 3 dlog!
    dlog3 = build_dlog_table(p, 3)  # y(b) in Z/p^2 Z for b in (Z/p^3 Z)^x

    # 1. Paired depth-2 Hecke-row integrator over 1 <= b < p^2/2, p !| b
    paired_const = 0
    paired_corr = 0
    parent_count = 0
    for b in range(1, Q // 2 + 1):
        if b % p == 0:
            continue
        parent_count += 1
        y = dlog3[b]  # log_gamma(b) mod p^2
        mu_b = (a2 * int(s2[b]) - a3 * int(s1[b % p])) % Q
        Sb = sum(j * int(s3[b + j * Q]) for j in range(p)) % p
        binom2_y = (y * (y - 1) // 2) % Q
        term_c = (2 * binom2_y * mu_b) % Q
        # Correction: 2 * (y - 1/2) * p * alpha^{-3} * b^{-1} * S_b mod p^2
        # Since multiplied by p, all factors inside are taken mod p!
        inv2_p = (p + 1) // 2
        invb_p = pow(b, -1, p)
        deriv_p = (y - inv2_p) % p
        corr_coeff = (2 * deriv_p * (a3 % p) * invb_p * Sb) % p
        term_d = (p * corr_coeff) % Q
        paired_const = (paired_const + term_c) % Q
        paired_corr = (paired_corr + term_d) % Q
    c2_paired_full = ((paired_const + paired_corr) * inv_scale) % Q

    # 2. Raw-moment depth-2 integrator over ALL b in (Z/p^2 Z)^x
    M0, M1, M2 = 0, 0, 0
    for b in range(1, Q):
        if b % p == 0:
            continue
        y = dlog3[b]
        mu_b = (a2 * int(s2[b]) - a3 * int(s1[b % p])) % Q
        Sb = sum(j * int(s3[b + j * Q]) for j in range(p)) % p
        invb_p = pow(b, -1, p)
        shift_p = ((a3 % p) * invb_p * Sb) % p
        M0 = (M0 + mu_b) % Q
        M1 = (M1 + y * mu_b + p * shift_p) % Q
        M2 = (M2 + (y * y % Q) * mu_b + p * ((2 * y * shift_p) % p)) % Q
    c2_raw_full = (((M2 - M1) * inv2) % Q * inv_scale) % Q

    # 3. Direct depth-3 brute-force Mazur-Tate sum over (Z/p^3 Z)^x
    P3 = p ** 3
    d_M0, d_M1, d_c2 = 0, 0, 0
    for a in range(1, P3):
        if a % p == 0:
            continue
        y = dlog3[a]
        mu_a = (a3 * int(s3[a]) - a4 * int(s2[a % Q])) % Q
        d_M0 = (d_M0 + mu_a) % Q
        d_M1 = (d_M1 + y * mu_a) % Q
        d_c2 = (d_c2 + ((y * (y - 1) // 2) % Q) * mu_a) % Q
    c2_direct_full = (d_c2 * inv_scale) % Q

    assert c2_paired_full == c2_raw_full == c2_direct_full, (
        f"Mod p^2 mismatch: paired={c2_paired_full}, raw={c2_raw_full}, direct={c2_direct_full}"
    )
    return {
        "parent_pairs": parent_count,
        "paired_const_full": (paired_const * inv_scale) % Q,
        "paired_corr_full": (paired_corr * inv_scale) % Q,
        "c2_paired_mod_p2": c2_paired_full,
        "c2_raw_mod_p2": c2_raw_full,
        "c2_direct_mod_p2": c2_direct_full,
        "M0_depth2_mod_p2": (M0 * inv_scale) % Q,
        "M1_depth2_mod_p2": (M1 * inv_scale) % Q,
        "M2_depth2_mod_p2": (M2 * inv_scale) % Q,
        "M0_depth3_mod_p2": (d_M0 * inv_scale) % Q,
        "M1_depth3_mod_p2": (d_M1 * inv_scale) % Q,
    }


def compute_higher_precision(
    s_by_depth: dict[int, np.ndarray], p: int, alpha_mod_p5: int, cinf: int, depth: int
) -> dict:
    """
    Direct Mazur-Tate integration at `depth` (m = p^depth), computing exact
    c_0, c_1, c_2, c_3, c_4 (and raw moments M_0, M_1) modulo p^(depth - 1).
    """
    prec = depth - 1
    Q = p ** prec
    M = p ** depth
    inv_scale = pow(2 * cinf, -1, Q)
    inv_alpha = pow(alpha_mod_p5, -1, Q)
    ad = pow(inv_alpha, depth, Q)
    ad1 = pow(inv_alpha, depth + 1, Q)

    s_cur = s_by_depth[depth]
    s_prev = s_by_depth[depth - 1]
    prev_m = p ** (depth - 1)
    dlog = build_dlog_table(p, depth)

    # Pushforward onto log bins y in {0, ..., Q-1} and compute ALL Taylor coefficients
    # c_k = sum_y binom(y, k) A_d[y] mod p^prec across the full depth-d group-ring element
    # (k = 0 .. Q-1), avoiding truncation artifacts when reading (mu, lambda).
    bins = [0] * Q
    M0, M1 = 0, 0
    for a in range(1, M):
        if a % p == 0:
            continue
        y = dlog[a]
        mu_a = (ad * int(s_cur[a]) - ad1 * int(s_prev[a % prev_m])) % Q
        bins[y] = (bins[y] + mu_a) % Q
        M0 = (M0 + mu_a) % Q
        M1 = (M1 + y * mu_a) % Q

    bins_full = [(v * inv_scale) % Q for v in bins]

    def vp_capped(val: int) -> int:
        if val == 0:
            return prec
        vv, t = 0, val
        while t % p == 0:
            vv += 1
            t //= p
        return vv

    min_bin_val = min(vp_capped(v) for v in bins_full)
    # Full Taylor scan over k = 0 .. Q-1 using Pascal triangle row recurrence for speed & exactness
    all_c = [0] * Q
    for y, ay in enumerate(bins_full):
        if ay == 0:
            continue
        for k in range(min(y + 1, Q)):
            all_c[k] = (all_c[k] + (math.comb(y, k) % Q) * ay) % Q

    all_vals = [vp_capped(v) for v in all_c]
    obs_mu = min(all_vals)
    obs_lambda = all_vals.index(obs_mu)

    n_show = min(13, Q)
    c_full = all_c[:n_show]
    c_vals = [f">={prec}" if all_vals[k] >= prec else all_vals[k] for k in range(n_show)]

    return {
        "depth": depth,
        "modulus": Q,
        "prec_exp": prec,
        "M0_mod_Q": (M0 * inv_scale) % Q,
        "M1_mod_Q": (M1 * inv_scale) % Q,
        "c_full_mod_Q": c_full,
        "c_full_valuations": c_vals,
        "c2_full_mod_Q": c_full[2],
        "full_scan_degree": Q,
        "min_bin_valuation": min_bin_val,
        "observed_mu": obs_mu,
        "observed_lambda": obs_lambda,
    }


def run_curve(curve: dict) -> dict:
    t_start = time.perf_counter()
    p = curve["p"]
    print(f"\n==================== {curve['label']} (p={p}, role={curve['role']}) ====================")
    meta, an = pari_arithmetic_and_an(curve)
    N = int(meta["N"])
    tam = int(meta["tam"])
    tor = int(meta["tor"])
    cinf = int(meta["cinf"])
    w_root = int(meta["w_root"])
    w_N = -w_root
    ap = int(meta["ap"])
    omega1 = float(meta["omega1"])
    alpha_mod_p5 = int(meta["alpha_mod_p5"])
    max_depth = curve["max_depth"]
    print(
        f"  N={N}, p={p}, a_p={ap}, tam={tam}, tor={tor}, cinf={cinf}, "
        f"Sha_an={meta['sha_an_round']} ({meta['sha_an_float']}), "
        f"v_p(R_gamma)={meta['v_p_R_gamma']}, nmax={meta['an_len']} ({meta['gp_time_s']}s)"
    )

    an_over_n = an.astype(np.float64) / np.arange(1, len(an) + 1, dtype=np.float64)
    s_by_depth = {}
    residuals = {}
    for d in range(0, max_depth + 1):
        m = p ** d
        vals, res = eval_scaled_symbols_fourier(m, N, omega1, w_N, an_over_n)
        s_by_depth[d] = vals
        residuals[f"depth_{d}_m{m}"] = res
        print(f"  Fourier depth {d} (m={m}): max_residual={res:.3e}")

    # Exact integer evenness + Hecke T_p verification across ALL depths!
    hecke_stats = check_hecke_and_evenness(s_by_depth, p, ap, max_depth)
    print(
        f"  Self-tests PASSED: {hecke_stats['even_checks']} evenness + "
        f"{hecke_stats['hecke_checks']} exact integer Hecke T_{p} identities!"
    )

    # Check if all 2*s_conn are divisible by p (period ratio check for non-optimal curves!)
    max_div_p = {}
    for d in range(1, max_depth + 1):
        s = s_by_depth[d]
        nz = [int(s[a]) for a in range(1, p ** d) if a % p != 0 and s[a] != 0]
        if not nz:
            max_div_p[f"depth_{d}"] = "all_zero"
        else:
            g = math.gcd(*nz)
            vp_g = 0
            while g % p == 0:
                vp_g += 1
                g //= p
            max_div_p[f"depth_{d}"] = vp_g

    mod_p2 = compute_mod_p2_three_ways(s_by_depth, p, alpha_mod_p5, cinf)
    pred_p2 = int(meta["pred_full_mod_p2"])
    pred_p3 = int(meta["pred_full_mod_p3"])
    pred_p4 = int(meta["pred_full_mod_p4"])
    print(
        f"  mod p^2 ({p**2}): paired={mod_p2['c2_paired_mod_p2']}, "
        f"raw={mod_p2['c2_raw_mod_p2']}, direct={mod_p2['c2_direct_mod_p2']} | "
        f"BSD pred={pred_p2} | M0={mod_p2['M0_depth2_mod_p2']}, M1={mod_p2['M1_depth2_mod_p2']}"
    )
    assert mod_p2["M0_depth2_mod_p2"] == 0 and mod_p2["M1_depth2_mod_p2"] == 0
    assert mod_p2["M0_depth3_mod_p2"] == 0 and mod_p2["M1_depth3_mod_p2"] == 0
    assert mod_p2["c2_paired_mod_p2"] == pred_p2, (
        f"mod p^2 BSD mismatch: got {mod_p2['c2_paired_mod_p2']} != pred {pred_p2}"
    )

    higher = {}
    for d in range(4, max_depth + 1):
        res_d = compute_higher_precision(s_by_depth, p, alpha_mod_p5, cinf, d)
        higher[f"depth_{d}_mod_p{d-1}"] = res_d
        pred_k = pred_p3 if d == 4 else pred_p4
        match = (res_d["c2_full_mod_Q"] == pred_k)
        print(
            f"  mod p^{d-1} ({p**(d-1)}): c2_full={res_d['c2_full_mod_Q']} vs BSD pred={pred_k} "
            f"({'EXACT MATCH' if match else 'MISMATCH'}) | M0={res_d['M0_mod_Q']}, M1={res_d['M1_mod_Q']}"
        )
        print(
            f"    c_0..c_{len(res_d['c_full_mod_Q'])-1} mod p^{d-1} = {res_d['c_full_mod_Q']} "
            f"(vals: {res_d['c_full_valuations']}) | full-scan (mu, lambda) = "
            f"({res_d['observed_mu']}, {res_d['observed_lambda']}), min_bin_v={res_d['min_bin_valuation']}"
        )
        assert res_d["M0_mod_Q"] == 0 and res_d["M1_mod_Q"] == 0
        assert match, f"mod p^{d-1} BSD mismatch: got {res_d['c2_full_mod_Q']} != pred {pred_k}"

    elapsed = round(time.perf_counter() - t_start, 3)
    rec = {
        "id": curve["id"],
        "label": curve["label"],
        "role": curve["role"],
        "p": p,
        "ainvs": curve["ainvs"],
        "pts": curve["pts"],
        "arithmetic": meta,
        "fourier_max_residuals": residuals,
        "hecke_and_evenness_self_tests": hecke_stats,
        "symbol_p_divisibility_by_depth": max_div_p,
        "mod_p2_hecke_row": mod_p2,
        "higher_precision": higher,
        "bsd_verification": {
            "mod_p2_exact_match": True,
            "mod_p3_exact_match": higher["depth_4_mod_p3"]["c2_full_mod_Q"] == pred_p3,
            "mod_p4_exact_match": (
                higher["depth_5_mod_p4"]["c2_full_mod_Q"] == pred_p4 if max_depth >= 5 else None
            ),
        },
        "elapsed_s": elapsed,
    }
    out_file = HERE / f"receipt_{curve['id']}.json"
    out_bytes = json.dumps(rec, indent=2, sort_keys=True).encode("utf-8")
    out_file.write_bytes(out_bytes)
    rec["receipt_sha256"] = hashlib.sha256(out_bytes).hexdigest()
    return rec


def main():
    summary = []
    for curve in CURVES:
        rec = run_curve(curve)
        summary.append(
            {
                "id": rec["id"],
                "label": rec["label"],
                "role": rec["role"],
                "N": int(rec["arithmetic"]["N"]),
                "p": rec["p"],
                "a_p": int(rec["arithmetic"]["ap"]),
                "tam": int(rec["arithmetic"]["tam"]),
                "c_inf": int(rec["arithmetic"]["cinf"]),
                "sha_an": int(rec["arithmetic"]["sha_an_round"]),
                "v_p_R_gamma": int(rec["arithmetic"]["v_p_R_gamma"]),
                "v_p_pred": int(rec["arithmetic"]["v_p_pred_full"]),
                "c2_mod_p2": rec["mod_p2_hecke_row"]["c2_paired_mod_p2"],
                "pred_mod_p2": int(rec["arithmetic"]["pred_full_mod_p2"]),
                "c2_mod_p3": rec["higher_precision"]["depth_4_mod_p3"]["c2_full_mod_Q"],
                "pred_mod_p3": int(rec["arithmetic"]["pred_full_mod_p3"]),
                "c2_mod_p4": (
                    rec["higher_precision"]["depth_5_mod_p4"]["c2_full_mod_Q"]
                    if "depth_5_mod_p4" in rec["higher_precision"]
                    else None
                ),
                "pred_mod_p4": (
                    int(rec["arithmetic"]["pred_full_mod_p4"])
                    if "depth_5_mod_p4" in rec["higher_precision"]
                    else None
                ),
                "c_vals_mod_p3": rec["higher_precision"]["depth_4_mod_p3"]["c_full_valuations"],
                "observed_mu": rec["higher_precision"][f"depth_{curve['max_depth']}_mod_p{curve['max_depth']-1}"]["observed_mu"],
                "observed_lambda": rec["higher_precision"][f"depth_{curve['max_depth']}_mod_p{curve['max_depth']-1}"]["observed_lambda"],
                "min_bin_valuation": rec["higher_precision"][f"depth_{curve['max_depth']}_mod_p{curve['max_depth']-1}"]["min_bin_valuation"],
                "symbol_p_div": rec["symbol_p_divisibility_by_depth"],
                "elapsed_s": rec["elapsed_s"],
                "receipt_sha256": rec["receipt_sha256"],
            }
        )
    sum_path = HERE / "summary_nontrivial_sha.json"
    sum_bytes = json.dumps({"curves": summary}, indent=2, sort_keys=True).encode("utf-8")
    sum_path.write_bytes(sum_bytes)
    print(f"\nALL {len(summary)} CURVES PASSED 100% OF SELF-TESTS AND BSD MATCHES!")
    print(f"Summary saved to {sum_path} (sha256={hashlib.sha256(sum_bytes).hexdigest()[:16]}...)")


if __name__ == "__main__":
    main()
