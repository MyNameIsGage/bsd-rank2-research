#!/usr/bin/env python3
"""
Exploratory Probe A (30% Discovery Mandate):
Test the PRIME-CONDUCTOR, OPTIMAL (trivial isogeny class, NO isogeny period shift!)
rank-2 curve 53295337.a1 (N = 53,295,337, #Sha = 9, Tam = 1, tors = 1, a_3 = 0)
at its supersingular prime p = 3, alongside a #Sha = 1 supersingular p = 3 rank-2 control.

Falsifiable question:
  Does the signed Mazur-Tate theta_n(T) detect the extra 3^2 vanishing from #Sha = 9
  on an optimal prime-conductor curve with ZERO isogeny period shift (c_2^+ == 0 mod 9
  and c_2^- == 0 mod 9, with mu^+- = 0 and lambda^+- >= 4)?
"""
from __future__ import annotations

import hashlib
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from hecke_sha_engine import (
    build_dlog_table,
    check_hecke_and_evenness,
    eval_scaled_symbols_fourier,
    find_gp,
)

HERE = Path(__file__).resolve().parent


def find_ss3_rank2_control() -> dict | None:
    """Pick the smallest-conductor rank-2 #Sha=1 curve with a_3 = 0 via PARI/GP."""
    gp_exe = find_gp()
    # Standard Cremona rank-2 curves N < 1000:
    candidates = [
        ("655a1", [0, 1, 1, -1, 1]),
        ("664a1", [0, 1, 0, -5, 1]),
        ("681c1", [1, 1, 0, -7, 5]),
        ("707a1", [1, 0, 1, -1, 0]),
        ("709a1", [0, 0, 1, -1, 0]),
        ("718b1", [1, -1, 0, -4, 3]),
        ("794a1", [1, 1, 1, -3, 1]),
        ("817a1", [1, 0, 0, -5, 4]),
        ("916c1", [0, 1, 0, -4, 1]),
        ("944e1", [0, -1, 0, -4, 4]),
        ("997b1", [0, 1, 1, -2, -2]),
        ("997c1", [0, 1, 1, -9, 9]),
    ]
    # Also scan small coefficients for a clean a_3=0 rank-2 curve with #Sha=1 and N < 10000
    gp_code = """
{
  for(a4 = -20, 20,
    for(a6 = -20, 20,
      for(a1 = 0, 1,
        for(a2 = -1, 1,
          for(a3 = 0, 1,
            my(E = iferr(ellinit([a1, a2, a3, a4, a6]), err, 0));
            if(type(E) != "t_VEC" || #E < 12 || E.disc == 0, next());
            E = ellminimalmodel(E);
            my(N = ellglobalred(E)[1]);
            if(N > 3000 || N % 3 == 0 || ellap(E, 3) != 0, next());
            if(ellrootno(E) != 1, next());
            if(abs(lfun(E, 1)) > 1e-5, next());
            if(abs(lfun(E, 1, 2)) < 1e-5, next());
            my(er = ellrank(E));
            if(#er[4] >= 2 && ellglobalred(E)[3] % 3 != 0 && elltors(E)[1] == 1,
              print("FOUND|", N, "|", E[1..5], "|", er[4][1..2]);
              quit;
            );
          );
        );
      );
    );
  );
}
quit;
"""
    proc = subprocess.run([gp_exe, "-q", "-f", "-s", "64M"], input=gp_code, capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        if line.startswith("FOUND|"):
            _, n_s, a_s, p_s = line.strip().split("|")
            ainvs = json.loads(a_s)
            # parse pts vector like [[0, 1], [1, 2]]
            pts_raw = p_s.strip()[1:-1]
            # Let's parse via GP-safe string splitting on "], ["
            p1_s, p2_s = pts_raw.split("], [")
            p1 = [x.strip() for x in p1_s.lstrip("[").rstrip("]").split(",")]
            p2 = [x.strip() for x in p2_s.lstrip("[").rstrip("]").split(",")]
            return {
                "id": f"control_N{n_s}_ss3",
                "label": f"N={n_s} (ss p=3 control)",
                "role": "control_sha1_ss3",
                "ainvs": ainvs,
                "pts": [p1, p2],
                "max_depth": 4,
            }
    return None


def run_pari_ss3(c: dict) -> tuple[dict, np.ndarray]:
    gp_exe = find_gp()
    with tempfile.TemporaryDirectory() as td:
        an_path = Path(td) / "an.txt"
        an_posix = str(an_path).replace("\\", "/")
        pts_str = "[" + ", ".join(f"[{x}, {y}]" for x, y in c["pts"]) + "]"
        gp_script = Path(td) / "run.gp"
        gp_code = f"""
default(parisizemax, "2G");
{{
  E = ellinit({c['ainvs']});
  N = ellglobalred(E)[1];
  tam = ellglobalred(E)[3];
  tor = elltors(E)[1];
  cinf = if(E.disc > 0, 2, 1);
  w_root = ellrootno(E);
  a3 = ellap(E, 3);
  omega1 = E.omega[1];
  pts = {pts_str};
  on_E = [ellisoncurve(E, pts[1]), ellisoncurve(E, pts[2])];
  L2 = lfun(E, 1, 2) / 2;
  reg_arch = matdet(ellheightmatrix(E, pts));
  sha_an = L2 / (ellbsd(E) * reg_arch);
  iso_size = #ellisomat(E)[1];
  Rvec = ellpadicregulator(E, 3, 6, pts);
  log_g = log(4 + O(3^7));
  R_w = Rvec[1] / log_g^2;
  R_fw = Rvec[2] / log_g^2;
  m_max = 3^{c['max_depth']};
  nmax = ceil(4.2 * m_max * sqrt(N));
  an = ellan(E, nmax);
  write("{an_posix}", Str(an));
  print("META_START");
  print("N=", N);
  print("tam=", tam);
  print("tor=", tor);
  print("cinf=", cinf);
  print("w_root=", w_root);
  print("a3=", a3);
  print("iso_size=", iso_size);
  print("on_E=", on_E);
  print("omega1=", Strprintf("%.30f", omega1));
  print("sha_an_float=", Strprintf("%.15f", sha_an));
  print("sha_an_round=", round(sha_an));
  print("v3_Rw=", valuation(R_w, 3));
  print("v3_Rfw=", valuation(R_fw, 3));
  print("Rw_mod27=", if(valuation(R_w,3)>=0, truncate(R_w + O(3^3)) % 27, -1));
  print("Rfw_mod27=", if(valuation(R_fw,3)>=0, truncate(R_fw + O(3^3)) % 27, -1));
  print("nmax=", nmax);
  print("META_END");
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
        dt = round(time.perf_counter() - t0, 3)
        meta = {"gp_time_s": dt}
        in_m = False
        for line in proc.stdout.splitlines():
            s = line.strip()
            if s == "META_START":
                in_m = True
            elif s == "META_END":
                in_m = False
            elif in_m and "=" in s:
                k, v = s.split("=", 1)
                meta[k.strip()] = v.strip()
        raw = an_path.read_text(encoding="ascii").strip()
        an = np.fromstring(raw[1:-1], dtype=np.int64, sep=",")
        return meta, an


def compute_theta_polys(s_by_depth: dict[int, np.ndarray], cinf: int, max_depth: int) -> dict:
    res = {}
    scale = 2 * cinf
    for n in range(1, max_depth):
        d = n + 1
        m = 3 ** d
        order = 3 ** n
        s = s_by_depth[d]
        dlog = build_dlog_table(3, d)
        A = [0] * order
        for a in range(1, m):
            if a % 3 == 0:
                continue
            A[dlog[a]] += int(s[a])
        max_k = min(order, 10)
        C_scaled = [0] * max_k
        for y in range(order):
            ay = A[y]
            if ay == 0:
                continue
            for k in range(min(y + 1, max_k)):
                C_scaled[k] += ay * math.comb(y, k)
        exact_div = all(v % scale == 0 for v in C_scaled)
        C_full = [v // scale for v in C_scaled] if exact_div else None
        # Compute 3-adic valuation of C_full[k]
        vals = []
        if C_full is not None:
            for v in C_full:
                if v == 0:
                    vals.append("inf")
                else:
                    vv, t = 0, abs(v)
                    while t % 3 == 0:
                        vv += 1
                        t //= 3
                    vals.append(vv)
        res[f"theta_{n}_m{m}"] = {
            "layer_n": n,
            "m": m,
            "order": order,
            "scale_2cinf": scale,
            "exact_integer_full_period": exact_div,
            "C_scaled_0_to_k": C_scaled,
            "C_full_0_to_k": C_full,
            "C_full_mod_9": [v % 9 for v in C_full] if C_full is not None else None,
            "C_full_mod_27": [v % 27 for v in C_full] if C_full is not None else None,
            "C_full_v3": vals,
        }
    return res


def main():
    ctrl = find_ss3_rank2_control()
    curves = [
        {
            "id": "53295337a1_ss3",
            "label": "53295337.a1",
            "role": "optimal_prime_level_sha9_ss3",
            "ainvs": [1, -1, 0, 94, 9],
            "pts": [["0", "3"], ["8", "31"]],
            "max_depth": 4,
        }
    ]
    if ctrl is not None:
        curves.insert(0, ctrl)

    report = {}
    for c in curves:
        meta, an = run_pari_ss3(c)
        N = int(meta["N"])
        cinf = int(meta["cinf"])
        w_N = -int(meta["w_root"])
        a3 = int(meta["a3"])
        omega1 = float(meta["omega1"])
        an_over_n = an.astype(np.float64) / np.arange(1, len(an) + 1, dtype=np.float64)
        s_by_depth = {}
        residuals = {}
        for d in range(0, c["max_depth"] + 1):
            m = 3 ** d
            vals, res = eval_scaled_symbols_fourier(m, N, omega1, w_N, an_over_n)
            s_by_depth[d] = vals
            residuals[f"depth_{d}_m{m}"] = res
        hecke_stats = check_hecke_and_evenness(s_by_depth, 3, a3, c["max_depth"])
        thetas = compute_theta_polys(s_by_depth, cinf, c["max_depth"])
        # Check symbol primitivity mod 3
        sym_v3 = {}
        for d in range(1, c["max_depth"] + 1):
            nz = [int(s_by_depth[d][a]) for a in range(1, 3 ** d) if a % 3 != 0 and s_by_depth[d][a] != 0]
            if not nz:
                sym_v3[f"depth_{d}"] = "all_zero"
            else:
                g = math.gcd(*nz)
                v = 0
                while g % 3 == 0:
                    v += 1
                    g //= 3
                sym_v3[f"depth_{d}"] = v
        print(f"\n=== {c['label']} ({c['role']}, N={N}, iso_size={meta['iso_size']}, Sha_an={meta['sha_an_round']}, a3={a3}) ===")
        print(f"  v3(R_w)={meta['v3_Rw']}, v3(R_fw)={meta['v3_Rfw']}, R_w mod 27={meta['Rw_mod27']}, R_fw mod 27={meta['Rfw_mod27']}")
        print(f"  symbol v3: {sym_v3} | residuals max={max(residuals.values()):.3e} | tests={hecke_stats}")
        for k, th in thetas.items():
            print(f"  {k}: C_full={th['C_full_0_to_k']}, mod9={th['C_full_mod_9']}, mod27={th['C_full_mod_27']}, v3={th['C_full_v3']}")
        report[c["id"]] = {
            "curve": c,
            "arithmetic": meta,
            "fourier_max_residuals": residuals,
            "hecke_and_evenness_self_tests": hecke_stats,
            "symbol_v3": sym_v3,
            "thetas": thetas,
        }

    out_path = HERE / "probe_53295337_ss3.json"
    out_bytes = json.dumps(report, indent=2, sort_keys=True).encode("utf-8")
    out_path.write_bytes(out_bytes)
    print(f"\nSaved {out_path} (sha256={hashlib.sha256(out_bytes).hexdigest()[:16]}...)")


if __name__ == "__main__":
    main()
