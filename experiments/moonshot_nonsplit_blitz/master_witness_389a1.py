"""
Moonshot Wave 2 - Objective 4:
Smooth-Conductor "Master Witness" Hunt & Cross-Prime Independence Audit on E = 389a1.

Part A: Search for smooth-conductor primes r < 4*10^8 whose r - 1 is divisible by the maximum
        number of distinct primes q >= 5 (targeting 10+ simultaneous primes from ONE theta_r!),
        plus a dedicated "All-Hit Master Witness" where EVERY SINGLE q >= 5 dividing r - 1
        has h_r(q) != 0 (mod q) simultaneously!
Part B: Cross-prime correlation & independence audit across 40 smooth primes r == 1 (mod 10010)
        (testing simultaneous (5, 7, 11, 13) + all cofactor primes q >= 17), checking empirical
        rates and pairwise joint probabilities against independent (1 - 1/q_i) expectations.
"""
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

# Reuse the exact PARI-verified Manin table builder and cusp evaluator from ss_blitz_389a1!
from ss_blitz_389a1 import INV389, build_manin_table_389, eval_cusp_389, run_gp

OUT_DIR = Path(__file__).resolve().parent


@njit(parallel=True)
def eval_theta_multiprime_389_kernel(
    r: int, g: int, qs: np.ndarray, starts: np.ndarray, ends: np.ndarray, u_starts: np.ndarray, table: np.ndarray, inv389: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Evaluate ONE Mazur-Tate element theta_r on 389a1 and simultaneously extract
    (c0, c1, c2) mod q_k for EVERY prime q_k in qs (all odd primes q_k | r - 1)
    in a SINGLE parallel pass over [0, (r - 1)/2)!
    """
    m = len(qs)
    nchunks = len(starts)
    c0_buf = np.zeros((nchunks, m), dtype=np.int64)
    c1_buf = np.zeros((nchunks, m), dtype=np.int64)
    c2_buf = np.zeros((nchunks, m), dtype=np.int64)
    inv2 = np.empty(m, dtype=np.int64)
    for k in range(m):
        inv2[k] = (qs[k] + 1) // 2

    for tid in prange(nchunks):
        start = starts[tid]
        end = ends[tid]
        if start >= end:
            continue
        u = u_starts[tid]

        js = np.empty(m, dtype=np.int64)
        s0 = np.zeros(m, dtype=np.int64)
        s1 = np.zeros(m, dtype=np.int64)
        s2 = np.zeros(m, dtype=np.int64)
        for k in range(m):
            js[k] = (-start) % qs[k]

        for _ in range(start, end):
            val = eval_cusp_389(u, r, table, inv389)
            if val != 0:
                v2_raw = 2 * val
                for k in range(m):
                    qk = qs[k]
                    jk = js[k]
                    v2 = v2_raw % qk
                    if v2 < 0:
                        v2 += qk
                    s0[k] += v2
                    s1[k] += (jk * v2) % qk
                    b2 = (((jk * (jk - 1)) % qk) * inv2[k]) % qk
                    s2[k] += (b2 * v2) % qk
            u = (u * g) % r
            for k in range(m):
                jk = js[k] - 1
                if jk < 0:
                    jk = qs[k] - 1
                js[k] = jk

        for k in range(m):
            qk = qs[k]
            c0_buf[tid, k] = s0[k] % qk
            c1_buf[tid, k] = s1[k] % qk
            c2_buf[tid, k] = s2[k] % qk

    c0_out = np.zeros(m, dtype=np.int64)
    c1_out = np.zeros(m, dtype=np.int64)
    c2_out = np.zeros(m, dtype=np.int64)
    for k in range(m):
        qk = qs[k]
        c0_out[k] = np.sum(c0_buf[:, k]) % qk
        c1_out[k] = np.sum(c1_buf[:, k]) % qk
        c2_out[k] = np.sum(c2_buf[:, k]) % qk
    return c0_out, c1_out, c2_out


def eval_theta_multiprime_389(
    r: int, g: int, qs: np.ndarray, table: np.ndarray, inv389: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    half = (r - 1) // 2
    nchunks = 64 if half >= 4096 else 1
    starts = np.array([(half * tid) // nchunks for tid in range(nchunks)], dtype=np.int64)
    ends = np.array([(half * (tid + 1)) // nchunks for tid in range(nchunks)], dtype=np.int64)
    u_starts = np.array([pow(g, int(s), r) for s in starts], dtype=np.int64)
    return eval_theta_multiprime_389_kernel(r, g, qs, starts, ends, u_starts, table, inv389)


def find_master_and_batch_primes():
    """Use PARI/GP to find top smooth-conductor Master Witnesses AND 40 smooth primes r == 1 (mod 10010)."""
    gp_code = r"""
run() = {
  my(E = ellinit([0, 1, 1, -2, 0]));
  /* 1. Search r = 1 + k * (2*5*7*11*13*17*19) = 1 + 3233230*k <= 500,000,000 for max distinct primes >= 5! */
  my(base = 2*5*7*11*13*17*19);
  my(cands = List());
  for(k = 1, 155,
    my(r = 1 + base * k);
    if(!isprime(r) || r == 389, next);
    my(fac = factor(r - 1)[,1]);
    my(qs = select(x -> x >= 5 && x != 389, Vec(fac)));
    if(#qs >= 9,
      my(g = lift(znprimroot(r)));
      listput(cands, [#qs, r, g, qs]);
    );
  );
  /* Also specifically check smallest primes divisible by 2*5*7*11*13*17*19*23 = 74364290 (up to k=29: 2156564411 = 1 + 2*5*7*11*13*17*19*23*29!) */
  my(base7 = 74364290);
  for(k = 1, 30,
    my(r = 1 + base7 * k);
    if(!isprime(r), next);
    my(fac = factor(r - 1)[,1]);
    my(qs = select(x -> x >= 5 && x != 389, Vec(fac)));
    my(g = lift(znprimroot(r)));
    listput(cands, [#qs, r, g, qs]);
  );
  /* Sort descending by #qs, then ascending by r */
  my(v = Vec(cands));
  v = vecsort(v, (a, b) -> if(a[1] != b[1], b[1] - a[1], a[2] - b[2]));
  my(seen = Map(), printed = 0);
  for(i = 1, #v,
    my(r = v[i][2]);
    if(mapisdefined(seen, r), next);
    mapput(seen, r, 1);
    printf("MASTER|%d|%d|%d|%s\n", v[i][1], r, v[i][3], Str(v[i][4]));
    printed++;
    if(printed >= 6, break);
  );

  /* 2. First 40 primes r == 1 (mod 2*5*7*11*13 = 10010) for cross-prime correlation audit */
  my(cnt = 0, k = 1);
  while(cnt < 40,
    my(r = 1 + 10010 * k);
    k++;
    if(!isprime(r) || r == 389, next);
    my(fac = factor(r - 1)[,1], qs = select(x -> x >= 5 && x != 389, Vec(fac)), g = lift(znprimroot(r)));
    printf("BATCH|%d|%d|%s\n", r, g, Str(qs));
    cnt++;
  );
};
run();
"""
    lines = run_gp(gp_code)
    masters = []
    batch = []
    for line in lines:
        parts = line.split("|")
        if parts[0] == "MASTER":
            masters.append((int(parts[1]), int(parts[2]), int(parts[3]), json.loads(parts[4])))
        elif parts[0] == "BATCH":
            batch.append((int(parts[1]), int(parts[2]), json.loads(parts[3])))
    return masters, batch


def main():
    t0 = time.time()
    print("=== Step 1: Load & Verify 390-entry Manin Table for 389a1 ===")
    table, checks = build_manin_table_389()
    for a, r, expected in checks:
        assert eval_cusp_389(a, r, table, INV389) == expected
    table_sha = hashlib.sha256(table.tobytes()).hexdigest()
    print(f"  Manin table verified ({len(checks)}/{len(checks)} holdout cusps, SHA-256: {table_sha[:16]}...)")

    masters, batch = find_master_and_batch_primes()
    # Warm up JIT
    _ = eval_theta_multiprime_389(71, 7, np.array([5, 7], dtype=np.int64), table, INV389)

    print(f"\n=== Step 2: Master Witness Hunt (Top {len(masters)} Ultra-Smooth Primes r < 9*10^8) ===")
    master_results = []
    for nq, r, g, qlist in masters:
        tr = time.time()
        qarr = np.array(qlist, dtype=np.int64)
        c0, c1, c2 = eval_theta_multiprime_389(r, g, qarr, table, INV389)
        dt = time.time() - tr
        assert np.all(c0 == 0) and np.all(c1 == 0), f"Lower moment nonzero at r={r}!"
        hits = int(np.count_nonzero(c2))
        exp_hits = sum(1.0 - 1.0 / q for q in qlist)
        per_q = [
            {"q": int(qlist[i]), "h_r_mod_q": int(c2[i]), "certified": bool(c2[i] != 0)}
            for i in range(len(qlist))
        ]
        res = {
            "r": r,
            "g": g,
            "num_primes_ge5": len(qlist),
            "certified_count": hits,
            "expected_independent": round(exp_hits, 3),
            "elapsed_s": round(dt, 3),
            "primes": per_q,
        }
        master_results.append(res)
        cert_qs = [p["q"] for p in per_q if p["certified"]]
        miss_qs = [p["q"] for p in per_q if not p["certified"]]
        print(
            f"  r={r:10d} | {hits:2d}/{len(qlist):2d} primes CERTIFIED (exp {exp_hits:.2f}) in {dt:.2f}s"
            f" | cert={cert_qs} | zero={miss_qs}"
        )

    print(f"\n=== Step 3: Cross-Prime Independence Audit across {len(batch)} Smooth Primes r == 1 (mod 10010) ===")
    core_qs = [5, 7, 11, 13]
    core_hits_matrix = []
    batch_results = []
    total_all_evals = 0
    total_all_hits = 0
    total_all_exp = 0.0
    tb = time.time()
    for r, g, qlist in batch:
        qarr = np.array(qlist, dtype=np.int64)
        c0, c1, c2 = eval_theta_multiprime_389(r, g, qarr, table, INV389)
        assert np.all(c0 == 0) and np.all(c1 == 0)
        qmap = {int(qlist[i]): int(c2[i]) for i in range(len(qlist))}
        core_vec = [1 if qmap[q] != 0 else 0 for q in core_qs]
        core_hits_matrix.append(core_vec)
        hits = int(np.count_nonzero(c2))
        total_all_evals += len(qlist)
        total_all_hits += hits
        total_all_exp += sum(1.0 - 1.0 / q for q in qlist)
        batch_results.append(
            {
                "r": r,
                "g": g,
                "num_primes": len(qlist),
                "certified": hits,
                "h_map": qmap,
            }
        )
    M = np.array(core_hits_matrix, dtype=np.int64)
    print(f"  Completed 40 smooth primes ({total_all_evals} total (r, q) evaluations) in {time.time() - tb:.2f}s")
    print(f"  Overall across ALL {total_all_evals} evaluations: {total_all_hits} nonzero vs {total_all_exp:.2f} expected ({100*total_all_hits/total_all_evals:.1f}% vs {100*total_all_exp/total_all_evals:.1f}%)")
    print("  Marginal nonzero rates on core primes {5, 7, 11, 13} (N = 40 smooth primes):")
    marginals = {}
    for idx, q in enumerate(core_qs):
        obs = int(np.sum(M[:, idx]))
        exp = 40 * (1.0 - 1.0 / q)
        marginals[str(q)] = {"obs": obs, "n": 40, "exp": round(exp, 2)}
        print(f"    q={q:2d}: {obs:2d}/40 ({100*obs/40:5.1f}%) vs expected {exp:5.2f}/40 ({100*(1-1/q):5.1f}%)")

    print("  Pairwise joint nonvanishing rates vs independent (1-1/q1)(1-1/q2):")
    pairwise = {}
    for i in range(len(core_qs)):
        for j in range(i + 1, len(core_qs)):
            q1, q2 = core_qs[i], core_qs[j]
            both = int(np.sum((M[:, i] == 1) & (M[:, j] == 1)))
            exp_both = 40 * (1.0 - 1.0 / q1) * (1.0 - 1.0 / q2)
            # Empirical correlation r_phi
            p1, p2 = np.mean(M[:, i]), np.mean(M[:, j])
            denom = math.sqrt(p1 * (1 - p1) * p2 * (1 - p2))
            phi = (np.mean(M[:, i] * M[:, j]) - p1 * p2) / denom if denom > 0 else 0.0
            pairwise[f"{q1}_{q2}"] = {
                "both_obs": both,
                "both_exp": round(exp_both, 2),
                "phi_corr": round(phi, 4),
            }
            print(f"    ({q1:2d}, {q2:2d}): {both:2d}/40 vs exp {exp_both:5.2f}/40 | phi = {phi:+.3f}")

    # Count all-4 core hits (5,7,11,13 simultaneously nonzero)
    all4_obs = int(np.sum(np.sum(M, axis=1) == 4))
    all4_exp = 40 * math.prod(1.0 - 1.0 / q for q in core_qs)
    print(f"  Simultaneous 4/4 core hits {{5,7,11,13}}: {all4_obs}/40 vs expected {all4_exp:.2f}/40")

    receipt = {
        "curve": "389a1",
        "manin_table_sha256": table_sha,
        "master_witnesses": master_results,
        "batch_summary": {
            "num_smooth_primes": len(batch),
            "total_rq_evals": total_all_evals,
            "total_nonzero": total_all_hits,
            "total_expected": round(total_all_exp, 3),
            "core_marginals": marginals,
            "core_pairwise": pairwise,
            "all4_core_obs": all4_obs,
            "all4_core_exp": round(all4_exp, 3),
        },
        "batch_rows": batch_results,
        "elapsed_s": round(time.time() - t0, 3),
    }
    out_json = OUT_DIR / "master_witness_389a1_results.json"
    raw = (json.dumps(receipt, indent=2) + "\n").encode("utf-8")
    out_json.write_bytes(raw)
    print(f"\nSaved {out_json.name} (SHA-256: {hashlib.sha256(raw).hexdigest()}) in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
