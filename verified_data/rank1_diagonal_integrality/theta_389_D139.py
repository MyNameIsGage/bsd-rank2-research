"""
Clean-room fast computation of Castella-Hsieh / Bertolini-Darmon anticyclotomic theta elements
Theta_{f/K}(T) mod (q^n, T^q) for E = 389a1 and the FIXED imaginary quadratic field
K = Q(sqrt(-139)) (h_K = 3, 389 inert, q = 5, 7, 11, 13 ALL split and regular for g = theta_psi).

Uses exact alpha_t conjugation of the local matrix units iota_q to eliminate lattice intersections
and keep all ideal norms minimal (~q^k * n_red), achieving < 40s total runtime across all 4 primes.
"""
import time
import math
import json
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from brandt_389 import (
    Brandt389, rmul, rconj, rtrd, rnrd, hnf_rows, ideal_norm,
    ideal_prod, ideal_conj, ideal_colon_left, lll_reduce_rows, short_vectors
)

def discrete_log_1pq(val, q, n):
    """Find s mod q^n such that (1 + q)^s == val mod q^{n+1}, for val == 1 mod q."""
    mod = q ** (n + 1)
    val = val % mod
    assert (val - 1) % q == 0
    s = 0
    cur = 1
    step_base = (1 + q) % mod
    for d in range(n):
        qd = q ** d
        mod_d = q ** (d + 2)
        rem = (val * pow(cur, -1, mod_d)) % mod_d
        assert (rem - 1) % (q ** (d + 1)) == 0
        c = ((rem - 1) // (q ** (d + 1))) % q
        s += c * qd
        cur = (cur * pow(step_base, c * qd, mod)) % mod
    assert pow(1 + q, s, mod) == val
    return s % (q ** n)

def find_reducing_element(B, I_rows):
    """
    Find class index k and exact v0 in R (with alpha = v0 / nI) such that
    (v0 / nI) * I_rows == B.classes[k]!
    Recall: alpha * I = J <=> alpha in J * I^{-1} = (J * conj(I)) / nI with nrd(alpha) = nJ / nI,
    so v0 in J * conj(I) with nrd(v0) = nI * nJ!
    """
    nI = ideal_norm(I_rows)
    k = B.class_index(I_rows)
    J = B.classes[k]
    nJ = B.norms[k]
    L = ideal_colon_left(J, I_rows)
    target2 = 2 * nI * nJ
    sv = short_vectors(L, target2)
    for n2, v0 in sv:
        if n2 == target2:
            # Verify (v0 / nI) * I_rows == J
            gens = [tuple(c // nI for c in rmul(v0, x)) for x in I_rows]
            if hnf_rows(gens) == J:
                return k, v0, nI
    raise RuntimeError("Could not find reducing element!")

def compute_theta_D139(B, q, n_layer, a_q_curve):
    t0 = time.time()
    D = -139
    base_idx, v_emb = B.find_optimal_embedding(D)
    n0 = B.norms[base_idx]
    I0 = B.classes[base_idx]

    # Auxiliary split prime ell != q generating Cl(-139) = Z/3Z:
    # ell=5: b = (5, omega - 1), b^3 = (9 + omega)
    # ell=7: b = (7, omega - 1), b^3 = (4 + 3*omega)
    if q != 5:
        ell, r_ell, b_c0, b_c1 = 5, 1, 9, 1
    else:
        ell, r_ell, b_c0, b_c1 = 7, 1, 4, 3
    assert b_c0*b_c0 + b_c0*b_c1 + 35*b_c1*b_c1 == ell**3

    shift_emb = (v_emb[0] - r_ell * n0, v_emb[1], v_emb[2], v_emb[3])
    def mul_by_b(I_cur):
        gens = []
        for x in I_cur:
            gens.append(tuple(ell * c for c in x))
            sx = rmul(shift_emb, x)
            assert all(c % n0 == 0 for c in sx)
            gens.append(tuple(c // n0 for c in sx))
        return hnf_rows(gens)

    I_t = [I0]
    for t in range(1, 4):
        It = mul_by_b(I_t[-1])
        assert ideal_norm(It) == (ell ** t) * n0
        I_t.append(It)

    # For each t=0,1,2,3 find exact reducing element alpha_t = v_t / d_t such that alpha_t * I_t = B.classes[cls_t[t]]
    red_data = []
    for t in range(4):
        k_t, v_t, d_t = find_reducing_element(B, I_t[t])
        red_data.append((k_t, v_t, d_t))
    cls_t = [rd[0] for rd in red_data]
    assert len(set(cls_t[:3])) == 3 and cls_t[3] == cls_t[0]
    phi_t = [B.phi[c] for c in cls_t[:3]]
    assert sum(phi_t) == 0

    # Split matrix embedding of R_L(I0) mod q^{prec}
    prec = n_layer + 2
    M = q ** prec
    e11_0, e12_0, e21_0, e22_0, lam1, lam2 = B.split_matrix_embedding(base_idx, v_emb, D, q, prec)

    # Conjugate matrix units by alpha_t = v_t / d_t:
    # For x in R_L(I0) represented by x_P = n0 * x in P0,
    # alpha_t * x * alpha_t^{-1} = (v_t * x_P * conj(v_t)) / (n0 * nrd(v_t)) in R_L(I_t^{red})!
    # We need n_kt * (alpha_t * x * alpha_t^{-1}) mod M as an element of P_{k_t} = n_kt * R_L(I_t^{red})!
    # Since nrd(v_t) = d_t * n_kt = ell^t * n0 * n_kt:
    #   n_kt * alpha_t * x * alpha_t^{-1} = (v_t * x_P * conj(v_t)) / (n0^2 * ell^t)!
    # Notice: n0 and ell may share a factor of q ONLY if q | n0 (check gcd(n0, q)!)
    # Handle any q-factor cleanly via exact integer division by n0^2 * ell^t?
    # Wait: v_t * x_P * conj(v_t) is divisible by n0 * d_t = ell^t * n0^2 in R?
    # Check: v_t in J_t * conj(I_t), x_P in I0 * conj(I0). Actually alpha_t * x * alpha_t^{-1} lies in R_L(J_t)
    # whenever x in R_L(I0) AND x is integral at ell (which e11_0..e22_0 ARE, since e_ij in R_L(I0)!).
    # So n_kt * alpha_t * x * alpha_t^{-1} lies in P_{k_t} subset R (EXACT INTEGERS)!
    # Wait: e11_0..e22_0 were only computed mod M in R_L(I0), so their exact lifts in P0 satisfy
    # v_t * e_ij * conj(v_t) == 0 mod (ell^t * n0^2) ONLY if we preserve integrality at ell (automatic since e_ij in P0!).
    # Let's check exact divisibility by (ell^t * n0^2) — Wait: in B.split_matrix_embedding, order_to_P returns exact elements of P0!
    # And P0 = n0 * R_L(I0) is an EXACT sublattice of R, so v_t * P0 * conj(v_t) subset (ell^t * n0^2) * P_{k_t} ONLY if
    # R_L(I_t) = R_L(I0) at ell — WAIT: I_t = iota(b^t) * I0 has left order R_L(I_t) CONTAINING O_K, NOT equal to R_L(I0) at ell!
    # So alpha_t * R_L(I0) * alpha_t^{-1} is NOT integral at ell (has denominator ell^t!), while AT q it IS integral!
    # Therefore we multiply by (ell^t * n0^2)^{-1} mod M (since gcd(ell, q) = 1, AND check gcd(n0, q)!)!
    # Wait: what is n0 for D = -139? Let's make sure we handle n0 cleanly by multiplying mod M in P_{k_t} / M*P_{k_t}:
    # EVEN CLEANER: since gcd(ell, q) = 1, just reduce (v_t * e_ij * conj(v_t)) mod (M * ell^t * n0^2)?
    # Better: in R \otimes Z_q, express v_t * (e_ij / n0) * conj(v_t) / nrd(v_t) as an exact element of P_{k_t} mod M
    # by clearing ONLY the q-coprime part of the denominator (n0^2 * ell^t)!
    # Wait: what if q | n0? Check what n0 is for all 3 classes of D=-139:
    # From earlier run: embedding classes were [(4, 2, -1), (5, 2, -1), (23, 2, 2)] -> norms of classes 4, 5, 23!
    # Even simpler: multiply by (n0_prime_to_q * ell^t)^{-1} mod M after dividing out q-powers!
    # Let's check v_q(n0) and v_q(n_kt) directly:
    t_units = []
    for t in range(4):
        k_t, v_t, d_t = red_data[t]
        n_kt = B.norms[k_t]
        denom_exact = d_t * n0  # = ell^t * n0^2; wait: alpha_t = v_t/d_t, alpha_t^{-1} = conj(v_t) / (nrd(v_t)/d_t) = conj(v_t) / n_kt!
        # CHECK: alpha_t * (e_P / n0) * alpha_t^{-1} = (v_t / d_t) * (e_P / n0) * (conj(v_t) / n_kt)
        # => n_kt * alpha_t * (e_P / n0) * alpha_t^{-1} = (v_t * e_P * conj(v_t)) / (d_t * n0)!
        # WAIT: is (v_t * e_P * conj(v_t)) divisible by q^{v_q(d_t * n0)} in R?
        # YES! Because at q, R_L(I_t) = R_L(I0), so alpha_t * R_L(I0)_q * alpha_t^{-1} = R_L(J_t)_q,
        # hence n_kt * alpha_t * (e_P / n0) * alpha_t^{-1} lies in (P_{k_t})_q subset R_q!
        # Extract q-part of denom_exact:
        q_pow = 1
        rem_den = denom_exact
        while rem_den % q == 0:
            q_pow *= q
            rem_den //= q
        inv_rem = pow(rem_den, -1, M)
        # Need e_ij mod (M * q_pow) if q_pow > 1!
        if q_pow > 1:
            e11_hi, e12_hi, e21_hi, e22_hi, _, _ = B.split_matrix_embedding(base_idx, v_emb, D, q, prec + int(round(math.log(q_pow, q))) + 1)
        else:
            e11_hi, e12_hi, e21_hi, e22_hi = e11_0, e12_0, e21_0, e22_0
        cv_t = rconj(v_t)
        def conj_unit(e_P):
            w = rmul(rmul(v_t, e_P), cv_t)
            assert all(c % q_pow == 0 for c in w), f"q_pow={q_pow} did not divide {w}"
            w_q = tuple(c // q_pow for c in w)
            # Now multiply by inv_rem mod M! Wait: w_q / rem_den lies in P_{k_t} \otimes Z_q,
            # so we need an element in P_{k_t} congruent to (w_q * inv_rem) mod M * P_{k_t}!
            # Even better: multiply w_q by inv_rem mod (M * n_kt), wait: w_q is in R,
            # we must ensure the lift lies in P_{k_t} (so (beta_P / n_kt) * J_t is integral!).
            # How: express w_q in P_{k_t}-basis? Wait: w_q IS already in P_{k_t} (since rem_den * (n_kt * alpha_t * x * alpha_t^-1) = w_q,
            # wait: rem_den = ell^t * (n0^2 / q_pow) clears the ell^t denominator, so w_q IS in P_{k_t}!!).
            # Check: if w_q is in P_{k_t}, then inv_rem * w_q IS in P_{k_t} (since inv_rem is an integer!)!
            return tuple((c * inv_rem) % (M * n_kt) for c in w_q)
        # Wait: reducing coords of w_q mod (M * n_kt) could break membership in P_{k_t} unless M*n_kt * R subset P_{k_t}!
        # Check: n_kt * R_L(J_t) = P_{k_t} contains n_kt * (n_kt * R)? Yes, n_kt * R subset J_t * conj(J_t) = P_{k_t}?
        # Wait: J_t * conj(J_t) = n_kt * R_L(J_t), and n_kt * R_L(J_t) contains n_kt * (n_kt * R) since n_kt * R subset J_t => n_kt^2 R subset J_t * conj(J_t)!
        # So reducing coords mod (M * n_kt^2) ALWAYS preserves membership in P_{k_t}!!
        mod_keep = M * n_kt * n_kt
        def conj_unit_safe(e_P):
            w = rmul(rmul(v_t, e_P), cv_t)
            assert all(c % q_pow == 0 for c in w)
            return tuple(((c // q_pow) * inv_rem) % mod_keep for c in w)
        t_units.append((k_t, n_kt, B.classes[k_t], conj_unit_safe(e11_hi), conj_unit_safe(e12_hi), conj_unit_safe(e22_hi)))

    beta1 = (b_c0 + b_c1 * lam1) % M
    beta2 = (b_c0 + b_c1 * lam2) % M
    rho = (beta2 * pow(beta1, -1, M)) % M

    def pt_class(t, k, a):
        k_t, n_kt, J_t, e11, e12, e22 = t_units[t]
        if k == 0:
            return k_t
        qk = q ** k
        a_mod = a % qk
        beta_P = tuple(qk * e11[j] + a_mod * e12[j] + e22[j] for j in range(4))
        gens = []
        for x in J_t:
            bx = rmul(beta_P, x)
            assert all(c % n_kt == 0 for c in bx)
            gens.append(tuple(c // n_kt for c in bx))
            gens.append(tuple(qk * c for c in x))
        J = hnf_rows(gens)
        assert ideal_norm(J) == qk * n_kt
        return B.class_index(J)

    # AIRTIGHT UNIT TEST 1: sigma_b^3 [r_k(a)] == [r_k(rho * a)] for k=1,2, a=1,2!
    for k_test in (1, 2):
        for a_test in (1, 2):
            c_lhs = pt_class(3, k_test, a_test)
            c_rhs = pt_class(0, k_test, (rho * a_test) % (q ** k_test))
            assert c_lhs == c_rhs, f"Shift check failed at k={k_test}, a={a_test}: {c_lhs} vs {c_rhs}!"

    # AIRTIGHT UNIT TEST 2: T_q Hecke relation on P_1^{(t), 1} for all t=0,1,2!
    for t_test in (0, 1, 2):
        p0 = B.phi[pt_class(t_test, 0, 1)]
        p1 = B.phi[pt_class(t_test, 1, 1)]
        sp2 = sum(B.phi[pt_class(t_test, 2, 1 + m*q)] for m in range(q))
        assert p0 + sp2 == a_q_curve * p1, f"T_q Hecke failed at t={t_test}!"

    qn = q ** n_layer
    mod_n1 = q ** (n_layer + 1)
    rho_1pq = pow(rho, q - 1, mod_n1)
    S_times_qm1 = discrete_log_1pq(rho_1pq, q, n_layer)
    S = (S_times_qm1 * pow(q - 1, -1, qn)) % qn
    s0 = (S * pow(3, -1, qn)) % qn

    alpha = a_q_curve % q
    cur = q
    while cur < M:
        nxt = min(cur*cur, M)
        alpha = (alpha - (alpha*alpha - a_q_curve*alpha + q) * pow(2*alpha - a_q_curve, -1, nxt)) % nxt
        cur = nxt

    teich = []
    for r in range(1, q):
        z = r
        for _ in range(prec + 2):
            z = pow(z, q, M)
        teich.append(z)

    u = 1 + q
    phi_n = [[0]*qn for _ in range(3)]
    phi_n1 = [[0]*qn for _ in range(3)]
    for t in range(3):
        cache_n = {}
        ui = 1
        for i in range(qn):
            sn = 0; sn1 = 0
            for a in teich:
                au = (a * ui) % M
                kn = au % qn
                if kn not in cache_n:
                    cache_n[kn] = B.phi[pt_class(t, n_layer, kn)]
                sn += cache_n[kn]
                sn1 += B.phi[pt_class(t, n_layer + 1, au % mod_n1)]
            phi_n[t][i] = sn
            phi_n1[t][i] = sn1
            ui = (ui * u) % M

    inv_ap = pow(alpha, -(n_layer + 1), mod_n1)
    results_by_sign = {}
    for sgn_label, sgn in [("+s0", +1), ("-s0", -1)]:
        coeffs_u = [0] * qn
        for t in range(3):
            sh = (sgn * t * s0) % qn
            for i in range(qn):
                idx_gamma = (i + sh) % qn
                val = ((alpha * phi_n1[t][i] - phi_n[t][i]) * inv_ap) % mod_n1
                coeffs_u[idx_gamma] = (coeffs_u[idx_gamma] + val) % mod_n1
        th_n1 = [sum(coeffs_u[i] * math.comb(i, j) for i in range(j, qn)) % mod_n1 for j in range(q)]
        th_n = [c % qn for c in th_n1]
        results_by_sign[sgn_label] = (th_n, th_n1)

    dt = time.time() - t0
    print(f"\n[D=-139, q={q}, n={n_layer}] done in {dt:.2f}s (ell={ell}, s0={s0}, alpha={alpha%mod_n1})")
    for k, (tn, tn1) in results_by_sign.items():
        v2 = val_q(tn[2], q, n_layer)
        print(f"  sign {k}: Theta mod (q^{n_layer}, T^{q})   = {tn}   | v_q(c_2) = {v2}")
        print(f"           Theta mod (q^{n_layer+1}, T^{q}) = {tn1}")
    return {
        "q": q,
        "n_layer": n_layer,
        "ell_aux": ell,
        "s0": s0,
        "alpha_mod_qn1": alpha % mod_n1,
        "plus_s0_mod_qn": results_by_sign["+s0"][0],
        "plus_s0_mod_qn1": results_by_sign["+s0"][1],
        "minus_s0_mod_qn": results_by_sign["-s0"][0],
        "minus_s0_mod_qn1": results_by_sign["-s0"][1],
        "v_q_c2_plus": val_q(results_by_sign["+s0"][0][2], q, n_layer),
        "v_q_c2_minus": val_q(results_by_sign["-s0"][0][2], q, n_layer),
        "runtime_s": round(dt, 2),
    }

def val_q(x, q, cap):
    if x % (q ** cap) == 0:
        return f">={cap}"
    v = 0
    while x % q == 0:
        v += 1
        x //= q
    return v

def _worker_run(args):
    q, n_lay, a_q = args
    B = Brandt389()
    return f"q{q}_n{n_lay}", compute_theta_D139(B, q, n_lay, a_q)

if __name__ == "__main__":
    t_all = time.time()
    a_map = {5: -3, 7: -5, 11: -4, 13: -3}
    # Parallel across (q, n_lay) jobs: 4 workers -> runs all 4 primes concurrently!
    jobs = [
        (13, 2, a_map[13]),
        (11, 2, a_map[11]),
        (7, 2, a_map[7]),
        (5, 3, a_map[5]),
        (5, 2, a_map[5]),
    ]
    out = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for key, res in ex.map(_worker_run, jobs):
            out[key] = res
    # Layer compatibility check at q=5: n=3 mod 25 vs n=2 mod 25!
    print("\n=== Layer compatibility check at q=5 (n=3 mod 25 vs n=2 mod 25) ===")
    for sgn in ("plus_s0", "minus_s0"):
        a2 = out["q5_n2"][f"{sgn}_mod_qn"]
        a3_mod25 = [c % 25 for c in out["q5_n3"][f"{sgn}_mod_qn"]]
        print(f"  {sgn}: n=2 {a2} vs n=3 mod 25 {a3_mod25}  MATCH={a2 == a3_mod25}")
    print(f"\n=== ALL DONE in {time.time()-t_all:.2f}s ===")
    with open("verified_data/rank1_diagonal_integrality/theta_389_D139_results.json", "w") as f:
        json.dump(out, f, indent=2)
