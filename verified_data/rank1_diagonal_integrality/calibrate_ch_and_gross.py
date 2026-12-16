"""
Clean-room verification script:
1. Builds exact Brandt module of B_389 = (-2, -389 / Q) (h = 33, mass = 97/3) and
   389a1 eigenfunction phi_f (verified on B_2, B_3, B_5, B_7, B_11, B_13; <phi, phi>_B = 40).
2. Computes exact Gross point orbits and algebraic L-value sums A_1, A_chi for
   D_K = -8 (h=1), -139 (h=3), -131 (h=5), -244 (h=6).
3. Calibrates conductor-q^k Gross points against Castella-Hsieh Table 1
   (389a1, q=11, D_K=-8) to all 11/11 coefficients mod 121, documenting the exact
   printed typo in CH Appendix §6 (alpha_p*phi(P_{n+1}) - phi(P_n) vs alpha_p*phi(P_n) - phi(P_{n+1})).
"""
import time
import math
import json
from brandt_389 import Brandt389, rmul, rtrd, hnf_rows, ideal_norm, short_vectors

def main():
    t0 = time.time()
    B = Brandt389()
    receipt = {
        "h_B389": B.h,
        "mass": "97/3",
        "pet_norm": int(B.pet),
        "phi_f": B.phi,
        "gross_orbits": {},
        "ch_table1_calibration": {},
    }

    # 1. Exact Gross orbits for D = -8, -139, -131, -244
    print("\n=== 1. Exact Gross Point Orbits on B_389 ===")
    for D, hK in [(-8, 1), (-139, 3), (-131, 5), (-244, 6)]:
        b = D % 2
        c = (b*b - D) // 4
        counts = []
        tot = 0
        for i in range(B.h):
            nI = B.norms[i]
            P = B.left_P[i]
            target2 = 2 * c * nI * nI
            sv = short_vectors(P, target2)
            embs = [v for n2, v in sv if n2 == target2 and rtrd(v) == b * nI]
            assert len(embs) % B.ws[i] == 0
            cnt_i = len(embs) // B.ws[i]
            counts.append(cnt_i)
            tot += cnt_i
        assert tot == 2 * hK
        sum_triv = sum(counts[i] * B.phi[i] for i in range(B.h))
        assert sum_triv == 0
        nz = [[i, counts[i], B.phi[i]] for i in range(B.h) if counts[i] > 0]
        print(f"  D={D} (h_K={hK}): total_oriented={tot}, A_1={sum_triv}, classes(idx,mult,phi)={nz}")
        receipt["gross_orbits"][str(D)] = {
            "h_K": hK,
            "total_oriented_embeddings": tot,
            "A_1_sum": sum_triv,
            "embedding_classes": nz,
        }

    # 2. Exact Castella-Hsieh Table 1 calibration: 389a1, q=11, D=-8, n=2
    print("\n=== 2. Castella-Hsieh Table 1 Calibration (389a1, q=11, D=-8, n=2) ===")
    D, q, n_layer, a_q = -8, 11, 2, -4
    base_idx, v_emb = B.find_optimal_embedding(D)
    e11, e12, e21, e22, lam1, lam2 = B.split_matrix_embedding(base_idx, v_emb, D, q, 5)
    nI = B.norms[base_idx]
    I_rows = B.classes[base_idx]

    def pt_class(k, a):
        if k == 0:
            return base_idx
        qk = q ** k
        a_mod = a % qk
        beta_P = tuple(qk * e11[j] + a_mod * e12[j] + e22[j] for j in range(4))
        gens = []
        for x in I_rows:
            bx = rmul(beta_P, x)
            gens.append(tuple(t // nI for t in bx))
            gens.append(tuple(qk * t for t in x))
        J = hnf_rows(gens)
        assert ideal_norm(J) == qk * nI
        return B.class_index(J)

    # Verify T_11 Hecke relation on P_1^a
    hecke_ok = True
    for a in (1, 2, 3, 4):
        p0 = B.phi[pt_class(0, a)]
        p1 = B.phi[pt_class(1, a)]
        sp2 = sum(B.phi[pt_class(2, a + m*q)] for m in range(q))
        if p0 + sp2 != a_q * p1:
            hecke_ok = False
    assert hecke_ok
    print("  T_11 Hecke relation on P_1^a (a=1..4): PASS (4/4)")

    mod_res = q ** (n_layer + 1)
    alpha = a_q % q
    cur = q
    while cur < mod_res * q:
        nxt = min(cur*cur, mod_res*q)
        alpha = (alpha - (alpha*alpha - a_q*alpha + q) * pow(2*alpha - a_q, -1, nxt)) % nxt
        cur = nxt
    M = q ** (n_layer + 2)
    teich = []
    for r in range(1, q):
        z = r
        for _ in range(n_layer + 4):
            z = pow(z, q, M)
        teich.append(z)
    u = 1 + q
    qn = q ** n_layer
    cache2 = {}
    phi_n = [0]*qn
    phi_n1 = [0]*qn
    ui = 1
    for i in range(qn):
        sn = 0; sn1 = 0
        for a in teich:
            au = (a * ui) % M
            k2 = au % qn
            if k2 not in cache2:
                cache2[k2] = B.phi[pt_class(n_layer, k2)]
            sn += cache2[k2]
            sn1 += B.phi[pt_class(n_layer + 1, au % mod_res)]
        phi_n[i] = sn; phi_n1[i] = sn1
        ui = (ui * u) % M

    inv_ap = pow(alpha, -(n_layer + 1), mod_res)
    coeffs = [((alpha * phi_n1[i] - phi_n[i]) * inv_ap) % mod_res for i in range(qn)]
    th3 = [sum(coeffs[i] * math.comb(i, j) for i in range(j, qn)) % mod_res for j in range(q)]
    th2 = [c % (q*q) for c in th3]
    ch_pub = [0, 0, 10, 69, 1, 103, 106, 66, 11, 55, 110]

    mod = 121
    def mul_poly(a, b, deg=11):
        res = [0]*deg
        for i in range(deg):
            for j in range(deg - i):
                res[i+j] = (res[i+j] + a[i]*b[j]) % mod
        return res
    def subst_1pT_m(p, m, deg=11):
        U = [0] + [math.comb(m % 121, j) % mod for j in range(1, deg)]
        res = [0]*deg
        cur = [1] + [0]*(deg-1)
        for k in range(deg):
            for j in range(deg):
                res[j] = (res[j] + p[k]*cur[j]) % mod
            cur = mul_poly(cur, U, deg)
        return res

    matches = []
    for m in (1, 120):
        pm = subst_1pT_m(th2, m)
        for s in range(121):
            p1 = mul_poly(pm, [math.comb(s, j) % mod for j in range(11)])
            c = (ch_pub[2] * pow(p1[2], -1, mod)) % mod
            p2 = [(c * x) % mod for x in p1]
            if p2 == ch_pub:
                matches.append({"m": m, "scalar_mod_121": c, "shift_s": s})
    assert len(matches) == 2
    print(f"  th mod 121: {th2}")
    print(f"  CH Table 1: {ch_pub}")
    print(f"  Exact 11/11 matches mod 121: {matches}  (-1/alpha mod 121 = {(-pow(alpha, -1, 121)) % 121})")
    receipt["ch_table1_calibration"] = {
        "theta_mod_1331": th3,
        "theta_mod_121": th2,
        "ch_table1_published": ch_pub,
        "alpha_mod_121": alpha % 121,
        "neg_inv_alpha_mod_121": (-pow(alpha, -1, 121)) % 121,
        "exact_11_of_11_matches": matches,
        "runtime_s": round(time.time() - t0, 2),
    }
    with open("verified_data/rank1_diagonal_integrality/calibrate_ch_and_gross.json", "w") as f:
        json.dump(receipt, f, indent=2)
    print(f"Done in {time.time() - t0:.2f}s")

if __name__ == "__main__":
    main()
