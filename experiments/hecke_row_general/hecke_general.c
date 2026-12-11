/*
 * Generalized Section 3.4 & 3.5 Hecke-row depth-2 p-adic L-function engine
 * for arbitrary squarefree level N (P^1(Z/NZ), psi(N) cosets).
 *
 * Exports:
 *   1. build_hecke_row_raw: exact integer B_u(y) (u=0..p-1) and B_inf(y) for coset y.
 *   2. finalize_hecke_row: GIL-free C packing of B[0..p-1], H[0..p-1], U, W, Binf
 *      from the packed convolution result, with exact direct Cauchy spot-checks.
 *   3. eval_branch: returns (s({oo, b/p^2}), W(b) mod p) for a single numerator b.
 *   4. block_paired: Section 3.4 paired half-range depth-2 integrator over [first, end).
 *   5. block_raw_moments: Section 3.5 independent full-range raw-moment integrator
 *      over k in [k_first, k_end), a in [1, p-1], using separate discrete-log tables.
 *   6. direct_depth3: exact depth-3 brute-force integrator over (Z/p^3 Z)^x (for small p audit).
 *
 * Overflow safety (audited through p <= 200,000, valid for all p < 2^31):
 *   All modular products modulo Q = p^2 (where Q^2 = p^4 exceeds INT64_MAX for p > 55,108)
 *   use exact 128-bit (__uint128_t) multiplication with freestanding hardware divq reduction
 *   (no libgcc __modti3 dependency under -ffreestanding -nostdlib).
 */
typedef __INT64_TYPE__ i64;
typedef __UINT64_TYPE__ u64;
typedef __INT32_TYPE__ i32;
typedef __UINT32_TYPE__ u32;
typedef __INT8_TYPE__ i8;
typedef unsigned __int128 u128;

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int __stdcall hecke_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

static inline i64 rem_i64(i64 x, i64 m) {
    i64 v = x % m;
    return v < 0 ? v + m : v;
}

static inline i32 rem_i32(i64 x, i32 m) {
    i32 v = (i32)(x % m);
    return v < 0 ? v + m : v;
}

/* Exact (a * b) mod m for 0 <= a, b < m < 2^64 using __uint128_t + x86-64 divq.
 * Because a < m and b < m, high 64 bits of a*b are strictly < m, so divq never traps.
 */
static inline u64 mul_mod_u64(u64 a, u64 b, u64 m) {
    u128 prod = (u128)a * (u128)b;
#if defined(__x86_64__) || defined(_M_X64)
    u64 lo = (u64)prod;
    u64 hi = (u64)(prod >> 64);
    u64 q, r;
    __asm__("divq %4" : "=a"(q), "=d"(r) : "a"(lo), "d"(hi), "rm"(m));
    return r;
#else
    return (u64)(prod % (u128)m);
#endif
}

/* Exact (a_mod * s) mod m for 0 <= a_mod < m and signed s (|s| < m). */
static inline u64 mul_signed_mod_u64(u64 a_mod, i64 s, u64 m) {
    if (s >= 0) {
        return mul_mod_u64(a_mod, (u64)s % m, m);
    }
    u64 r = mul_mod_u64(a_mod, (u64)(-s) % m, m);
    return r == 0 ? 0 : (m - r);
}

/* Exact binomial(n, 2) mod m for 0 <= n < m < 2^64 via __uint128_t. */
static inline u64 binom2_mod_u64(u64 n, u64 m) {
    if (n < 2) return 0;
    u64 x = (n & 1ULL) ? n : (n >> 1);
    u64 y = (n & 1ULL) ? ((n - 1) >> 1) : (n - 1);
    return mul_mod_u64(x, y, m);
}

/* Exact binomial(n, 3) = n(n-1)(n-2)/6 mod m for 0 <= n < m < 2^64 via __uint128_t. */
static inline u64 binom3_mod_u64(u64 n, u64 m) {
    if (n < 3) return 0;
    u64 a = n, b = n - 1, c = n - 2;
    if ((a & 1ULL) == 0) a >>= 1; else b >>= 1;
    if (a % 3 == 0) a /= 3;
    else if (b % 3 == 0) b /= 3;
    else c /= 3;
    return mul_mod_u64(mul_mod_u64(a, b, m), c, m);
}

/* Exact continued-fraction evaluation of s({oo, a/b}) using floor division.
 * If b == 0 (cusp oo), returns 0.
 */
static inline i32 eval_cusp_i64(
    i64 a, i64 b, i32 N,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols
) {
    if (b == 0) return 0;
    if (b < 0) { a = -a; b = -b; }
    i64 prev = 0, older = 1;
    i32 sign = 1, val = 0;
    while (b != 0) {
        i64 q = a / b;
        i64 r = a % b;
        if (r < 0) {
            r += b;
            q -= 1;
        }
        i64 cur = q * prev + older;
        i32 cm = rem_i32(sign * prev, N);
        i32 dm = rem_i32(cur, N);
        i32 y = base_off[cm] + (i32)(((i64)dm * inv_u[cm]) % mod_tab[cm]);
        val += symbols[y];
        older = prev;
        prev = cur;
        sign = -sign;
        a = b;
        b = r;
    }
    return val;
}

/* Build exact integer Hecke row B_u(y) (u=0..p-1) and B_inf(y) for coset y
 * with representative v_y = [va, vb; vc, vd] in SL_2(Z).
 * Also fills b_mod_u64[u] = B_u(y) mod p (for packed convolution) and returns
 * exact integer row sum in *out_row_sum for the integer Hecke identity check.
 */
EXPORT void build_hecke_row_raw(
    i32 p, i32 N,
    i32 va, i32 vb, i32 vc, i32 vd,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols,
    i32 *out_row, i32 *out_inf, u64 *out_b_mod_u64, i64 *out_row_sum
) {
    i64 p64 = (i64)p;
    i64 a64 = (i64)va, b64 = (i64)vb, c64 = (i64)vc, d64 = (i64)vd;
    i64 total = 0;
    for (i32 u = 0; u < p; ++u) {
        i64 u64v = (i64)u;
        i32 s_end = eval_cusp_i64(b64 + u64v * d64, p64 * d64, N, base_off, inv_u, mod_tab, symbols);
        i32 s_beg = eval_cusp_i64(a64 + u64v * c64, p64 * c64, N, base_off, inv_u, mod_tab, symbols);
        i32 v = s_end - s_beg;
        out_row[u] = v;
        total += v;
        out_b_mod_u64[u] = (u64)rem_i32(v, p);
    }
    i32 inf_end = eval_cusp_i64(p64 * b64, d64, N, base_off, inv_u, mod_tab, symbols);
    i32 inf_beg = eval_cusp_i64(p64 * a64, c64, N, base_off, inv_u, mod_tab, symbols);
    *out_inf = inf_end - inf_beg;
    *out_row_sum = total + *out_inf;
}

/* Finalize a single BSDROWS2 row [U, W, Binf, B[0..p-1], H[0..p-1]] from
 * the packed 64-bit convolution output `expanded` (length 2*p), and verify
 * two Cauchy positions s1, s2 against direct O(p) summation. Returns 1 if OK, 0 on mismatch.
 */
EXPORT i32 finalize_hecke_row(
    i32 p, i32 inf_int,
    const u64 *b_mod_u64,
    const u64 *expanded,
    const i32 *inv_p,
    i32 s1, i32 s2,
    u32 *out_row_u32
) {
    u64 p_u64 = (u64)p;
    u64 U = 0, W = 0;
    for (i32 u = 0; u < p; ++u) {
        u64 bv = b_mod_u64[u];
        U += bv;
        W += (u64)u * bv % p_u64;
        out_row_u32[3 + u] = (u32)bv;
        u64 hv = (expanded[u] % p_u64 + expanded[p + u] % p_u64) % p_u64;
        out_row_u32[3 + p + u] = (u32)hv;
    }
    out_row_u32[0] = (u32)(U % p_u64);
    out_row_u32[1] = (u32)(W % p_u64);
    out_row_u32[2] = (u32)rem_i32(inf_int, p);

    /* Direct O(p) Cauchy verification at s1 and s2 */
    i32 spots[2] = { s1, s2 };
    for (int idx = 0; idx < 2; ++idx) {
        i32 s = spots[idx];
        u64 direct = 0;
        for (i32 u = 0; u < p; ++u) {
            i32 diff = u - s;
            if (diff < 0) diff += p;
            if (diff != 0) {
                direct = (direct + b_mod_u64[u] * (u64)inv_p[diff]) % p_u64;
            }
        }
        if ((u32)direct != out_row_u32[3 + p + s]) {
            return 0;
        }
    }
    return 1;
}

/* Evaluate both s({oo, n/d}) and the weighted Hecke sum W(n/d) mod p
 * for arbitrary squarefree level N.
 */
static inline void evaluate_general(
    i64 n, i64 d, i32 p, i32 N,
    const i32 *inv_p,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    i32 results[2]
) {
    i64 a = 1, c = 0, old_a = 0, old_c = 1;
    i32 sign = 1;
    i32 plain = 0;
    i64 weighted = 0;
    const i64 stride = (i64)3 + 2 * (i64)p;

    while (d != 0) {
        i64 q = n / d;
        i64 r = n % d;
        i64 b = q * a + old_a;
        i64 f = q * c + old_c;

        /* g = [sign*a, b; sign*c, f] in SL_2(Z) */
        i32 cm = rem_i32(sign * c, N);
        i32 dm = rem_i32(f, N);
        i32 y = base_off[cm] + (i32)(((i64)dm * inv_u[cm]) % mod_tab[cm]);
        plain += symbols[y];

        /* Reduce g mod p, then h = g * v_y^{-1} mod p */
        i64 g00 = rem_i32(sign * a, p);
        i64 g01 = rem_i32(b, p);
        i64 g10 = rem_i32(sign * c, p);
        i64 g11 = rem_i32(f, p);

        const i32 *vi = v_invs_mod_p + 4 * y;
        i32 A = (i32)((g00 * vi[0] + g01 * vi[2]) % p);
        i32 B = (i32)((g00 * vi[1] + g01 * vi[3]) % p);
        i32 C = (i32)((g10 * vi[0] + g11 * vi[2]) % p);
        i32 D = (i32)((g10 * vi[1] + g11 * vi[3]) % p);

        const u32 *row = rows + (i64)y * stride;
        if (C == 0) {
            i64 num = (i64)A * (i64)row[1] - (i64)B * (i64)row[0];
            weighted += rem_i32(num, p) * (i64)inv_p[D] % p;
        } else {
            i32 ci = inv_p[C];
            i32 pole = (i32)(((i64)D * ci) % p);
            i64 s_sum = (i64)row[0] + (i64)row[2] - (i64)row[3 + pole];
            i64 term = ((i64)A * ci % p) * rem_i32(s_sum, p)
                     + ((i64)ci * ci % p) * (i64)row[3 + p + pole];
            weighted -= term % p;
        }

        old_a = a; old_c = c;
        a = b; c = f;
        sign = -sign;
        n = d; d = r;
    }

    results[0] = plain;
    results[1] = rem_i32(weighted, p);
}

EXPORT void eval_branch(
    i64 numerator, i32 p, i32 N,
    const i32 *inv_p,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    i32 results[2]
) {
    evaluate_general(
        numerator, (i64)p * (i64)p, p, N,
        inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, results
    );
}

/* Section 3.4 paired half-range depth-2 integrator over b in [first, end).
 * Outputs out[0] = coarse mod p^2, out[1] = correction mod p, out[2] = (coarse + p*correction) mod p^2.
 */
EXPORT void block_paired(
    i64 first, i64 end, i32 p, i32 N,
    const i32 *inv_p,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    const i32 *teich1, const i32 *teich2,
    const i32 *parent,
    i64 alpha_inv_mod_p2,
    i64 out[3]
) {
    const u64 Q = (u64)p * (u64)p;
    const i32 half = (p + 1) / 2;
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const i64 ia3_p = (i64)(ia3 % (u64)p);

    i32 a = (i32)(first % p);
    i64 digit = first / p;
    u64 coarse_total = 0;
    i64 corr_total = 0;

    for (i64 b = first; b < end; ++b) {
        if (a != 0) {
            i32 val[2];
            evaluate_general(
                b, (i64)Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            i32 j = rem_i32((digit - teich1[a]) * inv_p[a], p);
            i64 carry = ((i64)teich1[a] + (i64)a * j - digit) / p;
            i64 j_binom_p = ((i64)j * (j - 1) / 2) % p;
            i64 second = (i64)teich2[a] + (i64)teich1[a] * j
                       + (i64)a * j_binom_p + carry;
            i32 h = rem_i32(-(second % p) * inv_p[a], p);
            u64 log_idx = (u64)j + (u64)p * (u64)h;
            u64 binom = binom2_mod_u64(log_idx, Q);
            u64 t_a = mul_signed_mod_u64(ia2, (i64)val[0], Q);
            u64 t_b = mul_signed_mod_u64(ia3, (i64)parent[a], Q);
            u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);
            u64 prod = mul_mod_u64(binom, mass, Q);
            coarse_total += prod;
            if (coarse_total >= Q) coarse_total -= Q;

            i64 jm = rem_i32((i64)j - half, p);
            corr_total = (corr_total + (((ia3_p * jm) % p) * inv_p[a] % p) * val[1]) % p;
        }
        if (++a == p) {
            a = 0;
            ++digit;
        }
    }

    out[0] = (i64)(coarse_total % Q);
    out[1] = rem_i32(corr_total, p);
    out[2] = (i64)((coarse_total + (u64)p * (u64)out[1]) % Q);
}

/* Helper for Section 3.5 independent raw-moment integrator:
 * log(1 + p*h) / log(1 + p) mod p^2.
 */
static inline u64 log_step_mod_p2(u64 h, i32 p, u64 Q) {
    i64 low = (i64)(h % (u64)p);
    i64 half = (p + 1) / 2;
    i64 delta = rem_i32(((1 - low) * low % p) * half, p);
    return (h + (u64)p * (u64)delta) % Q;
}

/* Section 3.5 independent full-range raw-moment integrator over k in [k_first, k_end),
 * a in [1, p-1], b = k*p + a (NO half-range pairing assumed!).
 */
EXPORT void block_raw_moments(
    i32 k_first, i32 k_end, i32 p, i32 N,
    const i32 *inv_p,
    const i64 *inv_q,
    const i64 *base_log,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    const i32 *parent,
    i64 alpha_inv_mod_p2,
    i64 out[4]
) {
    const u64 Q = (u64)p * (u64)p;
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const i64 ia3_p = (i64)(ia3 % (u64)p);

    u64 m1 = 0, m2 = 0;
    i64 w1 = 0, w2 = 0;
    for (i32 k = k_first; k < k_end; ++k) {
        i64 kp = (i64)k * (i64)p;
        for (i32 a = 1; a < p; ++a) {
            i64 b = kp + a;
            i32 val[2];
            evaluate_general(
                b, (i64)Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            u64 h_arg = mul_mod_u64((u64)k, (u64)inv_q[a], Q);
            u64 step = log_step_mod_p2(h_arg, p, Q);
            u64 j = (u64)base_log[a] + step;
            if (j >= Q) j -= Q;

            u64 t_a = mul_signed_mod_u64(ia2, (i64)val[0], Q);
            u64 t_b = mul_signed_mod_u64(ia3, (i64)parent[a], Q);
            u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);

            u64 term1 = mul_mod_u64(mass, j, Q);
            m1 += term1;
            if (m1 >= Q) m1 -= Q;

            u64 j2 = mul_mod_u64(j, j, Q);
            u64 term2 = mul_mod_u64(mass, j2, Q);
            m2 += term2;
            if (m2 >= Q) m2 -= Q;

            i64 corr = ((ia3_p * inv_p[a]) % p) * val[1] % p;
            w1 = (w1 + corr) % p;
            w2 = (w2 + 2 * (i64)(j % (u64)p) * corr) % p;
        }
    }
    out[0] = (i64)(m1 % Q);
    out[1] = (i64)(m2 % Q);
    out[2] = rem_i32(w1, p);
    out[3] = rem_i32(w2, p);
}

/* Direct depth-3 brute-force integrator over all x in (Z/p^3 Z)^x (for small-p audit).
 * Uses zero Hecke-row cache — pure modular symbol sums!
 */
EXPORT void direct_depth3(
    i32 p, i32 N,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols,
    const i64 *exponent_table,
    i64 alpha_inv_mod_p2,
    i64 out[2]
) {
    const u64 Q = (u64)p * (u64)p;
    const i64 M3 = (i64)Q * (i64)p;
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const u64 ia4 = mul_mod_u64(ia3, ai, Q);

    u64 m1 = 0, m2 = 0;
    for (i64 x = 1; x < M3; ++x) {
        if (x % p == 0) continue;
        i32 s3 = eval_cusp_i64(x, M3, N, base_off, inv_u, mod_tab, symbols);
        i32 s2 = eval_cusp_i64(x % (i64)Q, (i64)Q, N, base_off, inv_u, mod_tab, symbols);
        u64 t_a = mul_signed_mod_u64(ia3, (i64)s3, Q);
        u64 t_b = mul_signed_mod_u64(ia4, (i64)s2, Q);
        u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);
        u64 e = (u64)exponent_table[x];
        m1 = (m1 + mul_mod_u64(mass, e, Q)) % Q;
        m2 = (m2 + mul_mod_u64(mass, mul_mod_u64(e, e, Q), Q)) % Q;
    }
    out[0] = (i64)(m1 % Q);
    out[1] = (i64)(m2 % Q);
}

/* ============================================================================
 * RANK-3 (c_3 mod p^2) INTEGRATORS (RC-4 Lemma 3.1 + Section 3.5 Raw Moments)
 * ============================================================================ */

/* Section 3.4 paired half-range depth-2 integrator for c_3 (rank 3) over b in [first, end).
 * Swaps only the two Lemma 3.1 weights:
 *   F_3(y)  = binom(y, 3) = y(y-1)(y-2)/6 (mod p^2, via __uint128_t + divq)
 *   F_3'(y) = (3y^2 - 6y + 2)/6 (mod p)
 * Outputs out[0] = coarse mod p^2, out[1] = correction mod p, out[2] = (coarse + p*correction) mod p^2.
 */
EXPORT void block_paired_r3(
    i64 first, i64 end, i32 p, i32 N,
    const i32 *inv_p,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    const i32 *teich1, const i32 *teich2,
    const i32 *parent,
    i64 alpha_inv_mod_p2,
    i64 out[3]
) {
    const u64 Q = (u64)p * (u64)p;
    const i64 inv6_p = (i64)inv_p[6 % p];
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const i64 ia3_p = (i64)(ia3 % (u64)p);

    i32 a = (i32)(first % p);
    i64 digit = first / p;
    u64 coarse_total = 0;
    i64 corr_total = 0;

    for (i64 b = first; b < end; ++b) {
        if (a != 0) {
            i32 val[2];
            evaluate_general(
                b, (i64)Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            i32 j = rem_i32((digit - teich1[a]) * inv_p[a], p);
            i64 carry = ((i64)teich1[a] + (i64)a * j - digit) / p;
            i64 j_binom_p = ((i64)j * (j - 1) / 2) % p;
            i64 second = (i64)teich2[a] + (i64)teich1[a] * j
                       + (i64)a * j_binom_p + carry;
            i32 h = rem_i32(-(second % p) * inv_p[a], p);
            u64 log_idx = (u64)j + (u64)p * (u64)h;
            u64 binom3 = binom3_mod_u64(log_idx, Q);
            u64 t_a = mul_signed_mod_u64(ia2, (i64)val[0], Q);
            u64 t_b = mul_signed_mod_u64(ia3, (i64)parent[a], Q);
            u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);
            u64 prod = mul_mod_u64(binom3, mass, Q);
            coarse_total += prod;
            if (coarse_total >= Q) coarse_total -= Q;

            i64 j64 = (i64)j;
            i64 f3p_num = rem_i32(3 * j64 * j64 - 6 * j64 + 2, p);
            i64 f3p = (f3p_num * inv6_p) % p;
            corr_total = (corr_total + (((ia3_p * f3p) % p) * inv_p[a] % p) * val[1]) % p;
        }
        if (++a == p) {
            a = 0;
            ++digit;
        }
    }

    out[0] = (i64)(coarse_total % Q);
    out[1] = rem_i32(corr_total, p);
    out[2] = (i64)((coarse_total + (u64)p * (u64)out[1]) % Q);
}

/* Section 3.5 independent full-range raw-moment integrator for rank 3 (M_1, M_2, M_3 mod p^2).
 * Outputs:
 *   out[0..2] = base (m1, m2, m3) mod p^2
 *   out[3..5] = corr (w1, w2, w3) mod p
 */
EXPORT void block_raw_moments_r3(
    i32 k_first, i32 k_end, i32 p, i32 N,
    const i32 *inv_p,
    const i64 *inv_q,
    const i64 *base_log,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *v_invs_mod_p,
    const i32 *symbols,
    const u32 *rows,
    const i32 *parent,
    i64 alpha_inv_mod_p2,
    i64 out[6]
) {
    const u64 Q = (u64)p * (u64)p;
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const i64 ia3_p = (i64)(ia3 % (u64)p);

    u64 m1 = 0, m2 = 0, m3 = 0;
    i64 w1 = 0, w2 = 0, w3 = 0;
    for (i32 k = k_first; k < k_end; ++k) {
        i64 kp = (i64)k * (i64)p;
        for (i32 a = 1; a < p; ++a) {
            i64 b = kp + a;
            i32 val[2];
            evaluate_general(
                b, (i64)Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            u64 h_arg = mul_mod_u64((u64)k, (u64)inv_q[a], Q);
            u64 step = log_step_mod_p2(h_arg, p, Q);
            u64 j = (u64)base_log[a] + step;
            if (j >= Q) j -= Q;

            u64 t_a = mul_signed_mod_u64(ia2, (i64)val[0], Q);
            u64 t_b = mul_signed_mod_u64(ia3, (i64)parent[a], Q);
            u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);

            u64 term1 = mul_mod_u64(mass, j, Q);
            m1 += term1;
            if (m1 >= Q) m1 -= Q;

            u64 j2 = mul_mod_u64(j, j, Q);
            u64 term2 = mul_mod_u64(mass, j2, Q);
            m2 += term2;
            if (m2 >= Q) m2 -= Q;

            u64 j3 = mul_mod_u64(j2, j, Q);
            u64 term3 = mul_mod_u64(mass, j3, Q);
            m3 += term3;
            if (m3 >= Q) m3 -= Q;

            i64 jp = (i64)(j % (u64)p);
            i64 corr = ((ia3_p * inv_p[a]) % p) * val[1] % p;
            w1 = (w1 + corr) % p;
            w2 = (w2 + 2 * jp % p * corr) % p;
            w3 = (w3 + (3 * jp % p * jp % p) * corr) % p;
        }
    }
    out[0] = (i64)(m1 % Q);
    out[1] = (i64)(m2 % Q);
    out[2] = (i64)(m3 % Q);
    out[3] = rem_i32(w1, p);
    out[4] = rem_i32(w2, p);
    out[5] = rem_i32(w3, p);
}

/* Direct depth-3 brute-force integrator for rank 3 (M_0, M_1, M_2, M_3 mod p^2).
 * Zero Hecke-row cache — pure modular symbol sums over (Z/p^3 Z)^x!
 */
EXPORT void direct_depth3_r3(
    i32 p, i32 N,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols,
    const i64 *exponent_table,
    i64 alpha_inv_mod_p2,
    i64 out[4]
) {
    const u64 Q = (u64)p * (u64)p;
    const i64 M3 = (i64)Q * (i64)p;
    const u64 ai = (u64)alpha_inv_mod_p2;
    const u64 ia2 = mul_mod_u64(ai, ai, Q);
    const u64 ia3 = mul_mod_u64(ia2, ai, Q);
    const u64 ia4 = mul_mod_u64(ia3, ai, Q);

    u64 m0 = 0, m1 = 0, m2 = 0, m3 = 0;
    for (i64 x = 1; x < M3; ++x) {
        if (x % p == 0) continue;
        i32 s3 = eval_cusp_i64(x, M3, N, base_off, inv_u, mod_tab, symbols);
        i32 s2 = eval_cusp_i64(x % (i64)Q, (i64)Q, N, base_off, inv_u, mod_tab, symbols);
        u64 t_a = mul_signed_mod_u64(ia3, (i64)s3, Q);
        u64 t_b = mul_signed_mod_u64(ia4, (i64)s2, Q);
        u64 mass = (t_a >= t_b) ? (t_a - t_b) : (Q - t_b + t_a);
        u64 e = (u64)exponent_table[x];
        u64 e2 = mul_mod_u64(e, e, Q);
        u64 e3 = mul_mod_u64(e2, e, Q);
        m0 = (m0 + mass) % Q;
        m1 = (m1 + mul_mod_u64(mass, e, Q)) % Q;
        m2 = (m2 + mul_mod_u64(mass, e2, Q)) % Q;
        m3 = (m3 + mul_mod_u64(mass, e3, Q)) % Q;
    }
    out[0] = (i64)(m0 % Q);
    out[1] = (i64)(m1 % Q);
    out[2] = (i64)(m2 % Q);
    out[3] = (i64)(m3 % Q);
}
