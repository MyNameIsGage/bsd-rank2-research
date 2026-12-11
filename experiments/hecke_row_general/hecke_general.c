/*
 * Generalized Section 3.4 & 3.5 Hecke-row depth-2 p-adic L-function engine
 * for arbitrary squarefree level N (P^1(Z/NZ), psi(N) cosets).
 *
 * Exports:
 *   1. build_hecke_row_raw: exact integer B_u(y) (u=0..p-1) and B_inf(y) for coset y.
 *   2. eval_branch: returns (s({oo, b/p^2}), W(b) mod p) for a single numerator b.
 *   3. block_paired: Section 3.4 paired half-range depth-2 integrator over [first, end).
 *   4. block_raw_moments: Section 3.5 independent full-range raw-moment integrator
 *      over k in [k_first, k_end), a in [1, p-1], using separate discrete-log tables.
 *   5. direct_depth3: exact depth-3 brute-force integrator over (Z/p^3 Z)^x (for small p audit).
 *
 * Uses 64-bit arithmetic for p^2, log indices, and accumulators, and uint32 for the
 * BSDROWS2 row table (supporting primes up to > 10^6 without overflow).
 */
typedef __INT64_TYPE__ i64;
typedef __INT32_TYPE__ i32;
typedef __UINT32_TYPE__ u32;
typedef __INT8_TYPE__ i8;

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
 *   B_u(y)   = s({oo, (vb + u*vd)/(p*vd)}) - s({oo, (va + u*vc)/(p*vc)})
 *   B_inf(y) = s({oo, (p*vb)/vd})          - s({oo, (p*va)/vc})
 */
EXPORT void build_hecke_row_raw(
    i32 p, i32 N,
    i32 va, i32 vb, i32 vc, i32 vd,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols,
    i32 *out_row, i32 *out_inf
) {
    i64 p64 = (i64)p;
    i64 a64 = (i64)va, b64 = (i64)vb, c64 = (i64)vc, d64 = (i64)vd;
    for (i32 u = 0; u < p; ++u) {
        i64 u64 = (i64)u;
        i32 s_end = eval_cusp_i64(b64 + u64 * d64, p64 * d64, N, base_off, inv_u, mod_tab, symbols);
        i32 s_beg = eval_cusp_i64(a64 + u64 * c64, p64 * c64, N, base_off, inv_u, mod_tab, symbols);
        out_row[u] = s_end - s_beg;
    }
    i32 inf_end = eval_cusp_i64(p64 * b64, d64, N, base_off, inv_u, mod_tab, symbols);
    i32 inf_beg = eval_cusp_i64(p64 * a64, c64, N, base_off, inv_u, mod_tab, symbols);
    *out_inf = inf_end - inf_beg;
}

/* Evaluate both s({oo, n/d}) and the weighted Hecke sum W(n/d) mod p
 * for arbitrary squarefree level N.
 *   v_invs_mod_p[4*y + 0..3] = (alpha_y, beta_y, gamma_y, delta_y) = v_y^{-1} mod p.
 *   rows layout: row y starts at rows + y * (3 + 2*p), containing:
 *     [0] = U = sum B_u mod p
 *     [1] = W = sum u*B_u mod p
 *     [2] = B_inf mod p
 *     [3 .. 3+p-1]   = B[0 .. p-1] mod p
 *     [3+p .. 3+2p-1]= H[0 .. p-1] mod p, where H[s] = sum_{u != s} B_u / (u - s) mod p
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
    const i64 Q = (i64)p * (i64)p;
    const i32 half = (p + 1) / 2;
    const i64 ia2 = (alpha_inv_mod_p2 * alpha_inv_mod_p2) % Q;
    const i64 ia3 = (ia2 * alpha_inv_mod_p2) % Q;
    const i64 ia3_p = ia3 % p;

    i32 a = (i32)(first % p);
    i64 digit = first / p;
    i64 coarse_total = 0;
    i64 corr_total = 0;

    for (i64 b = first; b < end; ++b) {
        if (a != 0) {
            i32 val[2];
            evaluate_general(
                b, Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            i32 j = rem_i32((digit - teich1[a]) * inv_p[a], p);
            i64 carry = ((i64)teich1[a] + (i64)a * j - digit) / p;
            i64 second = (i64)teich2[a] + (i64)teich1[a] * j
                       + (i64)a * ((i64)j * (j - 1) / 2) + carry;
            i32 h = rem_i32(-(second % p) * inv_p[a], p);
            i64 log_idx = (i64)j + (i64)p * h;
            i64 binom = (log_idx * (log_idx - 1) / 2) % Q;
            i64 mass = rem_i64(ia2 * val[0] - ia3 * parent[a], Q);
            coarse_total = (coarse_total + (binom * mass) % Q) % Q;

            i64 jm = rem_i32((i64)j - half, p);
            corr_total = (corr_total + (((ia3_p * jm) % p) * inv_p[a] % p) * val[1]) % p;
        }
        if (++a == p) {
            a = 0;
            ++digit;
        }
    }

    out[0] = rem_i64(coarse_total, Q);
    out[1] = rem_i32(corr_total, p);
    out[2] = rem_i64(out[0] + (i64)p * out[1], Q);
}

/* Helper for Section 3.5 independent raw-moment integrator:
 * log(1 + p*h) / log(1 + p) mod p^2.
 */
static inline i64 log_step_mod_p2(i64 h, i32 p, i64 Q) {
    i64 low = rem_i32(h, p);
    i64 half = (p + 1) / 2;
    i64 delta = rem_i32((1 - low) * low % p * half, p);
    return rem_i64(h + (i64)p * delta, Q);
}

/* Section 3.5 independent full-range raw-moment integrator over k in [k_first, k_end),
 * a in [1, p-1], b = k*p + a (NO half-range pairing assumed!).
 * Uses completely separate discrete-log decomposition:
 *   j(k*p + a) = base_log[a] + log_step(k * inv_q[a] mod p^2) mod p^2.
 * Outputs:
 *   out[0] = base_m1 mod p^2,  out[1] = base_m2 mod p^2,
 *   out[2] = corr_w1 mod p,    out[3] = corr_w2 mod p.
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
    const i64 Q = (i64)p * (i64)p;
    const i64 ia2 = (alpha_inv_mod_p2 * alpha_inv_mod_p2) % Q;
    const i64 ia3 = (ia2 * alpha_inv_mod_p2) % Q;
    const i64 ia3_p = ia3 % p;

    i64 m1 = 0, m2 = 0, w1 = 0, w2 = 0;
    for (i32 k = k_first; k < k_end; ++k) {
        i64 kp = (i64)k * (i64)p;
        for (i32 a = 1; a < p; ++a) {
            i64 b = kp + a;
            i32 val[2];
            evaluate_general(
                b, Q, p, N,
                inv_p, base_off, inv_u, mod_tab, v_invs_mod_p, symbols, rows, val
            );
            i64 step = log_step_mod_p2(((i64)k * inv_q[a]) % Q, p, Q);
            i64 j = (base_log[a] + step) % Q;
            i64 mass = rem_i64(ia2 * val[0] - ia3 * parent[a], Q);
            m1 = (m1 + (mass * j) % Q) % Q;
            m2 = (m2 + (mass * ((j * j) % Q)) % Q) % Q;

            i64 corr = ((ia3_p * inv_p[a]) % p) * val[1] % p;
            w1 = (w1 + corr) % p;
            w2 = (w2 + 2 * (j % p) * corr) % p;
        }
    }
    out[0] = rem_i64(m1, Q);
    out[1] = rem_i64(m2, Q);
    out[2] = rem_i32(w1, p);
    out[3] = rem_i32(w2, p);
}

/* Direct depth-3 brute-force integrator over all x in (Z/p^3 Z)^x (for small-p audit).
 * Uses zero Hecke-row cache — pure modular symbol sums!
 * Outputs out[0] = m1 mod p^2, out[1] = m2 mod p^2.
 */
EXPORT void direct_depth3(
    i32 p, i32 N,
    const i32 *base_off, const i32 *inv_u, const i32 *mod_tab,
    const i32 *symbols,
    const i64 *exponent_table,
    i64 alpha_inv_mod_p2,
    i64 out[2]
) {
    const i64 Q = (i64)p * (i64)p;
    const i64 M3 = Q * (i64)p;
    const i64 ia3 = ((alpha_inv_mod_p2 * alpha_inv_mod_p2) % Q * alpha_inv_mod_p2) % Q;
    const i64 ia4 = (ia3 * alpha_inv_mod_p2) % Q;

    i64 m1 = 0, m2 = 0;
    for (i64 x = 1; x < M3; ++x) {
        if (x % p == 0) continue;
        i32 s3 = eval_cusp_i64(x, M3, N, base_off, inv_u, mod_tab, symbols);
        i32 s2 = eval_cusp_i64(x % Q, Q, N, base_off, inv_u, mod_tab, symbols);
        i64 mass = rem_i64(ia3 * s3 - ia4 * s2, Q);
        i64 e = exponent_table[x];
        m1 = (m1 + (mass * e) % Q) % Q;
        m2 = (m2 + (mass * ((e * e) % Q)) % Q) % Q;
    }
    out[0] = rem_i64(m1, Q);
    out[1] = rem_i64(m2, Q);
}
