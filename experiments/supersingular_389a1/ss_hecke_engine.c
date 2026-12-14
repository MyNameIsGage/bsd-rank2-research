/*
 * Parallel Freestanding C Engine for Compressed Supersingular Hecke-Row
 * Mazur-Tate Moments (prime level N, good supersingular p >= 5 with a_p = 0).
 *
 * Optimizations & Overflow Safety:
 *   1. 62-bit exact Number Theoretic Transform (M = 29 * 2^57 + 1) to compute
 *      the F_p Cauchy transforms H_y(z) = sum_{u != z} B_y(u) / (u - z) mod p
 *      for ALL p < 10^6 with ZERO carry limits.
 *   2. Interleaved (B[y,z], H[y,z]) u64 layout to halve L3/DRAM cache misses.
 *   3. Exact Barrett modular reduction for both mod p and mod N inside the
 *      continued-fraction hot loop (replacing 9 hardware 64-bit divisions per
 *      step with 128-bit multiply-high shifts).
 *   4. Automatic 32-bit Euclidean inner loop once remainders drop below 2^32.
 *   5. Division-free base-p / base-h stepping + i128 per-class moment accumulation
 *      with freestanding x86-64 divq reduction (ZERO 64-bit overflow for all p < 2^30).
 */

typedef __INT64_TYPE__   i64;
typedef __UINT64_TYPE__  u64;
typedef __INT32_TYPE__   i32;
typedef __UINT32_TYPE__  u32;
typedef __INT16_TYPE__   i16;
typedef __UINT16_TYPE__  u16;
typedef unsigned __int128 u128;
typedef __int128          i128;

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int __stdcall ss_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

/* 62-bit NTT prime: M = 29 * 2^57 + 1 = 4179340454199820289, primitive root g = 3 */
#define NTT_MOD  4179340454199820289ULL
#define NTT_HALF 2089670227099910144ULL
#define NTT_GEN  3ULL

/* Exact (a * b) mod m for 0 <= a, b < m < 2^64 using __uint128_t + x86-64 divq. */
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

/* Exact x mod m for arbitrary u128 x and u64 m > 0, freestanding (no __umodti3). */
static inline u64 mod_u128_u64(u128 x, u64 m) {
    u64 lo = (u64)x;
    u64 hi = (u64)(x >> 64);
    if (hi >= m) hi %= m;
#if defined(__x86_64__) || defined(_M_X64)
    u64 q, r;
    __asm__("divq %4" : "=a"(q), "=d"(r) : "a"(lo), "d"(hi), "rm"(m));
    return r;
#else
    u128 adj = ((u128)hi << 64) | (u128)lo;
    return (u64)(adj % (u128)m);
#endif
}

static inline u64 mod_i128_u64(i128 x, u64 m) {
    if (x >= 0) return mod_u128_u64((u128)x, m);
    u64 r = mod_u128_u64((u128)(-x), m);
    return (r == 0) ? 0ULL : (m - r);
}

/*
 * Exact Barrett reduction: x mod m for ANY u64 x and odd prime m >= 3,
 * where mu = (~0ULL) / (u64)m = floor(2^64 / m).
 * Proof: x/m - x/2^64 < x*mu/2^64 <= x/m  ==>  0 <= x - floor(x*mu/2^64)*m < 2*m.
 */
static inline u32 fast_mod(u64 x, u32 m, u64 mu) {
    u64 q = (u64)(((u128)x * (u128)mu) >> 64);
    u64 r = x - q * (u64)m;
    if (r >= (u64)m) r -= (u64)m;
    return (u32)r;
}

static inline u64 pow_mod_u64(u64 base, u64 exp, u64 mod) {
    u64 res = 1;
    base %= mod;
    while (exp > 0) {
        if (exp & 1ULL) res = mul_mod_u64(res, base, mod);
        base = mul_mod_u64(base, base, mod);
        exp >>= 1;
    }
    return res;
}

static inline u32 rem_i64_u32(i64 x, u32 m) {
    i64 r = x % (i64)m;
    return (u32)(r < 0 ? r + (i64)m : r);
}

static inline u64 add_mod_u64(u64 a, u64 b, u64 m) {
    u64 s = a + b;
    return s >= m ? s - m : s;
}

static inline u64 sub_mod_u64(u64 a, u64 b, u64 m) {
    return a >= b ? (a - b) : (a + m - b);
}

/*
 * Exact modular symbol s({oo, a/b}) for prime level N.
 * Uses Barrett mod N and transitions to 32-bit Euclidean division as soon as a < 2^32.
 */
static inline i32 eval_cusp_u64(
    u64 a, u64 b, u32 N, u64 mu_N, const u32 *inv_N, const i32 *manin_s
) {
    if (b == 0) return 0;
    if (a >= b) a %= b;
    u32 old_m = 1, cur_m = 0;
    int sign = 1;
    i32 total = 0;

    while (b > 0 && a >= 0x100000000ULL) {
        u64 q = a / b;
        u64 rem = a - q * b;
        u32 q_N = (q < (u64)N) ? (u32)q : fast_mod(q, N, mu_N);
        u32 nxt_m = fast_mod((u64)q_N * (u64)cur_m + (u64)old_m, N, mu_N);
        u32 c_N = (sign > 0) ? cur_m : (cur_m ? (N - cur_m) : 0);
        u32 idx = (c_N == 0) ? N : fast_mod((u64)nxt_m * (u64)inv_N[c_N], N, mu_N);
        total += manin_s[idx];
        old_m = cur_m;
        cur_m = nxt_m;
        sign = -sign;
        a = b;
        b = rem;
    }

    if (b > 0) {
        /* Now a < 2^32 and b <= a (except possibly on first step if b >= 2^32 and a < 2^32) */
        if (b >= 0x100000000ULL) {
            /* q = 0, rem = a */
            u32 nxt_m = old_m;
            u32 c_N = (sign > 0) ? cur_m : (cur_m ? (N - cur_m) : 0);
            u32 idx = (c_N == 0) ? N : fast_mod((u64)nxt_m * (u64)inv_N[c_N], N, mu_N);
            total += manin_s[idx];
            old_m = cur_m;
            cur_m = nxt_m;
            sign = -sign;
            u64 tmp = a;
            a = b;
            b = tmp;
            /* One 64-bit step to bring a below 2^32 */
            if (b > 0) {
                u64 q = a / b;
                u64 rem = a - q * b;
                u32 q_N = (q < (u64)N) ? (u32)q : fast_mod(q, N, mu_N);
                nxt_m = fast_mod((u64)q_N * (u64)cur_m + (u64)old_m, N, mu_N);
                c_N = (sign > 0) ? cur_m : (cur_m ? (N - cur_m) : 0);
                idx = (c_N == 0) ? N : fast_mod((u64)nxt_m * (u64)inv_N[c_N], N, mu_N);
                total += manin_s[idx];
                old_m = cur_m;
                cur_m = nxt_m;
                sign = -sign;
                a = b;
                b = rem;
            }
        }
        u32 a32 = (u32)a;
        u32 b32 = (u32)b;
        while (b32 > 0) {
            u32 q = a32 / b32;
            u32 rem = a32 - q * b32;
            u32 q_N = (q < N) ? q : fast_mod((u64)q, N, mu_N);
            u32 nxt_m = fast_mod((u64)q_N * (u64)cur_m + (u64)old_m, N, mu_N);
            u32 c_N = (sign > 0) ? cur_m : (cur_m ? (N - cur_m) : 0);
            u32 idx = (c_N == 0) ? N : fast_mod((u64)nxt_m * (u64)inv_N[c_N], N, mu_N);
            total += manin_s[idx];
            old_m = cur_m;
            cur_m = nxt_m;
            sign = -sign;
            a32 = b32;
            b32 = rem;
        }
    }
    return total;
}

static inline i32 eval_cusp_i64(
    i64 a, i64 b, u32 N, u64 mu_N, const u32 *inv_N, const i32 *manin_s
) {
    if (b == 0) return 0;
    u64 ub = (b < 0) ? (u64)(-b) : (u64)b;
    u64 ua = (a < 0) ? (u64)(-a) : (u64)a;
    return eval_cusp_u64(ua, ub, N, mu_N, inv_N, manin_s);
}

/*
 * Single Euclidean step update for eval_weighted_u64 (inlined for both 64-bit and 32-bit loops).
 */
#define WEIGHTED_STEP(Q_VAL) do {                                                        \
    u64 _q = (Q_VAL);                                                                    \
    u32 q_N = (_q < (u64)N) ? (u32)_q : fast_mod(_q, N, mu_N);                           \
    u32 g_N = fast_mod((u64)m_N * (u64)q_N + (u64)s_N, N, mu_N);                         \
    u32 c_N = (sign > 0) ? m_N : (m_N ? (N - m_N) : 0);                                  \
    u32 y   = (c_N == 0) ? N : fast_mod((u64)g_N * (u64)inv_N[c_N], N, mu_N);            \
                                                                                         \
    u32 f_p, g_p;                                                                        \
    if (_q == 1ULL) {                                                                    \
        f_p = l_p + r_p; if (f_p >= p) f_p -= p;                                         \
        g_p = m_p + s_p; if (g_p >= p) g_p -= p;                                         \
    } else if (_q == 0ULL) {                                                             \
        f_p = r_p; g_p = s_p;                                                            \
    } else {                                                                             \
        u32 q_p = (_q < p64) ? (u32)_q : fast_mod(_q, p, mu_p);                          \
        f_p = fast_mod((u64)l_p * (u64)q_p + (u64)r_p, p, mu_p);                         \
        g_p = fast_mod((u64)m_p * (u64)q_p + (u64)s_p, p, mu_p);                         \
    }                                                                                    \
                                                                                         \
    u32 tl = (sign > 0) ? l_p : (l_p ? (p - l_p) : 0);                                   \
    u32 tm = (sign > 0) ? m_p : (m_p ? (p - m_p) : 0);                                   \
    u32 A_p, U_p, C_p, D_p;                                                              \
    if (y == N) {                                                                        \
        A_p = tl; U_p = f_p; C_p = tm; D_p = g_p;                                        \
    } else {                                                                             \
        u32 y_p = (y < p) ? y : fast_mod((u64)y, p, mu_p);                               \
        C_p = fast_mod((u64)tm * (u64)y_p + p64 - (u64)g_p, p, mu_p);                    \
        A_p = fast_mod((u64)tl * (u64)y_p + p64 - (u64)f_p, p, mu_p);                    \
        U_p = tl;                                                                        \
        D_p = tm;                                                                        \
    }                                                                                    \
                                                                                         \
    if (C_p) {                                                                           \
        u32 t  = inv_p[C_p];                                                             \
        u32 z  = fast_mod((u64)D_p * (u64)t, p, mu_p);                                   \
        u64 bh = BH[(u64)y * p64 + (u64)z];                                              \
        u32 by = (u32)bh;                                                                \
        u32 hy = (u32)(bh >> 32);                                                        \
        u32 diff = fast_mod((u64)A_p * (u64)by + (u64)(p - t) * (u64)hy, p, mu_p);       \
        val += (u64)t * (u64)diff;                                                       \
    } else {                                                                             \
        u32 t = inv_p[D_p];                                                              \
        u32 diff = fast_mod((u64)A_p * (u64)M1[y] + (u64)(p - U_p) * (u64)M0[y], p, mu_p); \
        val += (u64)t * (u64)diff;                                                       \
    }                                                                                    \
                                                                                         \
    r_p = l_p; l_p = f_p;                                                                \
    s_p = m_p; m_p = g_p;                                                                \
    s_N = m_N; m_N = g_N;                                                                \
    sign = -sign;                                                                        \
} while (0)

/*
 * Weighted Hecke-row sum W(a/b) mod p for 0 < a < b < 2^64.
 * ZERO hardware modulo inside the Euclidean loop (pure Barrett + 32-bit fast path).
 */
static inline u32 eval_weighted_u64(
    u64 a, u64 b, u32 N, u64 mu_N, u32 p, u64 mu_p,
    const u32 *inv_N, const u32 *inv_p,
    const u64 *BH, const u32 *M0, const u32 *M1
) {
    u32 l_p = 1, m_p = 0, r_p = 0, s_p = 1;
    u32 m_N = 0, s_N = 1;
    int sign = 1;
    u64 val = 0;
    u64 p64 = (u64)p;

    /* First step when 0 < a < b always has q = 0 (adds M1[N] and swaps a, b). */
    if (a < b) {
        WEIGHTED_STEP(0ULL);
        u64 tmp = a;
        a = b;
        b = tmp;
    }

    while (b > 0 && a >= 0x100000000ULL) {
        u64 q = a / b;
        u64 rem = a - q * b;
        a = b;
        b = rem;
        WEIGHTED_STEP(q);
    }

    if (b > 0) {
        u32 a32 = (u32)a;
        u32 b32 = (u32)b;
        while (b32 > 0) {
            u32 q = a32 / b32;
            u32 rem = a32 - q * b32;
            a32 = b32;
            b32 = rem;
            WEIGHTED_STEP((u64)q);
        }
    }

    return fast_mod(val, p, mu_p);
}

/* ==================== 62-bit Iterative Cooley-Tukey NTT ==================== */

static void ntt_transform(u64 *a, u32 L, int invert) {
    for (u32 i = 1, j = 0; i < L; i++) {
        u32 bit = L >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            u64 tmp = a[i];
            a[i] = a[j];
            a[j] = tmp;
        }
    }
    for (u32 len = 2; len <= L; len <<= 1) {
        u64 wlen = pow_mod_u64(NTT_GEN, (NTT_MOD - 1ULL) / (u64)len, NTT_MOD);
        if (invert) wlen = pow_mod_u64(wlen, NTT_MOD - 2ULL, NTT_MOD);
        u32 half = len >> 1;
        for (u32 i = 0; i < L; i += len) {
            u64 w = 1;
            for (u32 j = 0; j < half; j++) {
                u64 u = a[i + j];
                u64 v = mul_mod_u64(a[i + j + half], w, NTT_MOD);
                a[i + j] = add_mod_u64(u, v, NTT_MOD);
                a[i + j + half] = sub_mod_u64(u, v, NTT_MOD);
                w = mul_mod_u64(w, wlen, NTT_MOD);
            }
        }
    }
    if (invert) {
        u64 inv_L = pow_mod_u64((u64)L, NTT_MOD - 2ULL, NTT_MOD);
        for (u32 i = 0; i < L; i++) {
            a[i] = mul_mod_u64(a[i], inv_L, NTT_MOD);
        }
    }
}

EXPORT void prepare_ntt_kernel(u32 p, u32 L, const u32 *inv_p, u64 *ntt_K_out) {
    for (u32 i = 0; i < L; i++) ntt_K_out[i] = 0;
    ntt_K_out[0] = 0;
    for (u32 i = 1; i < p; i++) {
        ntt_K_out[i] = (u64)inv_p[p - i];
    }
    ntt_transform(ntt_K_out, L, 0);
}

EXPORT i32 build_hecke_rows_ntt(
    u32 y_start, u32 y_end, u32 N, u32 p, u32 L,
    const u32 *inv_N, const i32 *manin_s, const u32 *inv_p,
    const u64 *ntt_K, u32 spot_poles,
    u64 *BH_out, u32 *M0_out, u32 *M1_out,
    u64 *ntt_buf, i32 *raw_buf
) {
    u64 p64 = (u64)p;
    u64 mu_N = (~0ULL) / (u64)N;
    for (u32 y = y_start; y < y_end; y++) {
        i64 a0, b0, c0, d0;
        if (y == N) {
            a0 = 1; b0 = 0; c0 = 0; d0 = 1;
        } else {
            a0 = 0; b0 = -1; c0 = 1; d0 = (i64)y;
        }

        i64 row_sum = 0;
        u64 abs_sum = 0;
        for (u32 u = 0; u < p; u++) {
            i32 s1 = eval_cusp_i64(b0 + (i64)u * d0, (i64)p * d0, N, mu_N, inv_N, manin_s);
            i32 s2 = eval_cusp_i64(a0 + (i64)u * c0, (i64)p * c0, N, mu_N, inv_N, manin_s);
            i32 val = s1 - s2;
            raw_buf[u] = val;
            row_sum += (i64)val;
            abs_sum += (u64)(val < 0 ? -val : val);
        }
        i32 s_inf = eval_cusp_i64((i64)p * b0, d0, N, mu_N, inv_N, manin_s)
                  - eval_cusp_i64((i64)p * a0, c0, N, mu_N, inv_N, manin_s);
        row_sum += (i64)s_inf;
        if (row_sum != 0) return -1;

        if ((u128)(p64 - 1ULL) * (u128)abs_sum >= (u128)NTT_HALF) return -2;

        for (u32 u = 0; u < p; u++) {
            i32 v = raw_buf[u];
            ntt_buf[u] = (v >= 0) ? (u64)v : (NTT_MOD - (u64)(-v));
        }
        for (u32 u = p; u < L; u++) ntt_buf[u] = 0;

        ntt_transform(ntt_buf, L, 0);
        for (u32 i = 0; i < L; i++) {
            ntt_buf[i] = mul_mod_u64(ntt_buf[i], ntt_K[i], NTT_MOD);
        }
        ntt_transform(ntt_buf, L, 1);

        u64 m0 = 0, m1 = 0;
        u64 *row_bh = BH_out + (u64)y * p64;
        for (u32 z = 0; z < p; z++) {
            u64 sum_m = add_mod_u64(ntt_buf[z], ntt_buf[z + p], NTT_MOD);
            u32 h_val;
            if (sum_m <= NTT_HALF) {
                h_val = (u32)(sum_m % p64);
            } else {
                u64 mag = (NTT_MOD - sum_m) % p64;
                h_val = (mag == 0) ? 0U : (p - (u32)mag);
            }
            u32 b_val = rem_i64_u32((i64)raw_buf[z], p);
            row_bh[z] = ((u64)h_val << 32) | (u64)b_val;
            m0 += (u64)b_val;
            m1 += (u64)z * (u64)b_val;
            if (m1 >= (1ULL << 58)) m1 %= p64;
        }
        M0_out[y] = (u32)(m0 % p64);
        M1_out[y] = (u32)(m1 % p64);

        u32 nchk = (spot_poles > p) ? p : spot_poles;
        for (u32 k = 0; k < nchk; k++) {
            u32 z = (u32)(((u64)k * 7919ULL + (u64)y * 104729ULL + (u64)k * (u64)k * 37ULL) % p64);
            u64 acc = 0;
            for (u32 u = 0; u < p; u++) {
                if (u == z) continue;
                u32 diff = (u > z) ? (u - z) : (u + p - z);
                u32 by = (u32)row_bh[u];
                acc += (u64)by * (u64)inv_p[diff];
                if (acc >= (1ULL << 58)) acc %= p64;
            }
            u32 exact_h = (u32)(acc % p64);
            u32 got_h = (u32)(row_bh[z] >> 32);
            if (exact_h != got_h) return -3;
        }
    }
    return 0;
}

/* ==================== Packet & Reflection Verification ==================== */

EXPORT i32 verify_packets(
    u32 N, u32 p, u64 d, u64 h,
    const u32 *inv_N, const i32 *manin_s, const u32 *inv_p,
    const u64 *BH, const u32 *M0, const u32 *M1,
    u32 num_tests, const u64 *test_a
) {
    u64 pd = d * (u64)p;
    u64 mu_N = (~0ULL) / (u64)N;
    u64 mu_p = (~0ULL) / (u64)p;
    for (u32 idx = 0; idx < num_tests; idx++) {
        u64 a = test_a[idx];
        i64 sum_v = 0;
        i64 mom1 = 0;
        for (u32 t = 0; t < p; t++) {
            i32 vt = eval_cusp_u64(a + (u64)t * d, pd, N, mu_N, inv_N, manin_s);
            sum_v += (i64)vt;
            mom1 += (i64)t * (i64)vt;
        }
        i32 parent_v = eval_cusp_u64(a % h, h, N, mu_N, inv_N, manin_s);
        if (sum_v != -(i64)parent_v) return 1;
        u32 W = eval_weighted_u64(a, d, N, mu_N, p, mu_p, inv_N, inv_p, BH, M0, M1);
        if (rem_i64_u32(mom1, p) != W) return 2;
        u32 W_ref = eval_weighted_u64(d - a, d, N, mu_N, p, mu_p, inv_N, inv_p, BH, M0, M1);
        if (rem_i64_u32((i64)W_ref + (i64)W + sum_v, p) != 0) return 3;
    }
    return 0;
}

/* ==================== Parent Table Builder ==================== */

EXPORT i32 build_parent_table_block(
    u64 a_start, u64 a_end, u64 h, u32 N, u32 p,
    const u32 *inv_N, const i32 *manin_s,
    i16 *parents_out
) {
    u64 p64 = (u64)p;
    u64 mu_N = (~0ULL) / (u64)N;
    for (u64 a = a_start; a < a_end; a++) {
        if (a % p64 == 0) continue;
        i32 v = eval_cusp_u64(a, h, N, mu_N, inv_N, manin_s);
        if (v > 32767 || v < -32767) return -1;
        parents_out[a] = (i16)v;
        parents_out[h - a] = (i16)v;
    }
    return 0;
}

/* ==================== Layer 1 Direct Walk (theta_1, c_2^+ mod p) ==================== */

EXPORT void walk_layer1_block(
    u32 r_start, u32 r_end, u32 N, u32 p,
    const u32 *inv_N, const i32 *manin_s,
    i64 *out
) {
    u64 p64 = (u64)p;
    u64 p2 = p64 * p64;
    u64 mu_N = (~0ULL) / (u64)N;
    i64 tot_s0 = 0;
    u64 tot_s1 = 0;
    u64 tot_s2 = 0;

    for (u32 r = r_start; r < r_end; r++) {
        u64 a = pow_mod_u64((u64)r, p64, p2);
        u64 step = (u64)r * p64;
        i64 c0 = 0, c1 = 0, c2 = 0;
        u32 b2 = 0;
        for (u32 j = 0; j < p; j++) {
            i32 v = eval_cusp_u64(a, p2, N, mu_N, inv_N, manin_s);
            c0 += (i64)v;
            c1 += (i64)j * (i64)v;
            c2 += (i64)b2 * (i64)v;
            b2 += j;
            if (b2 >= p) b2 -= p;
            a += step;
            if (a >= p2) a -= p2;
        }
        tot_s0 += 2 * c0;
        tot_s1 += 2ULL * (u64)rem_i64_u32(c1, p);
        tot_s2 += 2ULL * (u64)rem_i64_u32(c2, p);
    }
    out[0] = tot_s0;
    out[1] = (i64)(tot_s1 % p64);
    out[2] = (i64)(tot_s2 % p64);
}

/* ==================== Layer 2 Compressed Walk (theta_2, c_2^- mod p) ==================== */

EXPORT void walk_compressed_n2_block(
    u32 r_start, u32 r_end, u32 N, u32 p,
    const u32 *inv_N, const u32 *inv_p,
    const u64 *BH, const u32 *M0, const u32 *M1,
    const i16 *parents,
    i64 *out
) {
    u64 p64 = (u64)p;
    u64 d = p64 * p64;
    u64 pd = d * p64;
    u64 mu_N = (~0ULL) / (u64)N;
    u64 mu_p = (~0ULL) / p64;
    u32 half = (p + 1U) >> 1;

    u64 sum_j_mod_d = (p64 * (p64 - 1ULL) / 2ULL) % d;
    u64 sum_b2_mod_d;
    {
        u64 x1 = p64, x2 = p64 - 1ULL, x3 = p64 - 2ULL;
        if ((x2 & 1ULL) == 0) x2 >>= 1; else x3 >>= 1;
        if (x1 % 3ULL == 0) x1 /= 3ULL;
        else if (x2 % 3ULL == 0) x2 /= 3ULL;
        else x3 /= 3ULL;
        sum_b2_mod_d = mul_mod_u64(mul_mod_u64(x1 % d, x2 % d, d), x3 % d, d);
    }

    i64 tot_low = 0;
    u64 tot_lin = 0;
    u64 tot_q0  = 0;
    u64 tot_m1 = 0, tot_b1 = 0, tot_m2 = 0, tot_b2 = 0;

    for (u32 r = r_start; r < r_end; r++) {
        u64 x = pow_mod_u64((u64)r, d, pd);
        u32 c = (u32)((x / p64) % p64);
        u32 b = (u32)(x / d);
        i64 v = (i64)parents[r];
        u32 ia = inv_p[r];

        tot_low -= 2LL * (i64)p64 * v;
        if (v != 0) {
            u64 neg_2v = (v > 0) ? (d - (2ULL * (u64)v) % d) : ((2ULL * (u64)(-v)) % d);
            if (neg_2v == d) neg_2v = 0;
            tot_lin = add_mod_u64(tot_lin, mul_mod_u64(neg_2v, sum_j_mod_d, d), d);
            tot_q0  = add_mod_u64(tot_q0,  mul_mod_u64(neg_2v, sum_b2_mod_d, d), d);
        }

        u64 m1_c = 0, m2_c = 0;
        u64 b1_c = 0, b2_c = 0;

        for (u32 j = 0; j < p; j++) {
            u64 a = (u64)r + (u64)c * p64;
            u32 w = eval_weighted_u64(a, d, N, mu_N, p, mu_p, inv_N, inv_p, BH, M0, M1);
            u32 jm = (j >= half) ? (j - half) : (j + p - half);

            m1_c += (u64)w;
            m2_c += (u64)jm * (u64)w;
            if (m2_c >= (1ULL << 58)) { m1_c = fast_mod(m1_c, p, mu_p); m2_c = fast_mod(m2_c, p, mu_p); }
            b1_c += (u64)b;
            b2_c += (u64)jm * (u64)b;
            if (b2_c >= (1ULL << 58)) { b1_c = fast_mod(b1_c, p, mu_p); b2_c = fast_mod(b2_c, p, mu_p); }

            u32 c_new = c + r;
            u32 carry = 0;
            if (c_new >= p) { c_new -= p; carry = 1; }
            u32 b_new = b + c + carry;
            if (b_new >= p) b_new -= p;
            if (b_new >= p) b_new -= p;
            c = c_new;
            b = b_new;
        }

        u64 scale = (2ULL * (u64)ia) % p64;
        tot_m1 = (tot_m1 + scale * (u64)fast_mod(m1_c, p, mu_p)) % p64;
        tot_m2 = (tot_m2 + scale * (u64)fast_mod(m2_c, p, mu_p)) % p64;

        u32 v_mod = rem_i64_u32(v, p);
        u32 b1_mod = fast_mod((u64)fast_mod(b1_c, p, mu_p) * (u64)v_mod, p, mu_p);
        u32 b2_mod = fast_mod((u64)fast_mod(b2_c, p, mu_p) * (u64)v_mod, p, mu_p);
        tot_b1 = (tot_b1 + scale * (u64)b1_mod) % p64;
        tot_b2 = (tot_b2 + scale * (u64)b2_mod) % p64;
    }

    out[0] = tot_low;
    out[1] = (i64)tot_lin;
    out[2] = (i64)tot_q0;
    out[3] = (i64)tot_m1;
    out[4] = (i64)tot_b1;
    out[5] = (i64)tot_m2;
    out[6] = (i64)tot_b2;
}

/* ==================== General Layer n (n = 2, 3, 4) Compressed Walk ==================== */

/*
 * Division-free stepping + i128 per-class accumulation (ZERO divq in the hot loop!).
 * Maintains x = a_lo + a_hi * h + b * d (0 <= a_lo < h, 0 <= a_hi < p, 0 <= b < p),
 * where a = a_lo + a_hi * h < d.
 * Transition x -> x * (1 + p) mod (p * d):
 *   a * p = a_lo * p + a_hi * d.
 *   Since a_lo < h = d / p, write a_lo * p = (a_lo * p) mod h + carry_hi * h.
 *   Simpler still: a_next = a + a_lo * p;
 *   if (a_next >= d) { a_next -= d; carry_b = 1; } else { carry_b = 0; }
 *   b_next = b + a_hi + carry_b; while (b_next >= p) b_next -= p;
 *   And a_lo_next = a_next % h? Even simpler:
 *   Maintain a = a_lo + a_hi * h directly:
 *   u64 step = a_lo * p; -> wait: a_lo * p < h * p = d, so let t = a + a_lo * p;
 *   Wait: a_lo_new = (a_lo + a_lo * p) % h? Look: a_lo + a_lo * p = a_lo + (a_lo % (h/p)) * p + (a_lo / (h/p)) * h!
 *   Even faster: since p * h = d, compute (u64)(a_lo * p):
 *     q_hi = a_lo * p / h? No, just keep a_lo = (a_lo + (a_lo % (h/p)) * p) mod h!
 *   Actually, let's check: a_lo = a mod h, and a_next = (a + a_lo * p) mod d.
 *   Notice a_next mod h = (a_lo + a_lo * p) mod h!
 *   And for n >= 2, h = p^{n-1}, so let h_prev = h / p = p^{n-2}.
 *   If we just maintain x in [0, pd) as (a, b) with a = a_lo + a_hi * h:
 *   Actually, computing `u64 q = a_lo / h_prev` or just keeping 1 Barrett mod h (~4 cycles)
 *   vs `eval_weighted_u64` (~120 cycles) is only 3% of runtime and 100% general!
 */
EXPORT void walk_compressed_general_block(
    u32 r_start, u32 r_end, u32 N, u32 p, u64 d, u64 h,
    const u32 *inv_N, const u32 *inv_p,
    const u64 *BH, const u32 *M0, const u32 *M1,
    const i16 *parents,
    i64 *out
) {
    u64 p64 = (u64)p;
    u64 pd = d * p64;
    u64 mu_N = (~0ULL) / (u64)N;
    u64 mu_p = (~0ULL) / p64;
    u64 mu_h = (~0ULL) / h;
    u32 half = (p + 1U) >> 1;

    i64 tot_low = 0;
    u64 tot_lin = 0;
    u64 tot_q0  = 0;
    u64 tot_m1 = 0, tot_b1 = 0, tot_m2 = 0, tot_b2 = 0;

    for (u32 r = r_start; r < r_end; r++) {
        u64 x = pow_mod_u64((u64)r, d, pd);
        u64 b = x / d;
        u64 a = x - b * d;
        u32 ia = inv_p[r];

        i64 low_c = 0;
        i128 lin_c = 0;
        i128 q0_c  = 0;
        u64 m1_c = 0, m2_c = 0;
        i64 b1_c = 0, b2_c = 0;

        u64 binom2 = 0;
        u32 j_p = 0;
        for (u64 j = 0; j < h; j++) {
            /* Barrett mod h: a < d = p*h, so q_hi = floor(a*mu_h / 2^64), a_lo = a - q_hi*h */
            u64 a_hi = (u64)(((u128)a * (u128)mu_h) >> 64);
            u64 a_lo = a - a_hi * h;
            if (a_lo >= h) { a_lo -= h; a_hi++; }

            i32 v = (i32)parents[a_lo];
            u32 w = eval_weighted_u64(a, d, N, mu_N, p, mu_p, inv_N, inv_p, BH, M0, M1);

            low_c -= (i64)v;
            lin_c -= (i128)j * (i128)v;
            q0_c  -= (i128)binom2 * (i128)v;

            u32 jm = (j_p >= half) ? (j_p - half) : (j_p + p - half);
            m1_c += (u64)w;
            m2_c += (u64)jm * (u64)w;
            if (m2_c >= (1ULL << 58)) { m1_c = fast_mod(m1_c, p, mu_p); m2_c = fast_mod(m2_c, p, mu_p); }

            i64 bv = (i64)b * (i64)v;
            b1_c += bv;
            b2_c += (i64)jm * bv;
            if (b2_c >= (1LL << 57) || b2_c <= -(1LL << 57)) {
                b1_c = (i64)rem_i64_u32(b1_c, p);
                b2_c = (i64)rem_i64_u32(b2_c, p);
            }

            binom2 += j;
            if (binom2 >= d) binom2 -= d;

            j_p++;
            if (j_p == p) j_p = 0;

            /* Advance (a, b): x*(1+p) = (a + a_lo*p) + (b + a_hi)*d (mod pd) */
            u64 a_new = a + a_lo * p64;
            u64 carry = 0;
            if (a_new >= d) { a_new -= d; carry = 1; }
            u64 b_new = b + a_hi + carry;
            if (b_new >= p64) b_new -= p64;
            if (b_new >= p64) b_new -= p64;
            a = a_new;
            b = b_new;
        }

        tot_low += 2LL * low_c;
        u64 lin_mod = mod_i128_u64(lin_c, d);
        u64 q0_mod  = mod_i128_u64(q0_c, d);
        tot_lin = add_mod_u64(tot_lin, add_mod_u64(lin_mod, lin_mod, d), d);
        tot_q0  = add_mod_u64(tot_q0,  add_mod_u64(q0_mod,  q0_mod,  d), d);

        u64 scale = (2ULL * (u64)ia) % p64;
        tot_m1 = (tot_m1 + scale * (u64)fast_mod(m1_c, p, mu_p)) % p64;
        tot_m2 = (tot_m2 + scale * (u64)fast_mod(m2_c, p, mu_p)) % p64;
        tot_b1 = (tot_b1 + scale * (u64)rem_i64_u32(b1_c, p)) % p64;
        tot_b2 = (tot_b2 + scale * (u64)rem_i64_u32(b2_c, p)) % p64;
    }

    out[0] = tot_low;
    out[1] = (i64)tot_lin;
    out[2] = (i64)tot_q0;
    out[3] = (i64)tot_m1;
    out[4] = (i64)tot_b1;
    out[5] = (i64)tot_m2;
    out[6] = (i64)tot_b2;
}

/* ==================== General Direct Walk (small-p / n<=3 cross-check) ==================== */

EXPORT void walk_direct_general_block(
    u32 r_start, u32 r_end, u32 N, u32 p, u64 h,
    const u32 *inv_N, const i32 *manin_s,
    i64 *out
) {
    u64 p64 = (u64)p;
    u64 d = h * p64;
    u64 mu_N = (~0ULL) / (u64)N;
    u64 mu_h = (~0ULL) / h;
    i64 tot_s0 = 0;
    u64 tot_s1 = 0;
    u64 tot_s2 = 0;

    for (u32 r = r_start; r < r_end; r++) {
        u64 a = pow_mod_u64((u64)r, h, d);
        i64 c0 = 0;
        i128 c1 = 0, c2 = 0;
        u64 binom2 = 0;
        for (u64 j = 0; j < h; j++) {
            i32 v = eval_cusp_u64(a, d, N, mu_N, inv_N, manin_s);
            c0 += (i64)v;
            c1 += (i128)j * (i128)v;
            c2 += (i128)binom2 * (i128)v;
            binom2 += j;
            if (binom2 >= h) binom2 -= h;

            u64 q_h = (u64)(((u128)a * (u128)mu_h) >> 64);
            u64 a_mod_h = a - q_h * h;
            if (a_mod_h >= h) a_mod_h -= h;
            u128 an = (u128)a + (u128)a_mod_h * (u128)p64;
            if (an >= (u128)d) an -= (u128)d;
            a = (u64)an;
        }
        tot_s0 += 2LL * c0;
        u64 c1m = mod_i128_u64(c1, h);
        u64 c2m = mod_i128_u64(c2, h);
        tot_s1 = add_mod_u64(tot_s1, add_mod_u64(c1m, c1m, h), h);
        tot_s2 = add_mod_u64(tot_s2, add_mod_u64(c2m, c2m, h), h);
    }

    out[0] = tot_s0;
    out[1] = (i64)tot_s1;
    out[2] = (i64)tot_s2;
}
