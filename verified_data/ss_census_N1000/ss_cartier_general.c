/*
 * Freestanding O(p) Cartier recurrence kernel for an arbitrary elliptic curve
 * over Q in completed-square form (p >= 5):
 *   Y^2 = g(X) = X^3 + (b2/4) X^2 + (b4/2) X + (b6/4),  j = (p - 1) / 2.
 * Computes A = [X^(p-1)] g(X)^j mod p and B = [X^(p-2)] g(X)^j mod p.
 * Handles c0 == 0 (mod p) automatically via X = X_tilde + s (s in {0,1,2,3}),
 * since B_tilde === B - s*A === B (mod p) whenever A === 0 (supersingular).
 * Initializes d_0 = c0_tilde^((p-1)/2) mod p so the Legendre sign is exact.
 * Caller supplies scratch buffer inv of length >= p (uint32).
 */
typedef unsigned int u32;
typedef unsigned long long u64;

int __stdcall cartier_dll_main(void *h, u32 r, void *res) {
    (void)h; (void)r; (void)res;
    return 1;
}

static u64 pow_mod(u64 base, u64 exp, u64 mod) {
    u64 res = 1 % mod;
    base %= mod;
    while (exp > 0) {
        if (exp & 1ULL) res = (res * base) % mod;
        base = (base * base) % mod;
        exp >>= 1;
    }
    return res;
}

__declspec(dllexport) void cartier_AB_general(
    u64 p, u64 b2_mod, u64 b4_mod, u64 b6_mod,
    u32 *inv, u64 *out_A, u64 *out_B
) {
    u64 j = (p - 1) >> 1;
    u64 inv2 = (p + 1) >> 1;
    u64 inv4 = (inv2 * inv2) % p;

    u64 c2 = (b2_mod * inv4) % p;
    u64 c1 = (b4_mod * inv2) % p;
    u64 c0 = (b6_mod * inv4) % p;

    /* Find smallest shift s in {0,1,2,3} with g(s) != 0 (mod p) */
    u64 tc0 = 0, tc1 = 0, tc2 = 0;
    for (u64 s = 0; s <= 3; s++) {
        u64 val = (c0 + s * (c1 + s * (c2 + s % p) % p)) % p;
        if (val != 0) {
            tc0 = val;
            tc1 = (c1 + 2 * c2 * s + 3 * s * s) % p;
            tc2 = (c2 + 3 * s) % p;
            break;
        }
    }

    u64 inv_tc0 = pow_mod(tc0, p - 2, p);
    u64 d_init = pow_mod(tc0, j, p); /* Legendre symbol (tc0 / p) in {1, p-1} */

    inv[0] = 0;
    inv[1] = 1;
    for (u64 k = 2; k < p; k++) {
        inv[k] = (u32)((p - (p / k)) * (u64)inv[p % k] % p);
    }

    u64 d_m3 = 0, d_m2 = 0, d_m1 = d_init;
    u64 j1 = j % p;
    u64 j2 = (2 * j) % p;
    u64 j3 = (3 * j) % p;

    for (u64 k = 1; k < p; k++) {
        u64 km1 = (k - 1) % p;
        u64 km2 = (k >= 2) ? (k - 2) : (p + k - 2);
        u64 km3 = (k >= 3) ? (k - 3) : (p + k - 3);

        u64 coef1 = (tc1 * ((j1 + p - km1) % p)) % p;
        u64 coef2 = (tc2 * ((j2 + p - km2) % p)) % p;
        u64 coef3 = (j3 + p - km3) % p;

        u64 rhs = (coef1 * d_m1 + coef2 * d_m2 + coef3 * d_m3) % p;
        u64 d_k = (((rhs * inv_tc0) % p) * (u64)inv[k]) % p;

        d_m3 = d_m2;
        d_m2 = d_m1;
        d_m1 = d_k;
    }

    *out_A = d_m1;
    *out_B = d_m2;
}
