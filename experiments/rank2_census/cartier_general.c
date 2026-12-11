/*
 * Freestanding O(p/2) Cartier recurrence kernel for a general Weierstrass model
 * over Q in completed-square form (p >= 5):
 *   Y^2 = g(x) = x^3 + (b2/4) x^2 + (b4/2) x + (b6/4),  j = (p - 1) / 2.
 *
 * Uses the reversed cubic h(X) = X^3 g(1/X) = 1 + c2*X + c1*X^2 + c0*X^3,
 * whose constant term is identically 1 (no shift needed even when b6 === 0 mod p).
 * Computes:
 *   A = [x^(p-1)] g(x)^j = [X^j]     h(X)^j mod p
 *   B = [x^(p-2)] g(x)^j = [X^(j+1)] h(X)^j mod p
 * in j + 1 = (p + 1) / 2 steps with a single modular inversion at the end.
 */
typedef long long i64;
typedef unsigned long long u64;

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int __stdcall cartier_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

static i64 modp(i64 x, i64 p) {
    i64 r = x % p;
    return r < 0 ? r + p : r;
}

static i64 inv_mod(i64 v, i64 p) {
    i64 res = 1;
    v = modp(v, p);
    for (i64 e = p - 2; e > 0; e >>= 1) {
        if (e & 1) res = (res * v) % p;
        v = (v * v) % p;
    }
    return res;
}

EXPORT void cartier_one(int p_in, i64 b2_in, i64 b4_in, i64 b6_in, int *out_A, int *out_B) {
    i64 p = (i64)p_in;
    i64 j = (p - 1) >> 1;
    i64 r = j + 1;

    i64 inv2 = (p + 1) >> 1;
    i64 inv4 = (inv2 * inv2) % p;

    i64 c2 = (modp(b2_in, p) * inv4) % p;
    i64 c1 = (modp(b4_in, p) * inv2) % p;
    i64 c0 = (modp(b6_in, p) * inv4) % p;

    i64 fact = 1;
    i64 s0 = 1, s1 = 0, s2 = 0;

    for (i64 k = 1; k <= r; ++k) {
        i64 t1 = (c2 * (r - k)) % p;
        i64 t2 = ((c1 * (2 * r - k)) % p * (k - 1)) % p;
        i64 t3 = 0;
        if (k >= 3) {
            t3 = (((c0 * (3 * r - k)) % p * (k - 1)) % p * (k - 2)) % p;
        }
        i64 s = (t1 * s0 + t2 * s1 + t3 * s2) % p;
        fact = (fact * k) % p;
        s2 = s1;
        s1 = s0;
        s0 = s;
    }

    i64 invfact = inv_mod(fact, p);
    *out_A = (int)((s1 * r) % p * invfact % p);
    *out_B = (int)((s0 * invfact) % p);
}

EXPORT void cartier_batch(
    int count, const int *primes,
    i64 b2_in, i64 b4_in, i64 b6_in,
    int *out_A, int *out_B
) {
    for (int i = 0; i < count; ++i) {
        cartier_one(primes[i], b2_in, b4_in, b6_in, &out_A[i], &out_B[i]);
    }
}
