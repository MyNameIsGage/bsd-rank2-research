/* theta_1 bins for 389a1 at a prime p: denominator p^2, gamma = 1+p.

   hist[j] += lambda(b/p^2) for b in [lo, hi), p not dividing b, where
   <b> = (1+p)^j (mod p^2) and lambda is the repo's plus Manin symbol (connected
   period) evaluated by continued fractions through the 389x389 edge table.
   Adapted from prime16231/finite_layer.c (same edge-table recurrence), with
   64-bit arithmetic everywhere so nothing is near 2^32 at p ~ 45k.

   j(b): write b = a + p*s with 0 < a < p. Then a^(p-1) = 1 + p*q(a) mod p^2,
   b^(p-1) = a^(p-1) (1 - p s/a) mod p^2, and <b>^(p-1) = b^(p-1) while
   (1+p)^(j(p-1)) = 1 - j p mod p^2, so j(b) = -q(b) = s/a - q(a) (mod p).
   The caller passes negq[a] = -q(a) mod p and inv[a] = a^-1 mod p.

   The caller iterates b over [1, (p^2-1)/2] only and doubles: lambda is even
   (plus symbol) and j(-b) = j(b); both facts are checked by the caller.

   Freestanding: no libc (the bundled clang has none). */
typedef unsigned long long u64;
typedef long long i64;
typedef signed char i8;
typedef int i32;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int theta1_dll_main(void *m, unsigned int e, void *r) { (void)m; (void)e; (void)r; return 1; }
#else
#define EXPORT
#endif

#define LEVEL 389ULL

static inline i64 lambda_edges(u64 num, u64 den, const i8 *edges) {
    u64 n = num, d = den, prev = 0, older = 1;
    i64 sum = 0;
    while (d != 0) {
        u64 q = n / d, r = n % d;
        u64 cur = q * prev + older;          /* convergent denominator, <= den */
        sum += edges[(prev % LEVEL) * LEVEL + cur % LEVEL];
        older = prev; prev = cur; n = d; d = r;
    }
    return sum;
}

EXPORT void theta1_bins(u64 lo, u64 hi, u64 p, const i8 *edges,
                        const i32 *negq, const i32 *inv, i64 *hist) {
    const u64 den = p * p;
    u64 a = lo % p, s = lo / p;
    for (u64 b = lo; b < hi; ++b) {
        if (a != 0) {
            i64 lam = lambda_edges(b, den, edges);
            u64 j = ((u64)negq[a] + s * (u64)inv[a]) % p;
            hist[j] += 2 * lam;
        }
        if (++a == p) { a = 0; ++s; }
    }
}

/* Spot-check helper: lambda(num/den) for an arbitrary fraction (Python compares with mseval). */
EXPORT i64 lambda_one(u64 num, u64 den, const i8 *edges) {
    return lambda_edges(num, den, edges);
}

/* Exploration (layer n >= 1, any n): bins by walking powers of 1+p.
   For each Teichmuller lift w in reps[0..nreps) (one of each pair +-w), visit
   x = w*(1+p)^j mod m for j = 0..q-1 (m = p^(n+1), q = p^n) and add
   2*lambda(x/m) to hist[j]. Requires p*m < 2^64. */
EXPORT void walk_bins(u64 p, u64 m, u64 q, const u64 *reps, u64 nreps,
                      const i8 *edges, i64 *hist) {
    for (u64 i = 0; i < nreps; ++i) {
        u64 x = reps[i];
        for (u64 j = 0; j < q; ++j) {
            hist[j] += 2 * lambda_edges(x, m, edges);
            x = (x + p * x) % m;
        }
        /* after q steps x must return to reps[i]; signal failure in hist[q] */
        if (x != reps[i]) hist[q] += 1;
    }
}
