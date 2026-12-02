// 389a1, trivial Teichmuller character, gamma = 1+p.
// A worker evaluates complete residue classes r mod p and their negatives.
// Freestanding C11 so the Windows build also works with Lean's bundled Clang.
typedef unsigned int uint32_t;
typedef unsigned long long uint64_t;
_Static_assert(sizeof(uint32_t) == 4 && sizeof(uint64_t) == 8, "32/64-bit types required");
enum { N = 389, PRIME_LIMIT = 49009 };

static uint32_t power_mod(uint32_t base, uint32_t exponent, uint32_t modulus) {
    uint64_t result = 1, factor = base;
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = result * factor % modulus;
        factor = factor * factor % modulus;
    }
    return (uint32_t)result;
}

// The k-th convergent edge has bottom row (d_prev, sign*d_cur)
// after orienting the matrix to determinant +1. Its projective index is
// sign*d_cur/d_prev. Appending a partial quotient b changes that index
// to -1/index - sign*b, and reverses the determinant sign.
static int path_value(uint32_t a, uint32_t modulus, const int *symbol, const int *minus_inv) {
    uint32_t u = modulus, v = a;
    int index = N, sign = 1, value = symbol[N];  // initial edge infinity -> 0
    while (v) {
        uint32_t b = u / v, remainder = u % v;
        int next = minus_inv[index];
        if (next != N) {
            next += N - sign * (int)(b % N);
            next %= N;
        }
        value += symbol[next];
        index = next;
        sign = -sign;
        u = v;
        v = remainder;
    }
    return value;
}

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int dll_entry(void *module, unsigned reason, void *reserved) {
    (void)module; (void)reason; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

// Python supplies 390 table entries, a zeroed p-vector and disjoint inclusive
// ranges in 1..(p-1)/2. All writable state is local to the caller's shard.
EXPORT int evaluate(uint32_t p, uint32_t first, uint32_t last,
                    const int *symbol, int *bins) {
    if (p < 5 || p >= PRIME_LIMIT || first < 1 || last < first ||
        last > (p-1)/2) return 2;
    uint32_t q = p*p;
    int minus_inv[N + 1];
    minus_inv[0] = N;
    minus_inv[N] = 0;
    for (int i = 1; i < N; ++i) minus_inv[i] = N - power_mod(i, N-2, N);
    for (uint32_t r = (uint32_t)first; r <= (uint32_t)last; ++r) {
        uint32_t lift = power_mod(r, p-1, q);
        if (lift % p != 1) return 1;
        uint32_t start = (p - (lift-1)/p) % p;
        uint32_t step = power_mod(r, p-2, p), j = start;
        if ((uint64_t)step*r % p != 1) return 1;
        // j(r+kp) = j(r) + k/r. Each bin receives exactly one pair per row.
        for (uint32_t a = r; a < q; a += p) {
            bins[j] += 2 * path_value(a, q, symbol, minus_inv);
            j += step;
            if (j >= p) j -= p;
        }
        if (j != start) return 1;
    }
    return 0;
}
