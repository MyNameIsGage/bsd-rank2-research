/* Each Euclidean path uses the signed paired edge on P^1(F_N).
   For a given path denominator y, the cusp numerator is +/- the inverse of y
   modulo n.  The driver supplies negative logarithms to classify that cusp. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define API __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) { return 1; }
#else
#define API
#endif
enum { LEVEL = 53295337 };

API void moments(u32 n, u32 first, u32 stop, int degree, const u32 *primes,
                 const i8 *logarithms, const i8 *edges, const u32 *inverses,
                 i64 *bins, i64 *counts) {
    for (u32 y = first; y < stop; ++y) {
        int index = 0, offset = 0, unit = 1;
        for (int i = 0; i < degree; ++i) {
            u32 ell = primes[i];
            int exponent = logarithms[offset + y % ell];
            if (exponent < 0) { unit = 0; break; }
            index = 3 * index + exponent;
            offset += ell;
        }
        if (!unit) continue;
        int symbol = 0;
        u32 x = n, z = y;
        while (z) {
            u32 v = z % LEVEL;
            if (v) symbol += edges[(u64)(x % LEVEL) * inverses[v] % LEVEL];
            u32 remainder = x % z;
            x = z;
            z = remainder;
        }
        bins[index] += symbol;
        counts[index]++;
    }
}
