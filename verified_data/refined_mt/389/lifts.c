/* Sum over the disjoint pairs {g^i,-g^i}. The two cusps have identical
   even modular symbols, but their logarithms differ by (r-1)/2. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __INT8_TYPE__ i8;
typedef __int128 i128;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved; return 1;
}
#else
#define EXPORT
#endif

static u64 binomial2(u64 k) { return k ? k * (k - 1) / 2 : 0; }

EXPORT u32 lifts(u32 q, u32 r, u32 inverse_g, u32 u, u32 first, u32 stop,
                 const i8 *edges, i64 *bins, u64 *words) {
    const u32 half = (r-1)/2, period = r-1;
    i128 full_linear = 0, full_quadratic = 0, even_linear = 0, even_quadratic = 0;
    i128 reverse_full = 0, reverse_even = 0;
    u32 j = first % q;
    for (u32 i=first; i<stop; ++i) {
        /* Reverse Euclidean path for the cusp +/-u^-1/r, as in the audit. */
        u32 upper = r, lower = u;
        int symbol = 0;
        while (lower) {
            symbol += edges[(lower % 389)*389 + upper%389];
            u32 rem = upper % lower;
            upper = lower;
            lower = rem;
        }
        bins[j] += 2*symbol;
        u32 k = i ? period-i : 0, k_other = half-i;
        u32 e = i ? half-i : 0;
        full_linear += (i128)symbol*(k+k_other);
        full_quadratic += (i128)symbol*(binomial2(k)+binomial2(k_other));
        even_linear += (i128)(2*symbol)*e;
        even_quadratic += (i128)(2*symbol)*binomial2(e);
        reverse_full += (i128)symbol*(binomial2(i)+binomial2(i+half));
        reverse_even += (i128)(2*symbol)*binomial2(i);
        u = (u64)u * inverse_g % r;
        if (++j == q) j = 0;
    }
    i128 totals[] = {full_linear,full_quadratic,even_linear,even_quadratic,reverse_full,reverse_even};
    for (int i=0; i<6; ++i) {
        words[2*i] = (u64)totals[i];
        words[2*i+1] = (u64)(((unsigned __int128)totals[i])>>64);
    }
    return u;
}
