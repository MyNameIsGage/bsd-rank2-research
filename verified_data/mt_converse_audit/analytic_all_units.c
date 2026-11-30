/* Independent point counts and an unfurled, all-unit modular-symbol sum. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved; return 1;
}
#else
#define EXPORT
#endif

EXPORT int trace_odd(u32 p, unsigned char *squares) {
    for (u32 i=0;i<p;++i) squares[i]=0;
    for (u32 y=1;y<=p/2;++y) squares[(y*y)%p]=1;
    /* Successive differences of 4x³+4x²−8x+1 start with 0,32,24. */
    u32 d=1, first=0, second=32%p;
    int trace=0;
    for (u32 x=0;x<p;++x) {
        if (d) trace += squares[d] ? -1 : 1;
        d=(d+first)%p; first=(first+second)%p; second=(second+24)%p;
    }
    return trace;
}

EXPORT u32 sum_all(u32 q, u32 r, u32 inv_g, u32 seed, u32 start, u32 end,
                   const i8 *edges, i64 *bins, u32 *counts) {
    u32 u=seed, j=start%q;
    for (u32 i=start;i<end;++i) {
        /* u=g^(-i). In reverse order the Euclidean remainders of (r,u)
           are the successive convergent denominators of the cusp ±g^i/r.
           The component-period symbol is even. No ± pair is skipped. */
        u32 upper=r,lower=u;
        int symbol=0;
        while (lower) {
            symbol+=edges[(lower%389)*389+(upper%389)];
            u32 rem=upper%lower;
            upper=lower; lower=rem;
        }
        bins[j]+=symbol;
        ++counts[j];
        u=(u64)u*inv_g%r;
        if (++j==q) j=0;
    }
    return u;
}
