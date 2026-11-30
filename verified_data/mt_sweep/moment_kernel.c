/* Classical plus Manin-symbol sums in positive discrete-log bins.
   Integer recurrence and accumulator bounds are checked by moment_search.py. */
typedef __UINT64_TYPE__ u64;
typedef __UINT32_TYPE__ u32;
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

/* At a/r the first quotient is zero. Its edge is the infinity row,
   verified to have value zero on this curve. At later steps take the row
   from successive convergent denominators. The table is even in sign. */
static inline int cusp(u64 a, u64 r, const i8 *edges) {
    u64 x=r, y=a, last=0, current=1;
    int value=0;
    while (y) {
        u64 quotient=x/y, next=last+quotient*current;
        value+=edges[(current%389)*389+next%389];
        u64 remainder=x-quotient*y;
        last=current; current=next; x=y; y=remainder;
    }
    return value;
}

EXPORT void accumulate(u64 r, u32 q, u32 g, u64 a, u64 first, u64 stop,
                       u64 initial_exponent, u64 reflection, u64 ray_half,
                       const i8 *edges, i64 *bins) {
    u32 j=(first+initial_exponent)%q;
    u32 opposite=(reflection%q+q-j)%q;
    for (u64 i=first;i<stop;++i) {
        int value=2*cusp(a,r,edges);
        bins[j]+=value;
        /* In exponent coordinates about the reflection center these are
           precisely the fixed points. Their ± pair is already counted. */
        if (2*i+(reflection&1)!=ray_half && !(i==0 && !(reflection&1)))
            bins[opposite]+=value;
        if (++j==q) j=0;
        opposite=opposite ? opposite-1 : q-1;
        a=(a*g)%r;
    }
}
