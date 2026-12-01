/* On 389a1 a path to a/n is a sum of oriented Manin edges. For the
   plus symbol the table is even, so alternating signs in the first
   column of the consecutive-convergent matrices may be omitted. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT32_TYPE__ i32;
typedef __INT64_TYPE__ i64;
#ifdef _WIN32
#define EXPORTED __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved; return 1;
}
#else
#define EXPORTED
#endif

EXPORTED i32 symbol(u32 a, u32 n, const i32 *edges) {
    u32 previous=0, denominator=1;
    i32 value=0;
    while (a) {
        u32 quotient=n/a, remainder=n%a;
        /* Each convergent denominator is at most the original n (<2^32). */
        u32 next=(u32)((u64)quotient*denominator+previous);
        value+=edges[(next%389)*389+denominator%389];
        previous=denominator; denominator=next; n=a; a=remainder;
    }
    return value;
}

/* For each positive parent t < q/2, visit all q children, even when
   t+k*q exceeds INT32_MAX. The opposite parent contributes identically.
   Each chunk has <=512 parents and bounded int64 signed moments. */
EXPORTED void block(u32 q, i32 trace, u32 first, u32 stop,
                    const i32 *edges, const u32 *jbase, const u32 *inverse,
                    i64 *moments) {
    u32 n=(u32)((u64)q*q);
    for (u32 t=first;t<stop;t++) {
        i32 parent=symbol(t,q,edges);
        i64 children=0;
        u32 j=jbase[t-first], step=inverse[t-first];
        i64 linear=0, quadratic=0, parent_linear=0, parent_quadratic=0;
        for (u32 k=0;k<q;k++) {
            u32 a=(u32)((u64)q*k+t);
            i32 s=symbol(a,n,edges);
            u64 w=(u64)j*(j ? j-1 : 0)/2;
            if(q!=139) w%=q; /* retain unreduced weights for exact GP control */
            children+=s;
            linear+=(i64)j*s; quadratic+=(i64)w*s;
            parent_linear+=j; parent_quadratic+=(i64)w;
            j+=step; if(j>=q) j-=q;
        }
        if(children!=(i64)trace*parent || j!=jbase[t-first]) moments[7]++;
        moments[0]+=2*children; moments[1]+=2*linear; moments[2]+=2*quadratic;
        moments[3]+=2*(i64)q*parent; moments[4]+=2*parent_linear*parent;
        moments[5]+=2*parent_quadratic*parent; moments[6]+=2*q;
    }
}
