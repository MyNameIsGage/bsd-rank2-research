/* Integral Manin path sums for a prime level. Projective edges use d/c. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define API __declspec(dllexport)
int layer_dll_main(void *h, unsigned int e, void *r) {
    (void)h; (void)e; (void)r; return 1;
}
#else
#define API
#endif

API int path_symbol(const i8 *edge, u32 level, u32 a, u32 denominator) {
    u32 previous = 0, current = 1;
    int total = 0;
    while (a) {
        u32 quotient = denominator / a, remainder = denominator % a;
        u32 next = (u32)((u64)quotient * current + previous);
        total += edge[(next % level) * level + current % level];
        previous = current;
        current = next;
        denominator = a;
        a = remainder;
    }
    return total;
}

API u64 mixed(const i8 *edge, u32 level, u32 l, u32 m, u32 q,
              const unsigned char *log_l, const unsigned char *log_m,
              u32 start, u32 stop, i64 *bins) {
    u32 n = l*m, x = start%l, y = start%m;
    u64 count = 0;
    for (u32 a=start; a<stop; ++a) {
        if (x && y) {
            bins[q*log_l[x] + log_m[y]] += 2*path_symbol(edge,level,a,n);
            count += 2;
        }
        if (++x==l) x=0;
        if (++y==m) y=0;
    }
    return count;
}

/* For each representative t of the two signs at depth one, visit ALL children t+kp.
   The signed parent mass is repeated once in each log bin. */
API u64 layer(const i8 *edge, u32 p, int trace, u32 first, u32 stop,
              const u32 *initial, const u32 *step, i64 *bins, i64 *parent_sum,
              i64 *bad_distributions) {
    u64 count=0;
    for (u32 t=first; t<stop; ++t) {
        int parent = path_symbol(edge,389,t,p);
        i64 sum=0;
        u32 j=initial[t];
        for (u32 k=0; k<p; ++k) {
            int s = path_symbol(edge,389,t+k*p,p*p);
            bins[j] += 2*s;
            sum += s;
            count += 2;
            j+=step[t]; if (j>=p) j-=p;
        }
        *parent_sum += 2*parent;
        if (sum!=(i64)trace*parent || j!=initial[t]) ++*bad_distributions;
    }
    return count;
}
