/* Denominators are unsigned up to 2^32-1; convergent products use 64 bits. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __UINT8_TYPE__ u8;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *h, unsigned reason, void *arg) { return 1; }
#else
#define EXPORT
#endif

EXPORT int symbol(const i8 *edges, u32 a, u32 n) {
    u32 x=n, y=a, prev=0, den=1;
    int sum=0;
    while (y) {
        const u32 quotient=x/y, remainder=x-quotient*y;
        /* A denominator of a convergent to a/n is at most n. */
        const u32 next=(u32)((u64)quotient*den+prev);
        sum+=edges[(next%389)*389+den%389];
        prev=den; den=next;
        x=y; y=remainder;
    }
    return sum;
}

EXPORT u64 accumulate(const i8 *edges, u32 n, u32 q, u32 l, u32 m,
                      const u8 *left, const u8 *right,
                      u32 first, u32 stop, i64 *bins) {
    u64 count=0;
    u32 i=first%l, j=first%m;
    for (u32 a=first; a<stop; ++a) {
        if (i && j) {
            bins[left[i]*q+right[j]]+=2*symbol(edges,a,n);
            count+=2;
        }
        if (++i==l) i=0;
        if (++j==m) j=0;
    }
    return count;
}
