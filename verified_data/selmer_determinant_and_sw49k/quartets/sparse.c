/* Paired integral symbols for prime level N, restricted to nonzero-log cusps.
   Two periodic masks together give exactly the 16 contributing CRT bins. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT8_TYPE__ i8;
typedef __INT64_TYPE__ i64;
#ifdef _WIN32
#define API __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) { return 1; }
#else
#define API
#endif

enum { N = 53295337, SMALL = 1024 };

API void build_masks(u32 period, const i8 *classes, u64 *masks) {
    u64 mask=0;
    for (int j=63; j>=0; --j) mask = (mask<<1) | (classes[j%period]>=0);
    for (u32 i=0; i<period; ++i) {
        masks[i]=mask;
        mask=(mask>>1) | ((u64)(classes[(i+64)%period]>=0)<<63);
    }
}

/* All Euclidean suffixes starting with x < SMALL are reused exactly.
   The largest possible absolute suffix is bounded by 16 * max |edge|. */
API void build_tail(const i8 *edges, const u32 *inverse, short *tail) {
    for (u32 x=1; x<SMALL; ++x) {
        for (u32 z=1; z<x; ++z) {
            u32 index=(u64)x*inverse[z]%N;
            tail[x*SMALL+z]=edges[index]+tail[z*SMALL+x%z];
        }
    }
}

static inline int symbol(u32 x, u32 z, const i8 *edges, const u32 *inverse,
                         const short *tail) {
    int result=0;
    while (z && x>=SMALL) {
        u32 numerator = x%N;
        u32 inv = inverse[z%N];
        /* Entries zero or infinity both have value zero. */
        result+=edges[(u64)numerator*inv%N];
        u32 next=x%z;
        x=z;
        z=next;
    }
    return result + (z ? tail[x*SMALL+z] : 0);
}

API void accumulate(u32 n, u32 first, u32 stop, u32 left, u32 right,
                    const i8 *lc,const i8 *rc,const u64 *lm,const u64 *rm,
                    const i8 *edges,const u32 *inverse,const short *tail,
                    i64 *bins, i64 *counts) {
    u32 i=first%left, j=first%right;
    for (u32 y=first; y<stop; y+=64) {
        u64 mask=lm[i]&rm[j];
        if(stop-y<64) mask &= (((u64)1<<(stop-y))-1);
        while(mask) {
            u32 bit=__builtin_ctzll(mask);
            mask &= mask-1;
            u32 index=4*lc[i+bit]+rc[j+bit];
            bins[index]+=symbol(n,y+bit,edges,inverse,tail);
            counts[index]++;
        }
        i+=64; if(i>=left)i-=left;
        j+=64; if(j>=right)j-=right;
    }
}
