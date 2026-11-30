/* Sum four-element Fricke/sign orbits using the twice-normalized even cochain. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT64_TYPE__ i64;
typedef __INT16_TYPE__ i16;
typedef __UINT8_TYPE__ u8;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *a, unsigned b, void *c) { (void)a; (void)b; (void)c; return 1; }
#else
#define EXPORT
#endif
static u32 index_line(const u8 *l, u32 c, u32 d) {
    u32 i=l[(c%8)*8+d%8];
    i=i*12+l[64+(c%9)*9+d%9];
    i=i*6+l[145+(c%5)*5+d%5];
    i=i*56+l[170+(c%49)*49+d%49];
    return i*12+l[2571+(c%11)*11+d%11];
}
EXPORT int twice_symbol(const u8 *lookup, const i16 *edges, u32 a, u32 r) {
    u32 x=r,y=a,c=0,d=1;
    int v=0;
    while(y) {
        u32 m=x/y, t=c+m*d;
        v+=edges[index_line(lookup,d,t)];
        c=d;d=t;
        u32 rem=x-m*y;
        x=y;y=rem;
    }
    return v;
}
EXPORT void bins(const u8 *l,const i16 *edges,u32 r,u32 q,u32 g,u32 a,u32 first,
                 u32 stop,u32 jstart,u32 reflection,i64 *result) {
    u32 j=(first+jstart)%q,opp=(reflection%q+q-j)%q,n=(r-1)/2;
    for(u32 i=first;i<stop;++i) {
        int v=twice_symbol(l,edges,a,r);
        result[j]+=v;
        if(2*i+(reflection&1)!=n && !(i==0 && !(reflection&1))) result[opp]+=v;
        if(++j==q) j=0;
        opp=opp?opp-1:q-1;
        a=(u64)a*g%r;
    }
}
