/* Necessary exponent test for 389a1, using a conservative Hasse interval.
   The integral model is isomorphic at r > 3 to
   Y^2 = X^3 - 3024 X + 46224, with (X,Y)=(36x+12,216y+108). */
typedef __UINT64_TYPE__ u64;
typedef __UINT32_TYPE__ u32;
typedef unsigned __int128 u128;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *a, unsigned b, void *c) { (void)a; (void)b; (void)c; return 1; }
#else
#define EXPORT
#endif

typedef struct { u64 p, inv, one, curve_a; } Field;
typedef struct { u64 x, y, z; } Point;
typedef struct { u64 x, z2; } Xpoint;

static inline u64 plus(Field f, u64 a, u64 b) {
    u64 c = a+b;
    return c >= f.p ? c-f.p : c;
}
static inline u64 minus(Field f, u64 a, u64 b) {
    return a>=b ? a-b : a+f.p-b;
}
static inline u64 times(Field f, u64 a, u64 b) {
    u128 t=(u128)a*b;
    u64 m=(u64)t*f.inv;
    u64 z=(t+(u128)m*f.p)>>64;
    return z>=f.p ? z-f.p : z;
}
static inline u64 twice(Field f, u64 a) { return plus(f,a,a); }
static Field field(u64 p) {
    u64 x=1;
    for (unsigned i=0; i<6; ++i) x*=2-p*x;
    u64 one=(-p)%p;
    Field f={p,-x,one,p-(3024*one)%p};
    return f;
}
static Point dbl(Field f, Point p) {
    u64 yy=times(f,p.y,p.y), xx=times(f,p.x,p.x), zz=times(f,p.z,p.z);
    u64 s=twice(f,twice(f,times(f,p.x,yy)));
    u64 m=plus(f,plus(f,xx,twice(f,xx)),times(f,f.curve_a,times(f,zz,zz)));
    u64 x=minus(f,times(f,m,m),twice(f,s));
    u64 y=minus(f,times(f,m,minus(f,s,x)),twice(f,twice(f,twice(f,times(f,yy,yy)))));
    Point out={x,y,twice(f,times(f,p.y,p.z))};
    return out;
}
static Point add(Field f, Point a, Point b) {
    if (!a.z) return b;
    if (!b.z) return a;
    u64 z1=times(f,a.z,a.z), z2=times(f,b.z,b.z);
    u64 u1=times(f,a.x,z2), u2=times(f,b.x,z1);
    u64 s1=times(f,a.y,times(f,b.z,z2)), s2=times(f,b.y,times(f,a.z,z1));
    u64 h=minus(f,u2,u1), d=minus(f,s2,s1);
    if (!h) return !d ? dbl(f,a) : (Point){0,0,0};
    u64 h2=times(f,h,h), h3=times(f,h2,h), v=times(f,u1,h2);
    u64 x=minus(f,minus(f,times(f,d,d),h3),twice(f,v));
    return (Point){x,minus(f,times(f,d,minus(f,v,x)),times(f,s1,h3)),times(f,h,times(f,a.z,b.z))};
}
static Point scale(Field f, Point base, u64 n) {
    Point result={0,0,0};
    if (!n) return result;
    unsigned bit=63-__builtin_clzll(n);
    result=base;
    while (bit--) {
        result=dbl(f,result);
        if ((n>>bit)&1) result=add(f,result,base);
    }
    return result;
}
/* Compare x-coordinates only. A match with the opposite sign can give an
   extra survivor, which is then checked by PARI's exact group calculation. */
static int possible(Field f, u32 q, u64 start, u32 width, u64 px) {
    Point p={px*f.one%f.p,108*f.one%f.p,f.one}, step=scale(f,p,q);
    if (!step.z) return 1;
    u32 stride=1;
    while (stride*stride<width) ++stride;
    Xpoint baby[129];
    Point walk=step;
    for (u32 i=1; i<stride; ++i) {
        baby[i]=(Xpoint){walk.x,times(f,walk.z,walk.z)};
        walk=add(f,walk,step);
    }
    Point giant=scale(f,step,start), jump=walk;
    for (u32 offset=0; offset<width; offset+=stride) {
        if (!giant.z) return 1;
        u64 gz=times(f,giant.z,giant.z);
        for (u32 i=1; i<stride && i+offset<width; ++i)
            if (baby[i].z2 && times(f,giant.x,baby[i].z2)==times(f,baby[i].x,gz))
                return 1;
        giant=add(f,giant,jump);
    }
    return 0;
}
EXPORT u64 search_block(u32 q, u64 first, u32 count, u32 bound, const u32 *primes,
                        const u32 *roots, u32 prime_count, unsigned char *composite,
                        u64 *survivors, u64 *stats) {
    u64 step=2*(u64)q*q, last=first+count, kept=0, seen=0, first_pass=0;
    for (u32 i=0; i<prime_count; ++i) {
        u32 p=primes[i];
        u64 j=(roots[i]+p-first%p)%p;
        for (; j<count; j+=p)
            if (1+step*(first+j)!=p) composite[j]=1;
    }
    for (u64 k=first; k<last; ++k) {
        u64 r=1+step*k;
        if (composite[k-first] || r==389) continue;
        ++seen;
        u64 lo=2*k>bound ? 2*k-bound : 0;
        u32 width=2*k+bound-lo+1;
        Field f=field(r);
        if (possible(f,q,lo,width,12)) {
            ++first_pass;
            if (possible(f,q,lo,width,48)) survivors[kept++]=r;
        }
    }
    stats[0]=seen; stats[1]=first_pass;
    return kept;
}
