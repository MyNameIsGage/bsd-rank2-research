/* No libraries required. The small-prime integrator uses 64-bit intermediates.
   The fixed-point Fourier accumulator requires GCC/Clang unsigned __int128. */
#ifdef _WIN32
#define API __declspec(dllexport)
int rankfour_entry(void *module, unsigned reason, void *reserved) {
    (void)module; (void)reason; (void)reserved; return 1;
}
#else
#define API
#endif
typedef long long i64;
typedef unsigned long long u64;

/* q ~= exp(-2*pi/(m*sqrt(Q))) * 2^62. Bucket n by n mod m.
   The caller supplies an[0]=a_1 and zeroed buckets at scale 2^40. */
API int fold(const int *an, int nmax, int m, u64 q, i64 *bucket) {
    if (nmax<1 || nmax>3500000 || m<1 || q>=(1ULL<<62)) return 0;
    u64 w = 1ULL<<62;
    for (int n=1; n<=nmax; ++n) {
        int a = an[n-1];
        if (a>n || a< -n) return 0;
        w = (u64)(((unsigned __int128)w*q)>>62);
        bucket[n%m] += ((i64)(w>>22)*a)/n;
    }
    return 1;
}

static int mod(i64 x, int m) { int r=(int)(x%m); return r<0 ? r+m : r; }
static int power(int a, int b, int m) {
    int x=1;
    for (; b; b>>=1, a=mod((i64)a*a,m))
        if (b&1) x=mod((i64)x*a,m);
    return x;
}
static int inv(int a,int p) { return power(a,p*(p-1)-1,p*p); }

/* B[0..p-1], B[p]=infinity, as in section 3.3.
   For g v^-1=(A,B0;C,D), invert u=(B0+tD)/(A+tC).
   h[x] is the precomputed finite convolution. */
API int weighted(int p, const int *row, int total, int first, const int *h,
                 int A, int B0, int C, int D) {
    if (mod((i64)A*D-(i64)B0*C,p)!=1) return -1;
    if (mod(C,p)==0)
        return mod(((i64)A*first-(i64)B0*(total-row[p]))*power(D,p-2,p),p);
    int ci=power(C,p-2,p), x=mod((i64)D*ci,p);
    return mod(-(i64)A*ci*(total-row[x])-(i64)ci*ci*h[x],p);
}

/* Require a prime 5 <= p <= 1000, p-unit component count, S reduced mod p.
   One representative b of a pair. Arguments s2 and s1 are connected-period
   symbols at b/p^2 and b/p. S is the first Hecke moment mod p.
   Return constant and linear terms before doubling, including 1/c_infinity.
   At a root of the falling factorial we still evaluate its derivative. */
API int parent(int p,int r,int b,int ap,int components,int s2,int s1,int S,int *out) {
    if (p<5 || p>1000 || r<1 || r>=p || b%p==0 || ap%p==0) return 0;
    if (components%p==0 || S<0 || S>=p) return 0;
    for (int d=2; d*d<=p; ++d) if (p%d==0) return 0;
    int m=p*p, a=mod(ap,m);
    int alpha=mod(a-p*(inv(a,p)%p),m);
    int ia=inv(alpha,p), ia2=mod((i64)ia*ia,m), ia3=mod((i64)ia2*ia,m);
    int z=(power(mod(b,m*p),p-1,m*p)-1)/p;
    int half=(m+1)/2, numer=mod(z-(i64)p*(half%p)*(z%p)*(z%p),m);
    int denom=mod((i64)(p-1)*(1-(i64)p*half),m);
    int y=mod((i64)numer*inv(denom,p),m);
    int f=1, df=0, fac=1;
    for(int j=0;j<r;j++) {
        df=mod((i64)df*(y-j)+f,p);
        f=mod((i64)f*(y-j),m);
        fac=mod((i64)fac*(j+1),m);
    }
    int scale=inv(mod((i64)fac*components,m),p);
    int mass=mod((i64)ia2*s2-(i64)ia3*s1,m);
    out[0]=mod((i64)mod((i64)f*scale,m)*mass,m);
    out[1]=p*mod((i64)df*(scale%p)*(ia3%p)*(inv(mod(b,m),p)%p)*S,p);
    out[2]=y;
    return 1;
}
