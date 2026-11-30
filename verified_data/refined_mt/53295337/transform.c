/* Integer convolution for the real Rader transform and exact Manin paths. */
typedef __UINT32_TYPE__ u32;
typedef __UINT64_TYPE__ u64;
typedef __INT16_TYPE__ i16;
typedef __INT32_TYPE__ i32;
typedef __INT64_TYPE__ i64;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define API __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) { return 1; }
#else
#define API
#endif
enum { N=53295337, H=(N-1)/2, M=1<<26 };
#define AS 1073741824.0
#define BS 131072.0

/* First prime divisor for each composite in a block. */
API int coefficients(int start,int stop,const i16 *traces,int count,i32 *a,unsigned short *spf) {
    for(int p=2;p*p<=stop;++p) {
        /* Marking composite p as well is harmless. A smaller factor was visited first. */
        int k=(start+p)/p*p;
        if(k<p*p) k=p*p;
        for(;k<=stop;k+=p) if(!spf[k-start-1]) spf[k-start-1]=p;
    }
    int pos=0;
    for(int n=start+1;n<=stop;++n) {
        if(n==1) {a[1]=1;continue;}
        int p=spf[n-start-1];
        if(!p) {if(pos>=count)return -1;a[n]=traces[pos++];continue;}
        int m=n/p;
        i64 v=(i64)a[p]*a[m];
        if(m%p==0 && p!=N) v-=(i64)p*a[m/p];
        if(v>2147483647 || v< -2147483647) return -1;
        a[n]=(i32)v;
    }
    return pos;
}

/* Range reduction gives x/64 <= pi/8; 17th degree Taylor, then six squares. */
static double weight(int n) {
    double x=(-6.2831853071795864769/64)*n/N, v=1.0;
    for(int k=17;k>=1;--k) v=1+x*v/k;
    for(int k=0;k<6;++k) v*=v;
    return v;
}
API void fold(const i32 *a,double *v) {
    static double weights[4096];
    for(int i=0;i<4096;++i) weights[i]=weight(i);
    for(int start=0;start<=4*N;start+=4096) {
        double base=weight(start);
        for(int i=(start==0);i<4096 && start+i<=4*N;++i) {
            int n=start+i, j=n%N;
            if(j>H) j=N-j;
            v[j]+=((double)a[n]/n)*(base*weights[i]);
        }
    }
}
/* Real cosine with argument in [-pi/2,pi/2], degree 24. */
static double cosine(int t) {
    if(t>H) t=N-t;
    int reflect=4*t>N;
    double x=(reflect?(N-2*t):2*t)*(3.14159265358979323846/N), v=1;
    for(int k=24;k>=2;k-=2) v=1.0-(x*x)*v/(k*(k-1));
    return reflect?-v:v;
}
static i64 nearest(double v) {return (i64)(v<0?v-0.5:v+0.5);}
API u64 pack(int gen,const double *folded,i64 *a,i32 *b) {
    u32 t=1;
    u64 norm=0;
    for(int j=0;j<H;++j) {
        u32 index=t>H?N-t:t;
        i64 value=nearest(AS*folded[index]);
        norm+=value<0?-value:value;
        a[j?H-j:0]=value;
        b[j]=(i32)nearest(BS*cosine(t));
        t=(u64)t*gen%N;
    }
    return t==N-1?norm:0;
}

/* Non-scaled residues. Stage twiddles carry floor(2^32*w/p) (Shoup reduction). */
typedef struct {u32 w, ratio;} twiddle;
static u32 powmod(u32 x,u32 n,u32 p) {
    u32 r=1;
    while(n) {if(n&1)r=(u64)r*x%p;x=(u64)x*x%p;n>>=1;}
    return r;
}
API int roots(u32 p,u32 generator,int inverse,twiddle *t) {
    if((p-1)%M || powmod(generator,(p-1)/2,p)!=p-1) return 0;
    for(u32 h=1;h<M;h*=2) {
        u32 step=powmod(generator,(p-1)/(2*h),p), w=1;
        if(inverse) step=powmod(step,p-2,p);
        for(u32 j=0;j<h;++j) {
            t[h+j].w=w;t[h+j].ratio=((u64)w<<32)/p;
            w=(u64)w*step%p;
        }
        if(w!=p-1) return 0;
    }
    return 1;
}
static inline u32 times(u32 x,twiddle t,u32 p) {
    u32 q=((u64)x*t.ratio)>>32;
    u32 a=x*t.w-q*p;
    return a>=p?a-p:a;
}
static inline u32 plus(u32 x,u32 y,u32 p) {u32 s=x+y;return s>=p?s-p:s;}
static inline u32 minus(u32 x,u32 y,u32 p) {return x>=y?x-y:x+p-y;}
API void stage(u32 *a,u32 p,u32 h,const twiddle *tw,int inverse,u32 lo,u32 hi) {
    while(lo<hi) {
        u32 j=lo&(h-1), base=2*(lo-j), end=h<hi-lo+j?h:hi-lo+j;
        lo+=end-j;
        for(;j<end;++j) {
            u32 x=a[base+j],y=a[base+h+j];
            if(inverse) y=times(y,tw[h+j],p);
            a[base+j]=plus(x,y,p);
            u32 d=minus(x,y,p);
            a[base+h+j]=inverse?d:times(d,tw[h+j],p);
        }
    }
}
API void load_inputs(const i64 *a,const i32 *b,u32 p,u32 *x,u32 *y) {
    for(int i=0;i<H;++i) {
        i64 v=a[i]%(i64)p; x[i]=v<0?v+p:v;
        y[i]=b[i]<0?b[i]+p:(u32)b[i];
    }
}
API void product(u32 *x,const u32 *y,u32 p) {
    u32 s=powmod(M,p-2,p);
    for(int i=0;i<M;++i) x[i]=((u64)x[i]*y[i]%p)*s%p;
}
API void cycle(const u32 *x,u32 p,u32 *out) {
    for(int j=0;j<H;++j) out[j]=plus(x[j],x[j+H],p);
}
API double edges(const u32 *x,const u32 *y,u32 p,u32 q,u32 gen,double omega,
                 i64 *v,i8 *edge,u32 *inv) {
    u32 ip=powmod(p%q,q-2,q), t=1;
    i64 prod=(i64)p*q;
    for(int j=0;j<H;++j) {
        u32 residue=minus(y[j],x[j]%q,q);
        i64 c=(i64)x[j]+(i64)p*((u64)residue*ip%q);
        if(c>prod/2) c-=prod;
        v[t>H?N-t:t]=c;
        t=(u64)t*gen%N;
    }
    inv[1]=1;
    for(u32 i=2;i<N;++i) inv[i]=N-(u64)(N/i)*inv[N%i]%N;
    double worst=0;
    for(int i=1;i<=H;++i) {
        u32 j=inv[i]; if(j>H)j=N-j;
        double z=2.0*(v[j]-v[i])/(AS*BS*omega);
        i64 k=nearest(z);
        if(k>127 || k< -127)return 1e8;
        edge[i]=edge[N-i]=(i8)k;
        double e=z-k;if(e<0)e=-e;if(e>worst)worst=e;
    }
    return worst;
}
API void bins(u32 q,u32 r,u32 invg,const u32 *inv,const i8 *edge,i64 *bins) {
    u32 u=1,j=0;
    for(u32 i=0;i<(r-1)/2;++i) {
        u32 x=r,y=u; int sum=0;
        while(y) {
            u32 a=y%N;
            if(a)sum+=edge[(u64)(x%N)*inv[a]%N];
            u32 rem=x%y;x=y;y=rem;
        }
        bins[j]+=sum;
        u=(u64)u*invg%r;if(++j==q)j=0;
    }
}
