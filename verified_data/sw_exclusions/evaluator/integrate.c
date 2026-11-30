/* Sums on parent discs; compiled against no runtime on Windows. */
typedef __INT64_TYPE__ i64;
typedef __INT32_TYPE__ i32;
typedef __UINT16_TYPE__ u16;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved; return 1;
}
#else
#define EXPORT
#endif

static inline i64 mod(i64 x, i64 m) {
    i64 r=x%m;
    return r<0 ? r+m : r;
}

/* An edge has columns (sgn*a,sgn*c), (b,f). With v the selected
   representative its change-of-row matrix [A,B;C,D] is edge * v^-1. */
EXPORT void branch(i64 numerator, i64 denominator, i32 p, i32 level,
        const i32 *inverse, const i32 *orbits, const i32 *reps,
        const i32 *symbols, const u16 *rows, i64 out[2]) {
    i64 a=1, c=0, older_a=0, older_c=1;
    i64 plain=0, weighted=0, sign=1;
    while (denominator) {
        i64 quotient=numerator/denominator, remainder=numerator%denominator;
        i64 b=quotient*a+older_a, f=quotient*c+older_c;
        i32 y=orbits[mod(sign*c,level)*level+f%level];
        plain+=symbols[y];
        const i32 *v=reps+4*y;
        i64 A=mod(sign*a*v[3]-b*v[2],p);
        i64 C=mod(sign*c*v[3]-f*v[2],p);
        i64 D=mod(f*v[0]-sign*c*v[1],p);
        const u16 *row=rows+y*(3+2*p);
        if (C==0) {
            i64 B=mod(b*v[0]-sign*a*v[1],p);
            weighted+=(A*row[1]-B*row[0])*inverse[D]%p;
        } else {
            i64 ci=inverse[C], pole=D*ci%p;
            weighted-=(A*ci*(row[0]+row[2]-row[3+pole])
                           +ci*ci*row[3+p+pole])%p;
        }
        older_a=a; older_c=c; a=b; c=f; sign=-sign;
        numerator=denominator; denominator=remainder;
    }
    out[0]=plain; out[1]=mod(weighted,p);
}

/* 3 <= p < 50000. The largest product of two representatives modulo p^2
   is < 50000^4 < 2^63. Disjoint blocks are at most 2 million centers. */
EXPORT void block(i64 first, i64 end, i32 p, i32 level,
        const i32 *inverse, const i32 *orbits, const i32 *reps,
        const i32 *symbols, const u16 *rows, const i32 *teich1,
        const i32 *teich2, const i32 *parent, i64 alpha_inv, i64 out[3]) {
    i64 q=(i64)p*p, half=(p+1)/2;
    i64 ia2=alpha_inv*alpha_inv%q, ia3=ia2*alpha_inv%q;
    i64 coarse=0, correction=0, count=0;
    for (i64 b=first;b<end;b++) {
        i32 r=b%p;
        if (!r) continue;
        i64 digit=b/p, val[2];
        branch(b,q,p,level,inverse,orbits,reps,symbols,rows,val);
        i64 j=mod((digit-teich1[r])*inverse[r],p);
        i64 carry=(teich1[r]+r*j-digit)/p;
        i64 second=teich2[r]+teich1[r]*j+r*(j*(j-1)/2)+carry;
        i64 h=mod(-(second%p)*inverse[r],p);
        i64 log_index=j+p*h;
        i64 binom=(log_index*(log_index-1)/2)%q;
        i64 mass=(ia2*val[0]-ia3*parent[r])%q;
        coarse+=binom*mass%q;
        correction+=(ia3%p)*(j-half)%p*inverse[r]%p*val[1]%p;
        count++;
    }
    out[0]=mod(coarse,q); out[1]=mod(correction,p); out[2]=count;
}
