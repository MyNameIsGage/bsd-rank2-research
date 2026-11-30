/* Weighted Hecke correspondence on tame-level Manin edges. All of the
   Cauchy-transform arithmetic lives in F_p. All final weights live in Z/p². */
typedef __INT64_TYPE__ i64;
typedef __INT32_TYPE__ i32;
typedef __UINT16_TYPE__ u16;
typedef __INT8_TYPE__ i8;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved; return 1;
}
#else
#define EXPORT
#endif

static inline i32 residue(i64 x, i32 p) {
    i32 v = (i32)(x % p);
    return v < 0 ? v + p : v;
}

/* image of infinity -> n/d, returning both the usual symbol and the
   weighted sum with weight t at the p finite Hecke cosets. */
static inline void evaluate(i32 n, i32 d, i32 p, const i32 *inv,
        const i32 *inv389, const i8 *symbols, const u16 *rows, i32 results[2]) {
    i32 a=1, c=0, old_a=0, old_c=1, sign=1;
    i32 plain=0;
    i64 weighted=0;
    while (d != 0) {
        i32 quotient=n/d, remainder=n%d;
        i32 b=quotient*a+old_a, f=quotient*c+old_c;
        i32 y=c%389 ? residue((i64)sign*(f%389)*inv389[c%389],389) : 389;
        plain += symbols[y];
        i32 A, B, C, D;
        if (y == 389) {
            A=sign*(a%p); B=b%p; C=residue(sign*(c%p),p); D=f%p;
        } else {
            B=sign*(a%p); D=sign*(c%p);
            A=residue((i64)B*y-b,p);
            C=residue((i64)D*y-f,p);
        }
        const u16 *row=rows+y*(3+2*p);
        if (C == 0) {
            weighted += ((i64)A*row[1]-(i64)B*row[0])*inv[residue(D,p)] % p;
        } else {
            i32 ci=inv[C], pole=residue((i64)D*ci,p);
            weighted -= ((i64)A*ci*(row[0]+row[2]-row[3+pole])
                        +(i64)ci*ci*row[3+p+pole]) % p;
        }
        old_a=a; old_c=c; a=b; c=f; sign=-sign;
        n=d; d=remainder;
    }
    results[0]=plain; results[1]=residue(weighted,p);
}

EXPORT void branch(i32 numerator, i32 p, const i32 *inv, const i32 *inv389,
        const i8 *symbols, const u16 *rows, i32 results[2]) {
    evaluate(numerator,p*p,p,inv,inv389,symbols,rows,results);
}

EXPORT void block(i32 first, i32 end, i32 p, const i32 *inv,
        const i32 *inv389, const i8 *symbols, const u16 *rows, const i32 *teich1,
        const i32 *teich2, const i32 *parent, i32 alpha_inv, i32 out[3]) {
    const i32 modulus=p*p, half=(p+1)/2;
    const i64 ia2=(i64)alpha_inv*alpha_inv%modulus;
    const i64 ia3=ia2*alpha_inv%modulus;
    i32 a=first%p, digit=first/p;
    i64 coarse_total=0, correction_total=0;
    for (i32 b=first;b<end;++b) {
        if (a != 0) {
            i32 val[2];
            evaluate(b,modulus,p,inv,inv389,symbols,rows,val);
            i32 j=residue((i64)(digit-teich1[a])*inv[a],p);
            i64 carry=((i64)teich1[a]+(i64)a*j-digit)/p;
            i64 second=teich2[a]+(i64)teich1[a]*j+(i64)a*(j*(i64)(j-1)/2)+carry;
            i32 h=residue(-(second%p)*inv[a],p);
            i64 log_index=j+(i64)p*h;
            i64 binom=(log_index*(log_index-1)/2)%modulus;
            i64 mass=(ia2*val[0]-ia3*parent[a])%modulus;
            coarse_total += binom*mass%modulus;
            correction_total += (ia3%p)*(j-half)%p*inv[a]%p*val[1]%p;
        }
        if (++a == p) { a=0; ++digit; }
    }
    out[0]=residue(coarse_total,modulus);
    out[1]=residue(correction_total,p);
    out[2]=residue(out[0]+(i64)p*out[1],modulus);
}
