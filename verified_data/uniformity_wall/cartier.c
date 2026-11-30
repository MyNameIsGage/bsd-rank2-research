/* Cartier coefficients of f(x)^((p-1)/2), for f=x^3+x^2-2x+1/4.
   Reverse f so only its top (p+1)/2 coefficients are needed. */
typedef __INT64_TYPE__ i64;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) { return 1; }
#else
#define EXPORT
#endif

static i64 mod(i64 n, int p) {
    i64 r = n % p;
    return r < 0 ? r+p : r;
}

static i64 inverse(i64 v, int p) {
    i64 result = 1;
    for (int k = p-2; k; k >>= 1) {
        if (k & 1) result = result*v % p;
        v = v*v % p;
    }
    return result;
}

EXPORT void cartier(int p, int *out) {
    int m = (p-1)/2;
    i64 quarter = inverse(4,p), fact = 1, s0 = 1, s1 = 0, s2 = 0;
    i64 r = m+1;
    /* s0 = (k-1)! [X^(k-1)] (1+X-2X^2+X^3/4)^m.
       Differentiate and multiply by the cubic to obtain the recurrence.
       For p<=200000 each product below fits a signed 64-bit integer. */
    for (i64 k=1; k<=m+1; ++k) {
        i64 c1 = (r-k);
        i64 c2 = -2*(2*r-k)*(k-1) % p;
        i64 c3 = (3*r-k)*(k-1) % p * (k-2) % p * quarter % p;
        i64 s = mod(c1*s0 + c2*s1 + c3*s2,p);
        fact = fact*k % p;
        s2 = s1; s1 = s0; s0 = s;
    }
    i64 invfact = inverse(fact,p);
    out[0] = (int)(s1*(m+1) % p * invfact % p);
    out[1] = (int)(s0*invfact % p);
}
