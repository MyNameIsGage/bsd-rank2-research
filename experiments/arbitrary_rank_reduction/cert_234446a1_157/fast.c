/* Same pinned fold, weighted and parent functions as the small-prime run. */
#include "../kernel.c"

enum { L = 117223, W = L+1 };

/* Farey walk from infinity to x/y. Consecutive convergents have alternating
   determinant. Only the signed bottom pair is needed for the Manin symbol. */
API int cusp(int x, int y, const int *manin, const int *inverse) {
    if (!y) return 0;
    if (y < 0) { x = -x; y = -y; }
    x = mod(x, y);
    int prev = 1, cur = 0, sign = 1, value = 0;
    while (y) {
        int next = (x/y)*cur + prev;
        int parity = next % 2 ? cur % 2 : 2;
        int z = next % L ? mod((i64)sign*cur*inverse[next%L], L) : L;
        value += manin[parity*W+z];
        prev = cur;
        cur = next;
        sign = -sign;
        int rem = x % y;
        x = y;
        y = rem;
    }
    return value;
}

/* The caller checks the integral Hecke relation and supplies inverse_p[0]=0.
   H[x] is the full finite inverse convolution, including a zero at the pole. */
API int hecke(int p, int a, int b, int c, int d, const int *manin,
              const int *inverse, const int *inverse_p, int *row, int *h) {
    int total = 0;
    for (int u=0; u<p; ++u) {
        row[u] = cusp(b+u*d, p*d, manin, inverse) - cusp(a+u*c, p*c, manin, inverse);
        total += row[u];
    }
    row[p] = cusp(p*b, d, manin, inverse) - cusp(p*a, c, manin, inverse);
    for (int x=0; x<p; ++x) {
        i64 sum = 0;
        for (int u=0; u<p; ++u) sum += (i64)row[u]*inverse_p[u+p-x];
        h[x] = mod(sum, p);
    }
    return total+row[p];
}

/* Independent path: all depth-three units, no transport, pairing or Taylor
   expansion. The log table is indexed by (a^(p-1) mod p^3 - 1)/p. */
API int layer(int p, int ia, const int *manin, const int *inverse,
              const int *logs, int *out) {
    if (p < 5 || p > 157) return 0;
    int m = p*p, cube = p*m;
    int ia3 = power(ia, 3, m), ia4 = mod((i64)ia3*ia, m);
    int inv48 = inv(48, p);
    for (int b=1; b<m; ++b) if (b % p) {
        int *r = out + b*9;
        r[0] = cusp(b, m, manin, inverse);
        r[1] = cusp(b, p, manin, inverse);
        i64 first = 0, direct = 0, moments[5] = {0,0,0,0,0};
        for (int t=0; t<p; ++t) {
            int a = b+t*m, s = cusp(a, cube, manin, inverse);
            int mu = mod((i64)ia3*s-(i64)ia4*r[0], m);
            int y = logs[(power(a, p-1, cube)-1)/p];
            int yk = 1;
            for (int k=0; k<=4; ++k) {
                moments[k] += (i64)mu*yk;
                yk = mod((i64)yk*y, m);
            }
            i64 fall = (i64)y*(y-1)*(y-2)*(y-3);
            direct += (i64)mu*mod(fall, m)*inv48;
            first += (i64)t*s;
        }
        r[2] = mod(first, p);
        r[3] = mod(direct, m);
        for (int k=0; k<=4; ++k) r[4+k] = mod(moments[k], m);
    }
    return 1;
}

/* For the unpaired raw integrator permute the finite entries directly.
   Unlike weighted(), we never use J or H here. */
API int relabel(int p, const int *row, const int *ip, int A, int B, int C, int D) {
    i64 sum = 0;
    for (int t=1; t<p; ++t) {
        int den = (A+t*C)%p;
        int u = den ? ((B+t*D)*ip[den])%p : p;
        sum += (i64)t*row[u];
    }
    return mod(sum, p);
}
