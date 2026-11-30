/* Independent ray-bin evaluator for the plus modular symbol, continued-fraction path sum.
   Written from scratch for the independent w-test; nothing from verified_data/ is used.

   Input table: manin table as produced by manin_numeric.py, passed as text of
   N+1 integers equal to 2*M+(Manin symbol) (entry d<N is (1:d), entry N is (0:1)).
   For each (q, r, g) on stdin:  bins B_j = sum_{a: log_g a = j mod q} M+(a/r)  over all a
   in (Z/r)^x (both signs), j in [0,q-1];  H = sum_a binom((-log_g a) mod q, 2) M+(a/r).
   M+(a/r) := M+({inf -> a/r}) = sum over convergents p_k/q_k of a/r of the Manin symbol
   (q_k : (-1)^(k-1) q_{k-1}).
   Output line: q r g H B_0 ... B_{q-1}   (all exact integers; doubled values halved at end)

   Usage: hsum TABLEFILE N  < jobs.txt
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static int N;
static int64_t *T2;   /* doubled table */
static int *inv;      /* inverses mod N */

static int64_t msym2(int64_t c, int64_t d) { /* 2*value of Manin symbol (c:d), c,d any ints */
    int64_t cm = c % N; if (cm < 0) cm += N;
    int64_t dm = d % N; if (dm < 0) dm += N;
    if (cm == 0) return T2[N];
    return T2[(dm * inv[cm]) % N];
}

static int64_t mplus2(int64_t a, int64_t r) { /* 2*M+({inf -> a/r}), 0<a<r, gcd=1 */
    int64_t qkm1 = 0, qk = 1;   /* q_{-1}=0, q_0=1 (a0 = 0 since a<r) */
    int k = 0;
    int64_t s = msym2(1, 0);    /* k=0: (q_0 : (-1)^{-1} q_{-1}) = (1:0) -> {inf -> 0} */
    int64_t x = r, y = a;       /* continued fraction of a/r = [0; r/a ...] */
    /* convergents beyond 0: partial quotients of r/a */
    while (y != 0) {
        int64_t t = x / y, rem = x % y;
        int64_t qn = t * qk + qkm1;
        qkm1 = qk; qk = qn; k++;
        /* symbol (q_k : (-1)^(k-1) q_{k-1}) */
        int64_t sgn = (k % 2 == 1) ? 1 : -1;
        s += msym2(qk, sgn * qkm1);
        x = y; y = rem;
    }
    return s;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage\n"); return 1; }
    N = atoi(argv[2]);
    T2 = malloc(sizeof(int64_t) * (N + 1));
    inv = malloc(sizeof(int) * N);
    FILE *f = fopen(argv[1], "r");
    for (int i = 0; i <= N; i++) { long long v; if (fscanf(f, "%lld", &v) != 1) return 2; T2[i] = v; }
    fclose(f);
    inv[0] = 0;
    for (int i = 1; i < N; i++) for (int j = 1; j < N; j++) if ((int64_t)i * j % N == 1) { inv[i] = j; break; }
    long long q, r, g;
    while (scanf("%lld %lld %lld", &q, &r, &g) == 3) {
        int64_t B2[64] = {0};
        int64_t half = (r - 1) / 2;
        int64_t a = 1;
        /* a and -a = a*g^half lie in the same bin since q | half; loop half and double */
        for (int64_t k = 0; k < half; k++) {
            B2[k % q] += mplus2(a, r) + mplus2(r - a, r);
            a = (a * g) % r;
        }
        /* doubled bins -> bins */
        long long B[64]; long long H = 0; int ok = 1;
        for (int j = 0; j < q; j++) {
            if (B2[j] % 2) ok = 0;
            B[j] = B2[j] / 2;
            long long jj = (q - j) % q;  /* (-j) mod q */
            H += B[j] * (jj * (jj - 1) / 2);
        }
        printf("%lld %lld %lld %lld", q, r, g, H);
        for (int j = 0; j < q; j++) printf(" %lld", B[j]);
        printf("%s\n", ok ? "" : " ODD");
        fflush(stdout);
    }
    return 0;
}
