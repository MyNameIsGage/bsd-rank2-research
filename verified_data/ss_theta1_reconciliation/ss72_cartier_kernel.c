/*
 * Freestanding O(p) Cartier recurrence kernel for E = 389a1:
 *   g(x) = x^3 + x^2 - 2x + 1/4,  j = (p - 1) / 2.
 * Computes A = [x^(p-1)] g(x)^j mod p and B = [x^(p-2)] g(x)^j mod p.
 * Caller supplies scratch buffer inv of length >= p (uint32).
 */
typedef unsigned int u32;
typedef unsigned long long u64;

int __stdcall cartier_dll_main(void *h, u32 r, void *res) {
    (void)h; (void)r; (void)res;
    return 1;
}

__declspec(dllexport) void cartier_AB_389a1(u64 p, u32 *inv, u64 *out_A, u64 *out_B) {
    u64 j = (p - 1) >> 1;
    inv[0] = 0;
    inv[1] = 1;
    for (u64 k = 2; k < p; k++) {
        inv[k] = (u32)((p - (p / k)) * (u64)inv[p % k] % p);
    }

    u64 c_m3 = 0, c_m2 = 0, c_m1 = 1;
    u64 j3 = (3 * j) % p;
    for (u64 k = 1; k < p; k++) {
        u64 a1 = (2 * k + p - 1) % p;
        u64 a2 = (p + 1 - k) % p;
        u64 km3 = (k >= 3) ? (k - 3) : (p + k - 3);
        u64 a3 = (j3 + p - km3) % p;

        u64 rhs = (a1 * c_m1 + a2 * c_m2 + a3 * c_m3) % p;
        rhs = (4 * rhs) % p;
        u64 c_k = (rhs * (u64)inv[k]) % p;

        c_m3 = c_m2;
        c_m2 = c_m1;
        c_m1 = c_k;
    }
    *out_A = c_m1;
    *out_B = c_m2;
}
