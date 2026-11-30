/* Weight-two cusp symbol using consecutive continued fractions. Integers stay
   below p^2 in the forward recurrence; this routine is for the second layer. */
typedef __UINT32_TYPE__ uint32_t;
typedef __INT32_TYPE__ int32_t;
typedef __INT8_TYPE__ int8_t;
typedef __INT64_TYPE__ int64_t;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
int layer_dll_main(void *module, unsigned int event, void *reserved) {
    (void)module; (void)event; (void)reserved;
    return 1;
}
#else
#define EXPORT
#endif

EXPORT void accumulate_layer(uint32_t lo, uint32_t hi, uint32_t p,
                             const int8_t *edges, const int32_t *inverse,
                             const int32_t *teich_digits, int64_t *histogram) {
    const uint32_t level = 389;
    const uint32_t modulus = p * p;
    uint32_t a = lo % p, digit = lo / p;
    for (uint32_t b = lo; b < hi; ++b) {
        if (a != 0) {
            uint32_t n = b, d = modulus, previous = 0, older = 1;
            int sum = 0;
            /* The exported plus table is even in the first row coordinate.
               The caller verifies this, so the alternating sign is immaterial. */
            while (d != 0) {
                uint32_t quotient = n / d, remainder = n % d;
                uint32_t current = quotient * previous + older;
                sum += edges[(previous % level) * level + current % level];
                older = previous;
                previous = current;
                n = d;
                d = remainder;
            }
            uint32_t j = ((digit + p - teich_digits[a]) * inverse[a]) % p;
            histogram[j] += 2 * sum;  /* the other class is -b */
        }
        if (++a == p) { a = 0; ++digit; }
    }
}
