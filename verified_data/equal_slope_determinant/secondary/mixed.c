/* Project-specific continued-fraction symbol, with its existing lookup convention. */
#include "../../refined_mt/194040/bins.c"

EXPORT i64 mixed_slice(const u8 *lookup, const i16 *edges, u32 l, u32 m,
                       const u8 *log_l, const u8 *log_m, u32 start, u32 end) {
    i64 sum = 0;
    for (u32 a = start; a < end; ++a) {
        /* Both nonunits and units with a zero logarithm contribute zero. */
        u32 weight = (u32)log_l[a % l] * log_m[a % m];
        if (weight)
            sum += (i64)weight * twice_symbol(lookup, edges, a, l * m);
    }
    return sum;
}
