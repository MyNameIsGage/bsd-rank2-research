# Registered arithmetic checks

Test whether the rank-three residual cyclotomic height, pulled to the visible basis with Weil multiplier 2, and the rank-one and cubic coefficients on E give square 4 via a single characteristic generator. Compute each height at two precisions, test its restriction to the known rational line, and recalculate the coefficient digits from certified paired symbols. A second-curve check against Mazur–Rubin’s published 1058C1 matrix will fix the height convention. Each GP invocation is capped at 70 seconds.

The printed 1058C1 matrix failed the first check at its marked basis. Independently test the precise formula of Balakrishnan–Besser Corollary 4.3 against the complete five published digits of the single-point Mazur–Stein–Tate example on 37a1. On 196794, also recompute the height matrix modulo 5 without PARI's height implementation. Use a multiplier prime to 5 to enter the formal group and all identity components, then retain the first two terms of the integral Mazur–Tate sigma series.

Ask whether fresh PARI coefficients and fresh double-precision Fricke summation recover every 5-power paired cusp symbol through conductor 625, including the symbols yielding c₁ and c₃. Request two million exact coefficients once, bound the GP run at 65 seconds, fold independent real sums with NumPy FFT, and compare against the prior interval-certified values.
