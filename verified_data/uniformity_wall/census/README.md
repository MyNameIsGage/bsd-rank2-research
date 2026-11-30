# The 389a1 regulator census through 200,000

30 November 2026. The input is the minimal model \(y^2+y=x^3+x^2-2x\), the ordered full Mordell–Weil basis \((0,0),(1,0)\), the Néron differential \(dx/(2y+1)\), and cyclotomic generator \(1+q\). We screened every prime \(5\le q\le200000\). Among the 17,941 good ordinary primes, the only positive valuation of \(R_q=\operatorname{Reg}_q/\log_q(1+q)^2\) occurs at \(q=16231\), with \(R_q=1930q+O(q^2)\). The 12 ordinary anomalous primes all have valuation \(-2\). The other 17,928 ordinary primes give units. [Individual results](regulators.csv) · [Counts and reciprocal sums](summary.json)

The historical census supplies the 5,131 prime rows below 50,000 after omitting 2 and 3. We checked its SHA-256 digest against its verification receipt, selected 389a1, and verified the resulting enumeration. For larger primes we ran that census's PARI routine in disjoint ranges. At each good ordinary prime \(q\ge5\) write \(F,G\) for the two vector height matrices in the minimal-model de Rham basis. The Gram determinant \(\det(F-s_2G)\) uses the integral unit-root slope \(s_2\). The determinant filter certifies a leading digit from \(\det F\) only if its precision and the valuation bounds of the linear and quadratic terms separate it strictly. The fallback increases precision on the projected canonical regulator until it has a nonzero leading digit. Each ordinary CSV row certifies \(R_q=u q^v+O(q^{v+1})\), including rows with negative \(v\). A Python sieve verifies all 17,982 prime labels. [Underlying determinant proof](../../sw_exclusions/scan/README.md) · [Extension driver](scan.py)

The independent trace check enumerates the affine fibres of \((2y+1)^2=4x^3+4x^2-8x+1\) and the point at infinity at every prime in the interval. It generates the quadratic residues by first differences and the cubic polynomial by third differences, using only integer arithmetic. This calculates every reported trace, including the split multiplicative coefficient at 389 on the singular cubic. The companion regulator controls use PARI's canonical routine at higher precision on each positive or anomalous prime and on six ordinary unit controls spanning the interval. The two height computations share the input curve, points and PARI vector heights. [Trace implementation](traces.c) · [Control driver](check.py) · [Control receipts](checks.json)

## Supersingular and multiplicative primes

At the 40 supersingular primes there is no ordinary unit-root splitting. A separate companion computes the de Rham regulator vector divided by \(\log_q(1+q)^2\), in the fixed integral basis \((\omega,\eta=x\omega)\). Write \(H_\omega,H_\eta\) for the two coordinates of the unnormalized regulator and normalize the cup product by \([\omega,\eta]=1\). In rank two the defining identity with \(\nu=\eta+s\omega\) gives

\[
H_\omega-sH_\eta=\det(F-sG).
\]

The logarithmic matrix \(G\) is the negative outer product of the two formal logarithms, after division by the respective multipliers sending the points into the formal group. Thus \(\det G=0\) exactly. We compute \(H_\omega=\det F\) and \(H_\eta=F_{11}G_{22}+F_{22}G_{11}-2F_{12}G_{12}\). For every supersingular prime in this interval their **normalized** coordinate valuations are \((0,1)\). Both are resolved to at least two relative digits in the receipt. At 107 and 599 a change of basis from PARI's separately returned regulator in \((\omega,\varphi\omega)\) confirms the result. This is a statement of primitivity in the indicated lattice. It does not compare a scalar ordinary quadratic \(L\)-coefficient at supersingular primes. [Vector code](controls.gp) · [PARI vector definition](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator)

At the sole bad prime \(389\), the archived Tate calculation gives the normalized Schneider regulator \(232\bmod389\) and the normalized Tate multiplier \(191\bmod389\). The full-period cyclotomic series vanishes to order three at the origin, with cubic coefficient \(355\bmod389\). The split exceptional zero makes the ordinary quadratic comparison inapplicable. [Split-prime receipt](../../prime16231/split389.log) · [Curve certificate](../../../synthesis/prime16231_certificate.md)

## Analytic comparison and heuristic

For the unique positive ordinary case we reran the cached Hecke integration. Its absolute error is \(O(16231^2)\) by the integral distribution and the first-order expansion on depth-two parent discs. The coarse contribution is 34,442,182 and the correction divided by \(q\) is 7,412 modulo \(q\). The result \(154746354=9534q\bmod q^2\) has valuation one. The separately implemented historical raw-moment computation gives the same coefficient after subtracting its two moments and dividing by four (two for the binomial weight and two for the real components). Both use the same period-calibrated modular symbol and verified row cache. The regulator digits do not enter the integral. [Fresh analytic receipt](analytic.json) · [Raw-moment log](../../prime16231/independent_moments.log)

For a uniformly sampled symmetric two-by-two matrix over \(\mathbf F_q\), precisely \(q^2\) of the \(q^3\) matrices are singular. Indeed \(ac=b^2\) gives \(q(q-1)\) choices with \(a\ne0\), and \(q\) when \(a=b=0\). Treating normalized heights as independent such samples gives expected count \(\sum 1/q\). Over the 17,929 ordinary nonanomalous primes the sum is approximately 1.91059805. For all ordinary primes it is 1.91434225, and including every prime in the interval gives 1.93028080. The additional ordinary range above 50,000 contributes only 0.12012939. The model probabilities of exactly one event on the nonanomalous sample and zero events on the additional ordinary sample are 0.28382928 and 0.88680510 respectively. The actual data give one and zero. No independence assumption is needed for the census. Rational intervals for the finite reciprocal sums use denominator \(10^{22}\) and directed integer rounding term by term. The classical divergence as \(\log\log X\) permits infinitely many individual exceptions under the random model and gives no uniform Selmer bound. [Numerical summary](summary.json)

## Replay

Use Python 3.13, PARI/GP 2.19.1 and a native C compiler. Point BSD_GP at the GP executable and BSD_CC at Clang if it is outside the search path. From the board root run

~~~powershell
python -B verified_data/uniformity_wall/census/scan.py
python -B verified_data/uniformity_wall/census/check.py
python -B verified_data/uniformity_wall/census/analytic.py
~~~

These computations extend the prior finite survey and reuse its low-prime results. Literature priority for the extended range has not been established.
