# Exact integer lifts at the 389a1 sweep conductors

30 November 2026. The 24 witnesses comprise the 23 primes from 5 through 97 and the supersingular control at 107. A further eligible zero at \((5,13001)\) tests the nonvanishing condition. All sums use the minimal model \([0,1,1,-2,0]\), paths from \(\infty\) to \(a/r\), both signs of every numerator, and the Néron period of the identity component. The full real period is twice this period. [Source sweep](../../../synthesis/supersingular_ota_sweep.md)

## Which integer is being measured

For the recorded least primitive root \(g\bmod r\), define
\[
j_d(a)=[-\log_g a]_{0,\ldots,d-1},\qquad
H_d=\sum_{a=1}^{r-1}M^+(a/r)\binom{j_d(a)}{2}.
\]
The exponent convention corresponds to the coordinate \(Y=\sigma^{-1}-1\). The four orders recorded are \(q,(r-1)_q,(r-1)/2,r-1\). Here \((r-1)_q\) denotes the largest power of \(q\) dividing \(r-1\). The sweep fixes \(H_q\); the preceding full-order study uses \(H_{r-1}\). Each section gives a well-defined integer with arithmetic error zero. Reduction modulo \(q\) gives the same quadratic digit for every section. Changing lifts of an exponent by \(q\) changes its quadratic weight by a multiple of \(q\), which can change the archimedean measurement. [Four-order table and full-order size ratios](full_scaling.csv) · [Degree-\(q\) size ratios](lifts.csv) · [Previous full-order convention](../../../synthesis/refined_mt_split_primes.md)

The unweighted per-witness minimum, median and maximum of \(|H_q|/q\) are \(12.8571,\ 369527.65,\ 9165656.49\). For \(|H_q|/\sqrt r\) these are \(0.21384,\ 384.19,\ 1789.63\). Dividing this last statistic by \(q^2\), the natural size of a projected quadratic weight, gives \(0.0017673,\ 0.109772,\ 0.900978\). The descriptive log–log least-squares slope of \(|H_q|\) on \(r\) is \(0.9952\). Both \(q\) and \(r\) vary in this witness-selected sample. The fitted slope has no uniform power-bound implication. The corresponding range of \(|H_{r-1}|/\sqrt r\) goes from \(1.95\cdot10^7\) to \(2.09\cdot10^{22}\). The exact ratios to \(q\) for \(H_q\) are in the CSV and all square-root ratios are rounded to ten decimal places. The zero control gives \(H_q=0\) and \(H_{r-1}=-3313093450\), a nonzero multiple of 5. [Projected statistics](summary.json) · [Statistics for all four sections](full_checks.json)

In the degree-\(q\) group ring, adding \(kY((1+Y)^q-1)\) to a polynomial representative changes the integer quadratic coefficient by \(kq\), while preserving both the group-ring element and its integral constant and linear coefficients. Thus a size bound must specify the representative independently of its resulting residue. The least-exponent rule above provides such a choice.

## Evaluation and precision

The projected calculation applies the **unreduced** binomial weights to the archived exact integer bins. The inverse-path archive used weights reduced modulo \(q\) before multiplication. The program verifies its integer totals at that convention, then restores the exact multiple of \(q\) discarded by this reduction. For example, at \((5,116201)\) the reduced-weight integer is 58 and the full-weight integer is 838. [Projection and controls](lifts.py)

For the larger cyclic groups, the calculation traverses each orbit of sign and Fricke reflection on exponents. With \(n=(r-1)/2\), \(t=\log_g389\bmod n\), the loop visits \(\lceil t/2\rceil\le j\le\lfloor(t+n)/2\rfloor\) and adds the reflected exponent \(y=(t-j)\bmod n\) once if \(y\ne j\). The reverse Euclidean path for \(g^j\) gives the even symbol at \(g^{-j}/r\), as in the archived kernel. For each \(j\) let \(m_j=2M^+(g^{-j}/r)\), including the reflected term when appropriate in the total. The program obtains \(L=\sum_{j=0}^{n-1}j m_j,\ S=\sum_{j=0}^{n-1}j^2m_j\) and the analogous binomial sums after projection to \(q\) and \((r-1)_q\). Since \(\sum m_j=0\), summing the two sign weights at \(j,j+n\) gives exactly
\[
H_n=(S-L)/2,\qquad H_{r-1}=H_n+nL/2 .
\]
The full-order file includes the exact linear moment. For example, at \((97,469024668227)\) the four quadratic sums in increasing order of quotient size are \(-889068680,\ 2212645333062,\ 6904256845052737896133357576,\ 14293799067824463405076724261\). [OpenCL kernel](full.cl) · [Driver and raw integer receipts](full.py) · [Measured per-row timings](full.jsonl)

The input table has integral edges of absolute value at most two. Every two Euclidean divisions at least halve the larger argument. Thus \(A=2\,\mathrm{bitlength}(r)\max|\mathrm{edge}|\) bounds each symbol. The driver checks \((r-1)An^2<2^{127}\) per conductor. Signed 128-bit linear and square totals use two unsigned 64-bit words and carry propagation. Inside a tile of at most 128 positions, the indices are \(j_0+i\) and \(y_0-i\); a wrap at zero starts another segment. Moments in \(i\) through degree two are bounded explicitly before kernel launch. The two large constant-square terms are accumulated by unsigned wide multiplication and exact signed scaling. The remaining affine corrections are bounded in signed 64 bits. The driver checks a separate 64-bit bound for each lane's Sylow total and reconstructs the complete final sums with Python integers. The device ran 362,478,267,391 orbits, accounting for all 1,449,913,069,514 numerators. Its 25 recorded wall times sum to 182.339 s on the AMD gfx1151, excluding compilation.

All four lifts agree modulo \(q\). The even and full lifts also agree with the Sylow lift modulo \((r-1)_q\). The new projected sums reproduce all forward bin results. Five prior exact full-order rows agree before reduction, including the zero control. A fresh complete CPU check at \(q=29\) tests a full quadratic lift exceeding 64 bits. Forward Python continued fractions over the individual signed and reflected cusps check sample tiles on all 25 rows, including reflection-fixed points, endpoint and wrap cases. All paths use a common classical Manin table and period calibration. The oscillation and archimedean growth claims are empirical for this sample. Literature priority is unassessed. [Independent controls](check.py) · [Validation results](full_checks.json)

## The threshold from least-prime bounds

The elementary nonvanishing test is \(0<|H_d|<q\). Every witness in this sample exceeds its upper threshold in the projected and full-order sections. For a uniform estimate \(|H_d|\le Cq^a r^b\), \(b>0\), a nonzero lift would satisfy the smallness test whenever
\[
r<C^{-1/b}q^{(1-a)/b}.
\]
At square-root scale independent of \(q\) this is \(r<(q/C)^2\), while every eligible prime has \(r\ge2q^2+1\). Hence \(C<q/\sqrt{2q^2+1}<1/\sqrt2\) is necessary even for the first admissible integer. On the observed \(q^2\sqrt r\) normalization any fixed \(C>0\) gives a bound too large at the smallest admissible \(r\) as \(q\) grows. This power comparison does not rule out exceptionally strong cancellation at particular conductors.

For the **least prime in the progression**, Xylouris's exponent 5 gives \(P(1,2q^2)\ll q^{10}\). Using \(q^2\) alone gives the same progression on odd primes. A square-root estimate at that upper scale is \(O(q^5)\), four powers above the target \(q\). Expressed in \(r\), one needs the exponent below \(1/10\) to derive smallness by this composition with constants independent of \(q\). These are comparisons of hypothetical upper bounds. In the actual sample the certified witness prime exceeds the least prime in the progression by factors from 196.5 to \(2.13\cdot10^7\). [Xylouris, Theorem 1](https://doi.org/10.22405/2226-8383-2018-19-3-80-94)

For the **least split prime**, the relevant field for good \(q\ge5\) is \(K_q=\mathbf Q(E[q],\mu_{q^2})\). The abelianization of the full residual image is the determinant quotient, so \(\mathbf Q(E[q])\cap\mathbf Q(\mu_{q^2})=\mathbf Q(\mu_q)\) by the Weil pairing. It follows that \(d=[K_q:\mathbf Q]=q(q^2-1)(q^2-q)\). Only \(389,q\) can ramify. Serre's discriminant estimate gives \(\log |D_{K_q}|\le(d-1)\log(389q)+d\log d\). Unconditional effective Chebotarev gives the discriminant-scale upper bound \(2|D_{K_q}|^A\) for some absolute effective \(A\), hence an upper bound \(\exp(O(q^5\log q))\) using this estimate. Under the extended Riemann hypothesis, Bach–Sorenson gives the explicit upper bound \((4\log |D_{K_q}|+2.5d+5)^2\ll q^{10}\log^2 q\). These bounds constrain complete splitting. At \((5,13001)\) the first eligible split prime has zero projected quadratic digit and the search continues to \(116201\). A simultaneous nonzero-moment and small-weight theorem would be an additional horizontal input. [Serre, Proposition 5](https://www.college-de-france.fr/media/jean-pierre-serre/UPL7902704499476033975_UPL61373_Serre_Chebotarev.pdf#page=9) · [Lagarias–Montgomery–Odlyzko, Theorem 1.1](https://doi.org/10.1007/BF01390234) · [Bach–Sorenson, Theorem 5.1](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf#page=13)

For comparison, the elementary proved archimedean envelope obtained without cancellation is \(A(r-1)(q-1)(q-2)/6\) for \(H_q\), using the common symbol bound above and summing the nonnegative binomial weights. This supplies neither the desired cancellation nor the separate nonzero-integer condition.

## Reproduction

From this directory use Python 3.13.16. The first two commands check the release using Python alone. The next two rerun the GPU path with OpenCL 1.2 and the independent complete CPU control with Clang. The heavy integrator writes a separate file so that fresh timings can be inspected. Running it with its default output regenerates the numerical release directly.

~~~powershell
python -B lifts.py
python -B check.py
python -B full.py --out "$env:TEMP/uniformity-full-replay.jsonl"
python -B check.py --full "$env:TEMP/uniformity-full-replay.jsonl" --tiles --cpu29
~~~
