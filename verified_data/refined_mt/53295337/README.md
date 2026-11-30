# Prime-level Fourier certificate for 53295337.a1

30 November 2026. The two scans stop at 20 split primes with \(w_r\ne0\) in each characteristic. The outputs are the exhaustive bins of \(\Re F(a/r)/\Omega_0\) over all units \(a\), with \(F(z)=\sum_{n\ge1}a_n e^{2\pi i nz}/n\) and \(\Omega_0\) the positive real period of \([1,-1,0,94,9]\). On this one-component curve the real parts of periods belong to \((\Omega_0/2)\mathbf Z\). Every sign pair contributes one integer to its bin. [Moment receipt](moments.json) · [Arithmetic at 5](arithmetic-5.jsonl) · [Arithmetic at 7](arithmetic-7.jsonl)

## Recovering the Manin table at once

Write \(N=53295337\), \(H=(N-1)/2\), and
\[
 R(t)=\Re F((t+i)/N)=\sum_{n\ge1}\frac{a_n}{n}e^{-2\pi n/N}\cos(2\pi nt/N).
\]
For \(t\ne0\bmod N\), let \(d=t^{-1}\bmod N\). The matrix with columns \((t,N)\) and \(((td-1)/N,d)\) belongs to \(\Gamma_0(N)\) and sends \((-d+i)/N\) to \((t+i)/N\). Its additive period is \(F(t/N)\), so \(\Re F(t/N)=R(t)-R(d)\). The Fricke eigenvalue is \(-1\), and \(F(0)=L(E,1)=0\). Applying Fricke now gives the paired Manin edge
\[
 e(t)=\frac{2\Re F(-1/t)}{\Omega_0}=\frac{2(R(d)-R(t))}{\Omega_0}.
\]
It is integral: the cusps at prime level are rational, their images are rational torsion, this curve has trivial rational torsion, and the semistable singleton isogeny class has optimal Manin constant one in absolute value. The two exceptional projective edges contribute zero. For a Euclidean path the successive denominator ratios give the projective bottom rows of its Manin edges, up to signs removed by the even projection. The path for \((r,g^{-j})\) recovers the symbol for \(\pm g^j/r\). Traversing \(0\le j<(r-1)/2\) with the paired edges counts every unit once. The four \(q=3\) vectors obtained this way agree with the earlier calculation which integrated at the auxiliary cusps directly. [Prior integrality and cusp controls](../../ota_audit/benchmark_moments.py) · [Česnavičius](https://arxiv.org/abs/1703.02951)

The algorithm needs just one Fourier grid for the curve. Fold the first \(4N\) terms into classes \(\{\pm n\bmod N\}\). The class \(0\) contributes the same constant to each \(R(t)\) and cancels. For the primitive root \(s=5\bmod N\), index the folded coefficient at \(\{\pm s^{-j}\}\) by \(j\in\mathbf Z/H\). Index \(\cos(2\pi s^j/N)\) by \(j\). Their cyclic convolution gives \(R(s^j)\) up to the truncation and common constant. Multiply the first array by \(A=2^{30}\), the second by \(B=2^{17}\), and round entries to the nearest integer. Two number-theoretic transforms of padded length \(2^{26}\ge2H-1\) give the **integer convolution** modulo 2013265921 and 1811939329. The transform stages use exact modular products. Cyclic folding and centered CRT recover each signed coefficient uniquely since \(2B\|\widehat A\|_1<p_1p_2\), where the measured integer norm is \(\|\widehat A\|_1=2,504,751,493,663\). The hat here denotes the rounded input array. [Native transform and path sum](transform.c) · [Driver and bounds](moments.py)

## Error before integer recognition

The input coefficients come from 11,767,477 exact PARI prime traces through 213,181,348 and the multiplicative Hecke recurrence, including the bad prime. Their first 267,682 entries reproduce the previous coefficient hash. The full prime-trace byte hash and the final paired-edge byte hash are in the receipt. Only this prefix is cross-hashed against a pre-existing coefficient source.

For \(z=e^{-2\pi/N}\), Deligne's bound and \(d(n)\le2\sqrt n\) give \(|a_n|/n\le2\), and \(2\sum_{n\ge1}z^n<N/3\). Truncation at \(4N\) omits less than \(N/(3\cdot70{,}000{,}000{,}000)\) in each grid value since \(8\pi>25\) and the positive Taylor series gives \(e^{25}>70{,}000{,}000{,}000\).

The only floating operations before the exact convolution are weight and cosine construction, summation into real folded classes, and quantization. The compiled program uses binary64, round-to-nearest, without fast-math. For unit roundoff \(u=2^{-53}\) write \(\gamma_k=ku/(1-ku)\).

- The exponential routine evaluates the degree-17 Taylor polynomial at a reduced argument of absolute value below 0.393, followed by six squarings. Argument error of at most \(4u|x|\), Horner error at most \(\gamma_{51}e^{0.4}\), and remainder \(0.4^{18}/18!\) bound the polynomial error by \(10^{-14}\). Relative to \(e^{-0.4}\), propagated through the six squarings including their roundoff, the final relative error is below \(1.1\cdot10^{-12}\). Multiplying a block weight by an intra-block weight, dividing the exact integer by \(n\), and summing at most eight contributions per nonzero folded class costs less than \(10^{-11}\) **times the sum of absolute input weights**. Thus cancellation creates no relative-error assumption on a signed sum.
- The cosine routine reflects to \([0,\pi/2]\) before applying the even degree-24 Taylor polynomial. Argument perturbation, \(\gamma_{60}\cosh(1.58)\), and \(1.58^{26}/26!\) fit inside \(10^{-12}\) in absolute error. The power-of-two scalings are exact, and the relevant scaled values are well within binary64's range of consecutive half-integers for nearest-integer conversion.
- Quantization adds \(H/(2A)\) for the folded weights. Using the exact integer norm for the other array's contribution, the total absolute error in one grid value, apart from the common constant, is bounded by
\[
 \epsilon=\frac{N}{3\cdot70{,}000{,}000{,}000}+\frac{10^{-11}N}{3}
 +\frac{H}{2A}+\frac{\|\widehat A\|_1}{A}\left(\frac1{2B}+10^{-12}\right).
\]

The driver recomputes the rational AGM enclosure \(1.2053311470355926288757<\Omega_0<1.2053311470355926288758\). Forming \(2(R(d)-R(t))/\Omega_0\) has radius \(4\epsilon/\Omega_{\rm low}+10^{-7}<0.07215\). The last allowance covers the final binary64 conversion and use of the lower period endpoint; even the CRT worst-case bound gives a normalized center of absolute value below 44,000. The largest observed distance from a center to the nearest integer is less than 0.000084. Every true integral edge is therefore the stored rounded integer. Subsequent finite-field and bin calculations are exact.

## Replay

Start from the repository root with an empty scratch directory CACHE, Python 3.13.16, PARI/GP 2.19.1 and a compiler supported by the existing native build helper (Clang 23.1.1 here). Cache files are machine-generated signed 16-bit little-endian prime traces and stay outside the repository. The moment driver checks the earlier coefficient prefix and four historical bin vectors. Compare the fresh full hashes to the receipt to verify all new input and output bytes.

~~~sh
python -B verified_data/refined_mt/389/scan.py --curve 53295337 --gp gp
python -B verified_data/refined_mt/53295337/prime_traces.py CACHE --gp gp --workers 8
python -B verified_data/refined_mt/53295337/moments.py CACHE --workers 8
~~~
