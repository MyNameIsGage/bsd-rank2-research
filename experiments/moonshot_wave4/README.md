# Arithmetic methods and reproducibility

**[VERIFIED NUMERICALLY]** Runs used Python 3.13.16 and PARI/GP 2.19.1. The engine consumes no peer scripts, modular symbols, Fourier coefficients, periods or predicted digits. The independent calculation uses standard PARI arithmetic, including the same library as some earlier work. Its integer enclosures use the mathematical period formula in the [local Hecke-row notes](../../tools/hecke_row/METHOD.md), with new code, interval Taylor recurrences and separate error accounting. [Local 196794 data](../../verified_data/frontier_calibration_and_iwasawa/rank1/sources.json) and [partner degrees](../../verified_data/frontier_calibration_and_iwasawa/visible_triple/sources.json) specify the models and grids. See the [synthesis](../../synthesis/wave4_exact_rank4_congruence_and_audit.md) for claims and qualifications.

## Reproduction

**[VERIFIED NUMERICALLY]** From this directory with Python 3.13 and an installed GP on PATH or BSD_GP, use

~~~powershell
python -B verify.py
python -B tame.py 234446a1 --check
python -B replay.py
~~~

**[VERIFIED NUMERICALLY]** [verify.py](verify.py) reads every paired cusp and independently recomputes inverse and direct binomial moments, including the exact sums before reduction at 157. It checks the Fricke identities, group orders against traces, both shadow ratios, height comparisons, supersingular bins and [saved Lean audit](lean/verify.py). [replay.py](replay.py) reruns all 19 models separately, the GP scripts, the scale calibrations and the offline checks. It compares regenerated arithmetic to the saved data without overwriting it. Each job has an 85 s wall limit, including an 80 s GP budget in the wrapper. Run the Lean commands in [lean/verify.py](lean/verify.py) separately to rebuild the formal proofs. [Replay](replay.txt) · [Summary](summary.txt).

**[VERIFIED NUMERICALLY]** The largest exact modular-symbol jobs needed a larger PARI stack than the initial 768 MB setting. Use the supplied 4096 MB setting for the three large rank-three GP spaces. The rank guard rejected 8699a1 with interval [2,2]. No rank-three count includes that model. [Screen](screen.txt) · [audit](audit.txt) · [plans](plan.md), [extensions](extensions.md), [exceptional primes](extra.md), [sign reversal](flip.md), [all paths](all.md).

## What is stored

**[VERIFIED NUMERICALLY]** In each model JSON, meta.limits gives inclusive bounds for good primes r congruent to 1 mod q. The paired field stores strings for exact rational values at numerators 1 through (r−1)/2. Each includes both signs of the numerator, normalized by the full real period. Group entries are invariant factors. The qrank field counts those divisible by q. The bins field is indexed by −log_g(a) mod q using representatives 0 through q−1, and mod_bins is its reduction. The fields c and direct are binomial coefficients in inverse and direct coordinates through degree min(5,q−1). All q bins are saved, so whole-element zeros are decided even for q > 5. Timings have no role in recognition.

**[CITED]** [PARI’s modular symbols manual](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell) specifies the connected real period for msfromell(E,1). For a paired symbol the multiplier on mseval from infinity is 2/c∞. GP returns exact rationals. To address possible scale errors, [calibrate.py](calibrate.py) recomputes a nonzero set of paired symbols on **every** GP model by bounded integers, as well as both highlighted supersingular bin vectors. A nonzero value fixes the normalization of the one-dimensional rational plus newform eigenspace. The identification of this eigenspace relies on PARI. [18 controls](calibrate.json).

## Why the integer enclosures certify rational values

**[CITED]** Put Ω₀ equal to the connected positive period and Ω = c∞Ω₀. For (a,m) = (m,N) = 1, split the path at height 1/(m√N) and apply Fricke to the lower segment. With b = −(Na)⁻¹ mod m and root number w the paired value is
\[
v_a=\frac{2}{c_\infty\Omega_0}\big(F(a)+wF(b)\big),\qquad
F(a)=\sum_{n\ge1}(a_n/n)e^{-n\delta}\cos(2\pi na/m),\qquad
\delta=2\pi/(m\sqrt N).
\]
Cosine removes the minus on b. [Wuthrich, §§2–4](https://arxiv.org/pdf/1608.06423). All Fourier coefficients come from integer ellan. In particular, the rank-four engine neither computes a floating FFT nor assumes the proposed answer.

**[PROVED] [CITED]** Both endpoints are rational cusps when the denominator is coprime to N. By Manin–Drinfeld their difference maps to rational torsion. For a parametrization of Manin multiplier c and torsion order t, multiplying by tc makes the Fourier integral a period. Twice its real part divided by Ω is integral, by the shape of the real period lattice (rectangular for c∞ = 2). Thus a multiple D of tc is a valid grid denominator. At squarefree level the optimal multiplier is one by [Česnavičius, Thm 1.2](https://arxiv.org/pdf/1703.02951#page=2). The multiplier of a subsequent isogeny divides its degree by duality, so t times the lcm of the isogeny degrees suffices. At general level use t times six times the modular degree, or t times the modular degree for cube-free N, by [Česnavičius–Neururer–Saha, Thm 1.2](https://arxiv.org/pdf/1911.09446#page=3). The additional non-semistable calibration degrees for 1088j1, 3264i2, 1058d1, 1058c1 and 20a1 are respectively 192, 2048, 19320, 80, 1 from [Cremona’s degree file](https://raw.githubusercontent.com/JohnCremona/ecdata/master/alldegphi/alldegphi.00000-09999). For the two models of conductor 196794, t = 1 and D = 29030400, 172800 respectively. The check requires an unambiguous lattice point *before* simplifying the rational. All recovered paired values there are integers, so a grid divisible by 5 causes no modular division by 5.

**[PROVED] [CITED]** On 234446a1, semistability and [Mazur, Thm 4](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=3) exclude rational prime isogenies of degree ≥11. For degrees 2,3,5,7 the Frobenius tests at 3,5,3,5 have no root in the respective field ([raw output](shadow.txt)). A nontrivial minimal isogeny to a different member would have a stable prime-order line or contain a full prime torsion group, in which case one can factor out multiplication. Hence the class is singleton and torsion trivial. This gives D = 1. The same conclusion is checked computationally via ellisomat and elltors.

**[PROVED]** Integer bounds in [tame.py](tame.py) use scale \(U=2^{128}\). The alternating arctangent brackets in Machin's identity give a one-tick interval for π. With \(t=4x\), the cubic is \(P(t)=t^3+b_2t^2+8b_4t+16b_6\). Bracket its largest root e by bisection past the right critical point for three roots, or across the sole real root otherwise. Put \(A=3e+b_2,\ B=P'(e)\). Substituting \(t=e+v^2\) and then \(u=v-\sqrt B/v\) in \(2\int_e^\infty dt/\sqrt{P(t)}\) gives \(8\int_0^\infty du/\sqrt{(u^2+4\sqrt B)(u^2+A+2\sqrt B)}\). Gauss's AGM integral gives
\[
\Omega_0=2\pi/\operatorname{AGM}(B^{1/4},\sqrt{A+2\sqrt B}/2).
\]
The arithmetic and geometric means are increasing. Round both down on the lower sequence and both up on the upper sequence. Their outer extrema still enclose the limit after any finite number of steps.

**[PROVED]** For exp(−x) and cosine with arguments in [0,4], bracket successive absolute Taylor terms by outward integer division. Degree 96 leaves less than one tick by \(4^{97}U<97!\). For \(T=8m(\lfloor\sqrt N\rfloor+1)\), \(T\delta>48\) and \(e^{48}>(8/3)^{48}>2^{67}\). The Hecke bound \(|a_n|\le d(n)\sqrt n\le2n\) follows from the local roots and divisor pairing. The geometric tail of F is at most \(2e^{-T\delta}/\delta<2T/2^{67}\).

**[PROVED]** Let [x,y] enclose the decay ratio in ticks. Repeatedly multiplying by x/U and flooring loses at most \(n(y-x+1)\) ticks at power n, by induction since the ratio is below one. The total cost in F is at most \(T(T+1)(y-x+1)+T\), including division floors. For the already computed buckets \(b_j\) in ticks, add \(\lceil\sum |b_j|\,\Delta_{\cos}/U\rceil+1\) for cosine replacement and final division, plus the rounded-up tail. If the scaled sum of both approximate primitives times \(2D/c_\infty\) is z, its error E includes both series. For period bracket [L,H], accept integer k only if
\[
2\big(|z-kL|+|k|(H-L)+E\big)<L.
\]
Then \(Dv_a\) is strictly less than half a unit from k. Since it is an integer it equals k. The receipt gives the worst left parenthesis and half-step floor. For 157 the resulting grid distance is below \(1.12\cdot10^{-13}\).

## Independent determinant calculation

**[PROVED]** [sign.gp](sign.gp) enumerates the finite image instead of computing a kernel from a chosen local cyclic generator. Add rational torsion generators first and then the free basis. For each, enumerate successive translates of the previous subgroup until the first return. The order in the quotient is the new positive diagonal entry, and subtracting the old representative gives a triangular relation. Its determinant equals the enumerated image size, so these relations span the kernel. Good reduction is computed in the finite group. At bad primes two images coincide iff their difference reduces to a nonsingular point on the minimal cubic, including infinity. Multiples of the product of the component sizes have trivial component, so the cached coefficient reductions suffice. Since the tested torsion injects, discard the torsion-only relations, reduce the free block unimodularly and enforce positive orientation. Recheck the kernel point by point.

**[VERIFIED NUMERICALLY]** With \(d(X)=\sqrt{\operatorname{den}(x(X))}\), use exactly the positive-log denominator pairing
\[
H_{ij}=\log_g\frac{d(Z+P_i)d(Z+B_j)}{d(Z)d(Z+P_i+B_j)}\pmod q.
\]
Exclude any infinity or nonunit. Raising to \((r-1)/q\) computes the log in the order-q quotient. Three admissible translations agree per example. The [receipt](sign.txt) records the first translation, ratios, kernel coordinates including torsion, H and both predictions. These are tests of the displayed pairing convention. They do not prove the general arithmetic leading-term conjecture.
