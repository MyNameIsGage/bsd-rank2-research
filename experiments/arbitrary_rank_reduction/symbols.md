# Recovering the Manin edges at level 234446

## How the period and sign enter

For this squarefree level the full projective line has $(2+1)(117223+1)=351672$ elements. For each $p$, [audit.py](audit.py) keeps just the first lift encountered of every bottom-row class needed by the continued fractions for $b/p^2$. Each edge has determinant one. Each coset is indexed by the two projective ratios $c/d$ at 2 and 117223, using the modulus as the infinity sentinel. Compute all $p+1$ entries from endpoint differences, including $s(pv0)-s(pv\infty)$ at infinity. Check the integral Hecke relation before reducing. Each row is also transported to the lift $\left(\begin{smallmatrix}1&0\\N&1\end{smallmatrix}\right)v$ by an explicit permutation. Its inverse convolution must return the original first moment. This tests the non-affine branch even when the actual Farey edges use the same lift. It is a transport test on the same symbols.

The symbol is $s(a/m)=\Re(2\pi i\int_{i\infty}^{a/m}f(z)\,dz)/\Omega^+$, with $s(\infty)=0$. We use [Wuthrich, §§2–4 and 9](https://arxiv.org/pdf/1608.06423) for the unitary-cusp method and denominator bound. The generating class has just one curve, the observed torsion is trivial, the period lattice is rectangular and the curve is semistable. As in §9 this gives integral plus symbols with the usual Manin constant one. Even a denominator bound of two suffices for the intervals below. This input uses the modular parametrization and semistable Manin-constant results, independently of any asserted BSD leading term.

For each reduced cusp take $Q=N/\gcd(m,N)$, $Qau+mv=1$. In these computations $Q$ is either $N$ or $117223$. The Atkin–Lehner eigenvalue $w_Q=\prod_{\ell\mid Q}(-a_\ell)$ is $-1$ in both cases by the bad traces in [regulator_curve.txt](regulator_curve.txt). Split the path at $\tau=a/m+i/(m\sqrt Q)$. The matrix $\left(\begin{smallmatrix}Qu&v\\-Qm&Qa\end{smallmatrix}\right)$ sends the cusp to infinity and $\tau$ to $-u/m+i/(m\sqrt Q)$. Taking real parts in the transformed integral gives
$$
\Omega^+ s(a/m)=S(a)-w_Q S(u),\quad
S(j)=\sum_{n\ge1}\frac{a_n}{n}e^{-2\pi n/(m\sqrt Q)}\cos(2\pi j n/m).
$$
The sign of $u$ does not affect the cosine. [symbols.py](symbols.py) obtains $a_n$ from PARI [ellan](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellan), independently of any $p$-adic heights or modular-symbol space. [kernel.c](kernel.c) buckets these terms by $n\bmod m$. The receipts contain all [6,244 finite symbols](symbols.csv) requested over 216 denominators, including the extra depth-four tests. Evenness and periodicity are used in the cache key. The SHA-256 in [audit.json](audit.json) is over $a_1,\ldots,a_{3493455}$ as signed little-endian 32-bit integers.

## Error budget for the integer rounding

Let $\delta=2\pi/(m\sqrt Q)$, $T=3m\lceil\sqrt Q\rceil\le3493455$. The coefficient bound $|a_n|\le n$ follows multiplicatively from the local Euler factors. At a good prime $\ell\ge5$, $(k+1)\ell^{k/2}\le\ell^k$ for $k\ge1$ by the Hasse bound on the two roots. At 3 check $k=1$ separately and use the same estimate for $k\ge2$. Both bad primes are multiplicative. The native loop checks the bound on every input used. Each omitted tail is at most
$$
\frac{e^{-\delta T}}{e^\delta-1}\le \frac{2401\sqrt{234446}}{2\pi}e^{-6\pi}<0.0013 .
$$

The computation uses integers throughout the rounding decision.

1. The floor of $2^{130}\pi$ is bracketed by consecutive alternating sums in Machin's identity. Bisection encloses the roots $e_1>e_2>e_3$ of $4x^3-3x^2-316x+1156$ to $2^{-130}$. Using the elliptic integral $\Omega^+=\pi/\operatorname{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})$, twelve directed iterations enclose the period within $10^{-18}$ of $1.486335923631667768$. This formula follows by substituting $x=e_3+(e_1-e_3)/\sin^2\theta$ in twice the integral from $e_1$ to infinity and applying the classical AGM identity.
2. At scale $D=2^{130}$, $\delta<0.02$ is calculated with error below $4/D$ by integer square root and division. Degree 12 for $e^{-\delta}$ has error below $0.02^{13}/13!$, with each recursion rounding by at most $1/D$. Cosine uses a reflected argument in $[0,\pi]$ to within $3/D$ and 24 nonconstant terms, with remainder at most $\pi^{50}/50!$. Its squared argument has error below $22/D$. To bound rounding, true term sizes are below 5. Each recurrence introduces at most $120/D$ error excluding the prior term, magnified by at most 5 at the first step and less than 1 thereafter. Both initial errors, including truncation to their output grids, are below two units at scales $2^{62}$ and $2^{42}$ respectively.
3. Multiplication of the exponential by its fixed-point step uses an unsigned 128-bit product. After $n$ steps the error is at most $3n/2^{62}$ by induction. Truncation to 40 bits and signed division by $n$ contribute at most $2/2^{40}$ per term. The signed products and bucket totals fit since $T2^{40}<2^{63}$. Dot products with the 42-bit cosines use Python integers. With the cosine rounding included, the error in one truncated sum is bounded by
$$
3T(T+1)/2^{63}+2T/2^{40}+2T/2^{42}<0.000014 .
$$
Here the rounded bucket contributions have absolute size at most 1 per input in real units, so no additional product error is required.
4. For each cusp the code checks a proposed integer of magnitude at most 100 against the approximate period with residual below $0.01$ period units. The two tails, two fixed-point errors and period uncertainty together add less than $0.002$ period units. There is only one possible symbol even on a half-integral grid. The [per-denominator residual ceilings](rounding.csv) describe the distance of the computed approximation to the selected integer in trillionths of a period. The maximum is $7861\cdot10^{-12}$, separate from the rigorous truncation bound.

## Independent controls and a printed discrepancy

* [controls.gp](controls.gp) uses complex Horner summation with 60-decimal-digit arithmetic, different cutoffs and two split heights. In [controls.txt](controls.txt) both positive fundamental twists $D=5,13$ give $\sum_a\chi_D(a)s(a/D)=32$ and $\sqrt D\,L(E_D,1)/\Omega^+=32$ to the reported tolerance. The fixed-point sums also give 32 exactly after rounding. These checks pin the sign and distinguish $\Omega^+$ from $2\Omega^+$. They are numerical controls.
* The example in [Wuthrich §9, p. 22](https://arxiv.org/pdf/1608.06423#page=22) prints $[1/27]^+=1$. Both the arXiv and [author PDF](https://www.maths.nottingham.ac.uk/plp/pmzcw/download/modsym.pdf#page=22) were visually checked. Our two methods give zero. The $T_3$ relation at $1/9$ forces zero from $s(10/27)=s(19/27)=s(1/3)=s(1/9)=0$ and $a_3=-3$. The independent split heights give values of magnitude below $2\cdot10^{-34}$ at $1/27$. We find $s(1/21)=1$, without inferring which fraction was intended. We reproduce $s(1/7)=0$ and $c_4\equiv1\bmod5$ in that example. No degree-four input is fitted to those values.
* The three coefficient paths share the plus-symbol data. The paired and unpaired paths also share the sparse rows, but the latter loops over row entries directly. The direct sum uses only cusp values and unit classes. The regulator calculation is separate. Building the sparse rows by Fourier endpoints is meant for these small primes. It visits the child endpoints during preparation and makes no large-prime speed claim.
