# Smallest tame quadratic witnesses for 389a1

30 November 2026. The curve is $E:y^2+y=x^3+x^2-2x$ with minimal discriminant $389$, Néron differential $dx/(2y+1)$ and rational basis $(0,0),(1,0)$.

**The Ota–Rubin certificate works at good supersingular coefficient primes $q>3$ on this curve. Every prime from 5 to 97 is ordinary.** In particular, all twelve primes highlighted in the question are ordinary. Direct point counts give $a_{101}=-4$, $a_{103}=-6$ and $a_{107}=0$. We include 107 separately to test the criterion at the first genuinely supersingular prime above 3. The receipts use the tame moment as the input to each Sha deduction, independently of any previous Sha computation. [Preceding Ota–Rubin audit](ota_rubin_audit.md)

## Why the certificate applies

Let $W=E[q]$, let $S=\operatorname{Sel}_q(E/\mathbf Q)$, and take a good $r\ne q$ with $q^2\mid r-1$ and $E[q]\subset E(\mathbf F_r)$. The audited implication is

$$
h_r=[Y^2]\bar\theta_r\ne0
\quad\Longrightarrow\quad \dim_{\mathbf F_q}S=2
\quad\Longrightarrow\quad \Sha(E/\mathbf Q)[q^\infty]=0.
$$

At a supersingular $q\ge5$, Hasse's bound gives $a_q=0$, so $\#E(\mathbf F_q)=q+1$. In particular $q$ is nonanomalous. Across the requested ordinary rows point counting likewise verifies $q\nmid\#E(\mathbf F_q)$. The real locus has two components, and the unique bad fibre is $I_1$ of Tamagawa number one. These facts check the extra local and normalization hypotheses in the audited argument.

The step at which ordinariness could matter is the identification of the tame analytic coefficient with the local pairing at $q$. Over any unramified completion with integer ring $\mathcal O$ and arithmetic Frobenius $\varphi$, the formal logarithm identifies $\widehat E(q\mathcal O)$ with $q\mathcal O$. At a supersingular $q$ the operator on this logarithm is $1+\varphi^2/q$. It maps $q\mathcal O$ bijectively to $\mathcal O$, since $q+\varphi^2$ reduces to an automorphism. Thus Ota's integral formal point exists in this case as well. At the rational base its logarithm is $q/\#E(\mathbf F_q)$, a generator of $q\mathbf Z_q$. In the point-first convention the traced pairing gives $h_r=-\langle u_q,(c_r)_q\rangle_q$ for the descended second derivative. The argument takes no cyclotomic unit root or signed $q$-adic $L$-function as input. [Ota, Lemma 5.5, Definition 5.6, Proposition 5.7 and Corollary 5.13](https://arxiv.org/pdf/1509.00682#page=29)

The rest of the deduction uses the same rational Kummer rank, full image and local comparisons as in the audit. Rubin's squarefree operator at $r$ is $F_r^{-1}-1=0$. At a further nonidentity-unipotent prime it maps the finite line isomorphically onto the singular line. One first pairs with a rational Kummer class strict at $q$ to force $D_{1,r}\bar z_r=0$, giving descent of $D_{2,r}\bar z_r$. If $h_r\ne0$ and $\dim S\ge3$, reciprocity with $c_r$ makes a nonzero class in $\ker(S\to L_r)$ strict at $q$ too. Choose a further unipotent prime $t$ splitting in the $q$-power ray field of $r$ and detecting that class and $c_r$. A squarefree comparison at another unipotent prime kills the lower derivative at $rt$. The higher mixed derivative then descends and has nonzero singular component at $t$, by Ota's comparison at the **added prime**. Pairing with the strict class leaves exactly one nonzero local term, contrary to global reciprocity. This gives $\dim S\le2$. The rational points give equality, and any nontrivial $q$-primary torsion group has an element of order $q$. [Full descent, prime selection and reciprocity proof](ota_rubin_audit.md) · [Rubin, Chapter IV §5](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=96) · [Ota, Theorem 3.19, arXiv v1](https://arxiv.org/pdf/1509.00682#page=14)

There is one bad-place detail at $q=97$. Here $97\mid388$, so the earlier shortcut $E(\mathbf Q_{389})[q]=0$ is unavailable. The ray extension is unramified at 389 and the Tamagawa number is one. Ota's off-support Kummer condition therefore places the derivative in $L_{389}$, whose pairing with a Selmer class vanishes. This proves exactly the property the reciprocity sum needs. The cyclic-support theorem that would require $E(\mathbf F_r)[q]$ to be a line cannot be applied directly at our $r$. [Ota, Proposition 3.14 and Corollary 3.16](https://arxiv.org/pdf/1509.00682#page=12)

An independent implication follows from Bullach–Honnor's Theorem 1.4(b). For the degree-$q$ real subfield $K$ of $\mathbf Q(\mu_r)$ set $R=\mathbf Z_q[\operatorname{Gal}(K/\mathbf Q)]$, $\mathfrak m=(q,Y)$ and $X=\mathrm{Sel}_{q^\infty}(E/K)^\vee$. The hypotheses hold because $K$ is totally real, $E$ has good reduction at $q$, and the $q$-adic image contains $\mathrm{SL}_2(\mathbf Z_q)$. Residual invariants over $K$ vanish, so restriction embeds $S$ into $(X/\mathfrak m X)^\vee$. The Fitting ideal of $X$ lies in $\mathfrak m^{\dim S}$ by a minimal presentation. The theorem places the involuted Mazur–Tate element in that ideal. Reduction modulo $q$ and inversion preserve augmentation order. Projection to the degree-$q$ field preserves the first three coefficients since $q>3$. A change between full and component real period multiplies them by a unit. This proves the implication above at either reduction type. [Bullach–Honnor, Hypothesis 1.2, Theorem 1.4(b) and §2.1, preprint](https://arxiv.org/pdf/2511.07203#page=2)

## Certificates

The table gives the smallest eligible $r$ with nonzero moment, the least positive primitive root $g\bmod r$, and $h_r$ in the inverse-generator convention below. The image column gives a good Frobenius prime $\ell$ and the nonsquare $d_\ell=(a_\ell^2-4\ell)\bmod q$. Each row therefore has full residual image and certifies $\#\Sha(E/\mathbf Q)[q^\infty]=1$. A dagger identifies a prime the question highlighted. The separate control lies outside the specified interval.

| $q$ | $a_q$ | Smallest $r$ | $g$ | $h_r$ mod $q$ | Image check $(\ell,d_\ell)$ |
|---:|---:|---:|---:|---:|:---:|
| 5 | -3 | 116,201 | 3 | 3 | (3, 2) |
| 7 | -5 | 38,711 | 7 | 6 | (2, 3) |
| 11 | -4 | 2,678,941 | 2 | 9 | (2, 7) |
| 13 | -3 | 6,016,063 | 3 | 6 | (3, 5) |
| 17 | -6 | 8,080,441 | 7 | 16 | (5, 6) |
| 19 † | 5 | 38,078,281 | 7 | 6 | (2, 15) |
| 23 | -4 | 32,884,757 | 2 | 11 | (2, 19) |
| 29 † | -6 | 564,252,131 | 2 | 15 | (3, 21) |
| 31 † | 4 | 280,446,709 | 2 | 27 | (2, 27) |
| 37 | -8 | 1,606,157,347 | 2 | 31 | (3, 29) |
| 41 | -3 | 872,469,259 | 10 | 31 | (5, 30) |
| 43 † | 12 | 547,307,699 | 2 | 11 | (2, 39) |
| 47 | -2 | 3,051,583,289 | 3 | 43 | (2, 43) |
| 53 | -6 | 954,604,943 | 5 | 50 | (3, 45) |
| 59 † | 3 | 7,945,758,449 | 3 | 41 | (2, 55) |
| 61 † | -8 | 7,922,269,471 | 15 | 51 | (3, 53) |
| 67 † | -5 | 5,986,862,587 | 2 | 15 | (2, 63) |
| 71 † | -10 | 28,881,149,251 | 2 | 17 | (2, 67) |
| 73 | -7 | 454,927,052,537 | 5 | 35 | (5, 62) |
| 79 † | -13 | 43,820,919,379 | 2 | 6 | (2, 75) |
| 83 † | -12 | 38,817,999,421 | 13 | 25 | (2, 79) |
| 89 † | -8 | 30,489,117,151 | 6 | 36 | (7, 86) |
| 97 † | -9 | 469,024,668,227 | 2 | 49 | (11, 69) |

**Supersingular control outside the requested interval**

| $q$ | $a_q$ | Smallest $r$ | $g$ | $h_r$ mod $q$ | Image check $(\ell,d_\ell)$ |
|---:|---:|---:|---:|---:|:---:|
| 107 | 0 | 354,132,545,293 | 2 | 13 | (2, 103) |

For $q=5$ the first split candidate is $r=13{,}001$. Its exact bins are $(2,12,-28,12,2)$ and its quadratic digit is zero. At $116{,}201$ the bins are $(-10,156,-10,-68,-68)$ and the digit is 3. For each of the other 22 requested $q$, the first split candidate already works. The direct GP scan tested 6,800,315 progression primes to find the first candidates and another 476 for the replacement at 5, counting each $q$'s search separately. The control at 107 took a further 1,221,526 progression primes. [First scan](../verified_data/mt_sweep/split_first.json) · [Continuation after the zero](../verified_data/mt_sweep/split_after_5_13001.json) · [Machine-readable certificates](../verified_data/mt_sweep/certificates.json)

## Residual image check

The image column certifies an irreducible Frobenius polynomial, so the residual representation has no invariant line. At the multiplicative prime 389, the minimal discriminant has valuation one. Tate uniformization supplies a full integral one-parameter group of transvections on $T_qE$ as tame inertia varies. A conjugate fixes a different line modulo $q$ by irreducibility. The primitive fixed vectors of these two subgroups give an integral basis, in which the full upper and lower elementary matrices generate $\mathrm{SL}_2(\mathbf Z_q)$. The Weil-pairing determinant is the surjective cyclotomic character. Consequently the image is $\mathrm{GL}_2(\mathbf Z_q)$ and its reduction is $\mathrm{GL}_2(\mathbf F_q)$. For the general supersingular applicability assertion beyond the table, semistability also gives surjectivity at $q\ge11$ by Mazur's theorem as recalled by Bullach–Honnor. The two smaller coefficients 5 and 7 have explicit tests in the table. [Bullach–Honnor, Remark 1.3](https://arxiv.org/pdf/2511.07203#page=2) · [Point-count and image verifier](../verified_data/mt_sweep/sweep.py)

## What was counted

For each $q$, the search starts at $r=1$ and enumerates successive primes in the progression $r\equiv1\bmod 2q^2$. This contains every odd prime with $q^2\mid r-1$. A completely split prime must satisfy $q^2\mid r+1-a_r$. For each survivor PARI computes the two invariant factors of $E(\mathbf F_r)$. Complete splitting is equivalent to divisibility of the smaller factor by $q$. This accepts higher $q$-power torsion and requires no particular local image of the rational basis. At a zero moment the search resumes immediately above that $r$. The receipts retain the count of progression primes, trace checksum, invariant factors, and each zero attempt. Explicit pairs of points are independently tested for order $q$ and linear independence at each split prime. [PARI search](../verified_data/mt_sweep/split_search.gp) · [Torsion basis verifier](../verified_data/mt_sweep/split_verify.py)

An independent sieve checks the largest searches at $q=73,97,107$. If the full torsion is rational then $\#E(\mathbf F_r)=q^2m$ and the group exponent divides $qm$. Hence both $[qm]P$ and $[qm]Q$ must vanish for a possible Hasse-interval integer $m$. The sieve uses a conservative interval and projective $x$-coordinates, retaining sign ambiguities. PARI classifies every survivor by its actual invariant factors. This gives an independent way to exclude smaller candidates. The interval sieve and the direct trace enumeration share the final PARI group computation, whose positive results are also checked using two explicit independent torsion points. [Hasse sieve](../verified_data/mt_sweep/hasse_search.py) · [73 receipt](../verified_data/mt_sweep/hasse_73.json) · [97 receipt](../verified_data/mt_sweep/hasse_97.json) · [107 receipt](../verified_data/mt_sweep/hasse_107.json)

Write $d=(r-1)_q$, $\sigma$ for the image of $g$ in the cyclic ray quotient of order $d$, and $Y=\sigma^{-1}-1$. With the positive real component period and the Néron plus symbol $M^+$ for the oriented path $\infty\to a/r$, put

$$
B_i=\sum_{\log_g(a)\equiv i\bmod q}M^+(a/r),\qquad
h_r=\sum_{i=0}^{q-1}\binom{(-i\bmod q)}2 B_i\bmod q .
$$

All binomial arguments are represented in $[0,q-1]$. This gives the same digit as expansion in the full $q$-power ray group because $\binom{x}{2}\bmod q$ depends only on $x\bmod q$. Constant and linear digits are both checked to vanish. The level-389 Manin table consists of 390 exact integral edges from the plus eigensymbol of the indicated curve. Its sign symmetry and zero infinity edge are checked before the computation. [PARI table exporter](../verified_data/prime16231/manin_table.gp) · [Exact edge table](../verified_data/prime16231/manin_table.json)

For the fast sum, the plus sign identifies $a$ with $-a$, and the Fricke involution identifies $a$ with $b=-(389a)^{-1}\bmod r$. Indeed, for $u=(1+389ab)/r$, the matrix with rows $(u,b),(389a,r)$ lies in $\Gamma_0(389)$. Its product with $W_{389}$ carries the endpoints $\infty,a/r$ to $b/r,\infty$. The Fricke eigenvalue is $-1$ (root number $+1$), cancelling the reversal of the path. On exponents modulo $(r-1)/2$ this is a reflection. Enumerating one closed half-interval gives exactly one representative per orbit, with the fixed points counted separately. This reduces the number of Manin paths to approximately $r/4$ while retaining every numerator's contribution.

The forward evaluator sums exact bins using convergent denominators. A second evaluator walks the Euclidean remainders for the inverse cusp. Reversing the continued fraction reverses the continuants and changes the numerator to $\pm a^{-1}\bmod r$ by the determinant identity for adjacent convergents. Thus the decreasing remainders, read backwards, give the inverse cusp's denominators. That evaluator changes the signs of the logarithm coordinates accordingly. Its OpenCL quotient estimate is used only to propose a remainder. It corrects in integer arithmetic and takes an integer remainder whenever the candidate fails $0\le s<y$. Each step still satisfies $s\equiv x\bmod y$. All primes lie within the checked unsigned-integer bounds. Each completed residue has arithmetic error **zero**. [Forward evaluator](../verified_data/mt_sweep/moment_search.py) · [Inverse evaluator](../verified_data/mt_sweep/gpu_moment.py)

The two paths share the curve, period, prime search, normalized Manin table and Fricke identity. We used forward CPU bins for all requested primes except 73 and 97, including both $q=5$ candidates. The forward GPU evaluator supplied the bins at $q=73,97,107$. On overlapping controls both forward implementations reproduce the entire integer bin vector. The inverse GPU path independently computes three signed sums with weights reduced modulo $q$ for each conductor. They agree **before** reduction of those sums. Direct PARI evaluation on all numerators at both $q=5$ candidates and at the $q=7$ witness checks the reflection and path summation. Direct PARI evaluations also check six Fricke pairs at each of the three largest conductors. These controls use the same underlying canonical PARI plus eigensymbol. The global Selmer implications are deductions from the comparison theorems. [Direct all-unit PARI controls](../verified_data/mt_sweep/moment_controls.gp) · [Forward GPU bins](../verified_data/mt_sweep/moment_bins_gpu.py) · [Inverse-path receipts](../verified_data/mt_sweep/gpu_replay.jsonl)

## Reproduction and scope

Run from the repository root with Python 3.13, PARI/GP 2.19.1 and a C compiler. The one-command search defaults to the Hasse sieve and CPU moment evaluation. Add `--engine gpu` for the inverse OpenCL path or `--scan pari` to repeat the archived direct trace search. Supply the local GP executable path if needed. The final command compares the saved receipts and report without launching a new search.

~~~sh
python -B verified_data/mt_sweep/sweep.py --gp gp --out sweep-local.json
python -B verified_data/mt_sweep/sweep.py --gp gp --primes 107 --engine gpu
gp -fq verified_data/mt_sweep/moment_controls.gp
python -B verified_data/mt_sweep/verify_receipts.py
~~~

Each conclusion is fixed-prime. Stein–Wuthrich's Theorem 12.3 already covers the ordinary arithmetic conclusions in this range and explicitly lists 107 among its exclusions. These receipts supply a different certificate and identify the smallest nonzero conductor under the two stated restrictions. Existence of such a conductor for every $q$ and finiteness of the full Sha remain open here. Literature priority is undetermined. [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32)
