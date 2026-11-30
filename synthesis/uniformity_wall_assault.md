# The uniformity problem for Sha of 389a1

30 November 2026. For \(E\colon y^2+y=x^3+x^2-2x\), **16,231 remains the only good ordinary prime \(5\le q\le200000\) with positive normalized regulator valuation**. Its regulator and analytic quadratic coefficient both have valuation one. At every good ordinary nonanomalous prime in this range, a rank-two Fermat-quotient formula independently recovers the regulator digit. There are also three zeros of Katz's \(E_2\bmod q\) in this range, all at primes with **unit** regulator. [Height census](../verified_data/uniformity_wall/census/summary.json) · [Katz and sigma data](../verified_data/uniformity_wall/sigma.csv)

The least-exponent integer lift in the degree-\(q\) ray quotient satisfies \(|\widetilde h_r|>q\) at **all 24** certified witness primes. At the rejected \(q=5\) candidate that lift is exactly zero. The congruence \(r\equiv1\bmod 2q^2\) already gives \(\sqrt r>q\), and splitting on \(E[q]\) imposes a further condition. A theorem that supplies an eligible \(r\) with nonzero quadratic digit for **each** sufficiently large \(q\) would prove finite prime support. Finiteness also requires finite primary groups at the remaining primes. No known theorem located in this audit gives even density-one vanishing in the coefficient prime \(q\) for this curve. [Exact lifts](../verified_data/uniformity_wall/lifts/lifts.csv) · [Fixed-prime converse audit](mt_converse_audit.md) · [Banwait, §1.1](https://arxiv.org/html/2609.08431v1#S1.SS1)

## The height formula

Use the full rational basis \(P=(0,0),\,Q=(1,0)\), so \(S=P+Q=(-2,-1)\). Put \(\omega=dx/(2y+1)\), \(\eta=x\omega\), \(t=-x/y\), and \(z=\log_E(t)=\int_0^t\omega\). At a good ordinary prime \(q\ge5\), take \(\gamma=1+q\) and \(L=\log_q(1+q)\). The scalar regulator is the determinant of the cyclotomic height matrix divided by \(L^2\). Schneider's conjecture predicts that the determinant in \(\mathbf Q_q\) is nonzero. Divisibility of its normalization by \(q\) is compatible with the conjecture. [Stein–Wuthrich, §§4.1 and 6](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=14)

**Katz's digit on this model.** Complete the square with \(Y=y+\tfrac12\) and set \(f(x)=x^3+x^2-2x+\tfrac14\). In \(\mathbf F_q[x]\) put
\[
 A=[x^{q-1}]f(x)^{(q-1)/2},\qquad B=[x^{q-2}]f(x)^{(q-1)/2}.
\]
Cartier sends \(\omega=dx/(2Y)\) to \(A\omega\) and \(\eta\) to \(B\omega\), with \(A=a_q\bmod q\). On the ordinary locus \(A\ne0\). The reduction of the unit-root line is the kernel of Cartier, so its generator \(\eta+c\omega\) has \(c\equiv-B/A\bmod q\). In these unshifted coordinates \(b_2=4\) and \(c=(4-E_2(E,\omega))/12\). Consequently
\[
                       E_2(E,\omega)\equiv 4+12B/A\pmod q .
\]
The constant 4 accounts for the \(x^2\) coefficient of the minimal model. The coefficient formula uses standard Cartier and unit-root identities. It has no ordinary value when \(A=0\). [Katz, *On a Question of Zannier*, §§1–3](https://web.math.princeton.edu/~nmk/zannier_publ.pdf) · [Harvey, equation (2)](https://arxiv.org/pdf/0708.3404#page=3)

**From sigma to the determinant.** Write \(D_\omega=d/dz\). The canonical Mazur–Tate sigma function is characterized by
\[
 -D_\omega(D_\omega\log\sigma_q)=x+c,\qquad
 \sigma_q(t)=t+O(t^2),\qquad \sigma_q([-1]t)=-\sigma_q(t).
\]
Equivalently, in the formal logarithm coordinate it is the classical formal sigma series for \(\wp(z)=x(z)+1/3\), times \(\exp(E_2z^2/24)\). Here \(z=t+t^3/3+t^4/2+O(t^5)\). Since the classical sigma in \(z\) starts \(z+O(z^5)\), this gives
\[
 \frac{\sigma_q(t)}{t}=1+\frac{8+E_2}{24}t^2+\frac12t^3+O(t^4).
\]
The canonical series in \(t\) has integral coefficients on the good ordinary locus. We use the Stein–Wuthrich self-height, which fixes the sign and the factor of two. [Mazur–Stein–Tate, §§1–3](https://www.maths.tcd.ie/EMIS/journals/DMJDMV/vol-coates/mazur_stein_tate.pdf) · [Stein–Wuthrich, (4.1)](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=15)

Let \(m=q+1-a_q\). For \(R=P,Q,S\), write \(mR=(A_R/d_R^2,B_R/d_R^3)\) in globally reduced coordinates with \(d_R>0\). This multiple is in the formal group at \(q\), and the Tamagawa number one at 389 gives the required nonsingularity at the only bad place. Then
\[
 H_R=\frac{\widehat h_q(R)}{L}
   =\frac{2}{m^2L}\log_q\frac{d_R}{\sigma_q(-A_Rd_R/B_R)},\qquad
 R_\gamma=H_PH_Q-\left(\frac{H_S-H_P-H_Q}{2}\right)^2 .
\]
This identity in \(\mathbf Q_q\) also applies at anomalous ordinary primes. The precision lost in the denominator \(m^2\) must then be restored before reducing a result.

When \(q\nmid m\), \(q\mid d_R\), \(A_R,B_R\) are units and \(\sigma_q(t)/t\equiv1\bmod q^2\). The equation of \(mR\) gives \(B_R^2\equiv A_R^3\bmod q^2\), so \((d_R/t)^2\equiv A_R\bmod q^2\). For the Fermat quotient \(F_R=(A_R^{q-1}-1)/q\bmod q\), expansion of the logarithm yields \(H_R\equiv-F_R/m^2\bmod q\). In particular,
\[
\boxed{\quad 4m^4 R_\gamma\equiv4F_PF_Q-(F_S-F_P-F_Q)^2\pmod q.\quad}
\]
Although Katz's splitting enters the exact height, it drops out of this first nonanomalous digit. The \(A_R\) are normalized global numerators. An arbitrary unit rescaling of projective coordinates can change their Fermat quotients. Here \(P,Q,S\) are integral and nonsingular at every bad prime, so the evaluated division polynomials give the normalized coordinates up to the compatible denominator sign, which the logarithm kills. [Harvey, Proposition 9](https://arxiv.org/pdf/0708.3404#page=12) · [Chnaras, rank-one numerator criterion, §§6–7](https://arxiv.org/html/2502.16910v1)

**Precision and checks.** The C recurrence for the two Cartier coefficients differentiates the reversed cubic power \(g(X)^{(q-1)/2}\), \(g=1+X-2X^2+X^3/4\). The Python arithmetic evaluates division polynomials modulo \(q^3\). For a nonanomalous prime it integrates the logarithm through degree two and uses \(E_2\bmod q\) in the sigma correction. The remainder in each normalized height lies in \(q^2\mathbf Z_q\), which gives the same absolute bound for the determinant. All 17,929 determinants agree with the independent height census through its certified leading digit. At 16,231 this checks both residue digits. The first two normalized self-heights at \(q=5\), for instance, are 0 and 14 modulo 25, the third is 20, and their determinant is 16 modulo 25. [Cartier recurrence](../verified_data/uniformity_wall/cartier.c) · [Division-polynomial implementation](../verified_data/uniformity_wall/sigma.py) · [Per-prime digits](../verified_data/uniformity_wall/sigma.csv)

For the 12 anomalous primes \(m=q\). We compute \(q^2 H_R\bmod q^3\) from coordinates modulo \(q^4\), the cubic term of \(\sigma_q(t)/t\) and the Frobenius value \(E_2\bmod q^2\). The determinant gives \(q^4 R_\gamma\bmod q^3\) with exact valuation two in each case, hence \(v_q(R_\gamma)=-2\). The ordinary residue \(R_\gamma\bmod q\) is undefined at those primes. The controls compare the three diagonal heights with PARI's bilinear height, using \(H_S=H_P+H_Q+2H_{P,Q}\). The anomalous control shares the lifted Frobenius slope with PARI. The nonanomalous division-polynomial calculation uses its own Cartier coefficients and no PARI height or slope. [Control code](../verified_data/uniformity_wall/sigma_controls.py) · [Compared heights](../verified_data/uniformity_wall/sigma_controls.json)

## Census and analytic comparison

| Prime class in \(5\le q\le200000\) | Count | Result in the indicated normalization |
|---|---:|---|
| Good ordinary, nonanomalous | 17,929 | 17,928 unit regulators and one of valuation one |
| Good ordinary, anomalous | 12 | All normalized regulator valuations are \(-2\) |
| Good supersingular | 40 | No ordinary unit root. The normalized de Rham regulator vector has coordinate valuations \((0,1)\) in \((\omega,x\omega)\) throughout |
| Split multiplicative | 1 | At 389 the Tate-normalized regulator is a unit. The exceptional zero moves the analytic leading term to degree three |

All **17,982** primes are accounted for. Independent point counts classify the reductions. The scalar census uses the canonical projected height or a certified determinant precision bound. The supersingular vector assertion specifies its lattice and has a separate two-prime Frobenius basis check. At 389 the board's cubic is \(355\bmod389\). [Enumeration, exact inputs and bounds](../verified_data/uniformity_wall/census/README.md) · [Point counts and regulator controls](../verified_data/uniformity_wall/census/checks.json)

At the sole positive prime \(q=16231\), \(a_q=128\), \(E_2\equiv12085\bmod q\), and two computations give
\[
 R_\gamma\equiv1930q=31\,325\,830\bmod q^2,\qquad
 [T^2]L_q\equiv9534q=154\,746\,354\bmod q^2.
\]
The analytic run integrates the trivial branch with generator \(1+q\) and the full real Néron period. The independent archived raw logarithmic moments agree after period conversion. Those analytic implementations share their classical period-calibrated symbol and row cache. Neither takes a regulator digit as input. With a unit ordinary multiplier, the common valuation gives the fixed-prime Sha bound zero. Katz's digit vanishes at \(7,2383,18089\), whereas each corresponding regulator is a unit. [New integration receipt](../verified_data/uniformity_wall/census/analytic.json) · [Two-digit analytic proof](prime16231_certificate.md)

For a uniformly random symmetric \(2\times2\) matrix over \(\mathbf F_q\) the singular probability is \(1/q\). There are \(q(q-1)\) solutions to \(ac=b^2\) with \(a\ne0\) and \(q\) with \(a=b=0\). On the nonanomalous ordinary sample \(\sum 1/q=1.91059805\ldots\), against **one** observed positive valuation. The sum over all ordinary primes is \(1.91434225\ldots\) and over all primes in the interval is \(1.93028080\ldots\). The additional ordinary range \(50000<q\le200000\) contributes just \(0.12012939\ldots\), with zero new hits. Under independent Bernoulli trials the corresponding probability of zero new hits is about \(0.887\). The comparison is descriptive. The prime harmonic sum grows like \(\log\log X\), and even the model permits infinitely many positive valuations of regulators that are nonzero in \(\mathbf Q_q\). [Directed bounds for the finite sums](../verified_data/uniformity_wall/census/summary.json)

## The integer lifts and the least split prime

Use the sweep's **component** real period, oriented path \(\infty\to a/r\), both signs of the numerator, and least primitive root \(g\bmod r\). Put \(j_d(a)=(-\log_g a\bmod d)\) in \([0,d-1]\). For each \(d\mid r-1\) define the integer
\[
 H_d(r)=\sum_{a=1}^{r-1}\binom{j_d(a)}{2}M^+(a/r).
\]
The sweep's projected lift is \(H_q\). The unreduced ray exponent gives \(H_{r-1}\). We also computed the even quotient \(H_{(r-1)/2}\) and the full \(q\)-power quotient \(H_{(r-1)_q}\). These four exact integers give the same residue \(h_r\bmod q\). They can have different sizes and signs. For example, at the rejected conductor 13001 and \(q=5\), \(H_q=0\) but \(H_{r-1}=-3313093450\). Changing a group-ring representative by \((X-1)(X^d-1)\) preserves its class and changes its integral quadratic coefficient at \(X=1\) by \(d\). Thus a claim about real size must fix the section and the generator. [Four exact lifts for each conductor](../verified_data/uniformity_wall/lifts/full.jsonl) · [Section-dependence proof](refined_mt_split_primes.md)

The table gives all 23 witness primes from the original interval and its supersingular control at 107. The absolute error in each integer is zero. \(H_{r-1}\) is included for the literal full-log interpretation. The final column measures the projected size against the proposed nonvanishing window.

| \(q\) | Witness \(r\) | \(H_q(r)\) | \(H_{r-1}(r)\) | \(\lvert H_q\rvert/q\) |
|---:|---:|---:|---:|---:|
| 5 | 116,201 | 838 | -14,663,042,252 | 167.60 |
| 7 | 38,711 | 90 | 3,835,744,702 | 12.86 |
| 11 | 2,678,941 | 350 | 129,644,731,845,880 | 31.82 |
| 13 | 6,016,063 | 40,722 | 3,353,992,192,974,910 | 3,132.46 |
| 17 | 8,080,441 | -39,492 | -3,841,738,599,066,280 | 2,323.06 |
| 19 | 38,078,281 | -246,576 | -801,541,178,678,155,400 | 12,977.68 |
| 23 | 32,884,757 | -343,310 | 258,090,135,738,040,586 | 14,926.52 |
| 29 | 564,252,131 | 3,234,588 | 263,575,503,858,238,826,136 | 111,537.52 |
| 31 | 280,446,709 | -1,218,304 | 28,719,372,134,443,552,256 | 39,300.13 |
| 37 | 1,606,157,347 | -2,394,128 | -1,289,731,610,118,094,689,249 | 64,706.16 |
| 41 | 872,469,259 | -22,448,002 | -1,466,647,465,651,152,112,818 | 547,512.24 |
| 43 | 547,307,699 | 38,973,276 | 296,767,128,821,043,738,267 | 906,355.26 |
| 47 | 3,051,583,289 | -15,508,406 | 15,996,538,319,378,158,021,442 | 329,966.09 |
| 53 | 954,604,943 | -13,738,398 | -3,295,881,044,386,272,727,318 | 259,215.06 |
| 59 | 7,945,758,449 | 40,539,000 | -388,409,588,399,278,169,167,528 | 687,101.69 |
| 61 | 7,922,269,471 | -155,515,484 | 363,260,257,257,571,543,589,956 | 2,549,434.16 |
| 67 | 5,986,862,587 | 27,408,978 | -32,318,414,975,175,304,640,746 | 409,089.22 |
| 71 | 28,881,149,251 | 304,138,102 | -5,194,745,479,781,741,512,844,859 | 4,283,635.24 |
| 73 | 454,927,052,537 | 516,161,208 | 3,218,590,598,671,713,032,513,701,088 | 7,070,701.48 |
| 79 | 43,820,919,379 | 86,694,448 | 1,142,200,622,992,065,356,873,284 | 1,097,398.08 |
| 83 | 38,817,999,421 | 147,728,156 | -23,449,960,863,891,300,778,710,862 | 1,779,857.30 |
| 89 | 30,489,117,151 | 150,556,886 | 37,140,885,382,696,284,178,408,181 | 1,691,650.40 |
| 97 | 469,024,668,227 | -889,068,680 | 14,293,799,067,824,463,405,076,724,261 | 9,165,656.49 |
| 107 | 354,132,545,293 | 580,941,426 | -536,097,174,237,467,179,687,977,982 | 5,429,359.12 |

Across the 24 witnesses, \(|H_q|/q\) ranges from **12.86** to **9,165,656.49**, with median **369,527.65**. The minimum, median and maximum of \(|H_q|/\sqrt r\) are **0.214, 384.190 and 1,789.631**. Dividing instead by \(q^2\sqrt r\) gives **0.00177, 0.10977 and 0.90098**. The unweighted log-log regression of \(|H_q|\) on \(r\) has slope 0.9952 in this selected sample. \(q\) also varies with \(r\), and this fit estimates no fixed-\(q\) asymptotic. The full-log lifts are still larger. The smallest witness value of \(|H_{r-1}|/q\) exceeds \(5.4\cdot10^8\). The data preserve the exact rational ratios to \(q\) and rounded ratios to \(\sqrt r\). [Projected scales](../verified_data/uniformity_wall/lifts/summary.json) · [All lift scales](../verified_data/uniformity_wall/lifts/full_scaling.csv)

The projected calculation reapplies unreduced binomial weights to the archived exact Manin bins. The full-order calculation revisits all numerator contributions using Fricke and sign pairing, a two-word integer accumulator and final Python integer reconstruction. It compares projected sums with the archived bins and full sums with independently computed controls. Shared inputs include the integral Manin table, curve, root, orientation and Fricke identity. [Kernel and arithmetic bounds](../verified_data/uniformity_wall/lifts/full.py) · [Verification](../verified_data/uniformity_wall/lifts/full_checks.json)

**The quantitative gap.** For a nonzero integer, \(0<|H_d|<q\) suffices to force nonzero residue. A congruence or height estimate alone supplies neither the strict lower bound nor cancellation. At every possible conductor \(r=1+2kq^2\), \(k\ge1\). Even a hypothetical uniform estimate \(|H_d|\le C\sqrt r\) can certify the upper half of the window by itself only when
\[
 C<q/\sqrt r=(2k+q^{-2})^{-1/2},\qquad r<(q/C)^2.
\]
At the actual witnesses \(q/\sqrt r\) ranges from \(0.00010823\) at 73 to \(0.035578\) at 7. These are thresholds on an upper estimate, not lower bounds on the lift. The checked integral Manin edges have absolute value at most 2, giving the unconditional termwise bound \(|H_q|\le 4(r-1)\operatorname{bitlength}(r)\binom{q-1}{2}\) by the continued-fraction step bound. An estimate on individual symbols does not deliver the required cancellation.

Xylouris's Linnik exponent \(5\) bounds the least **progression** prime by \(P(1,2q^2)\ll(2q^2)^5\). Combining that ceiling with the hypothetical square-root estimate gives \(O(q^5)\), four powers of \(q\) above the desired \(O(q)\) scale. Even an exponent-one progression ceiling would only reach the threshold scale, where the constants and nonvanishing matter. For an envelope of order \(q^2\sqrt r\) the same exponent-five substitution gives \(O(q^7)\), six powers above. These exponent comparisons do not establish an asymptotic for the first prime. [Xylouris, Theorem 1](https://doi.org/10.22405/2226-8383-2018-19-3-80-94)

An eligible prime must split completely in \(K_q=\mathbf Q(E[q],\mu_{q^2})\). For \(q\ge5,\ q\ne389\), residual surjectivity and the determinant give \([K_q:\mathbf Q]=n=q(q^2-1)(q^2-q)\). Indeed the maximal abelian subfield of the \(q\)-division field is \(\mathbf Q(\mu_q)\). Only \(q,389\) can ramify, and \(\log|D_{K_q}|\le(n-1)\log(389q)+n\log n\). Effective Chebotarev supplies a completely split prime with an unconditional discriminant-power bound. Under GRH the Bach–Sorenson bound \((4\log |D_{K_q}|+2.5n+5)^2\) gives \(O(q^{10}\log^2 q)\). Even this last conditional bound is only for **splitting**. At \(q=5\) the first split prime, 13001, actually fails. To bound the first **witness** requires information on \(h_r\) among split primes. [Serre, Proposition 5](https://www.college-de-france.fr/media/jean-pierre-serre/UPL7902704499476033975_UPL61373_Serre_Chebotarev.pdf#page=9) · [Bach–Sorenson, Theorem 5.1](https://www.ams.org/mcom/1996-65-216/S0025-5718-96-00763-6/S0025-5718-96-00763-6.pdf#page=13) · [Sweep and rejected candidate](supersingular_ota_sweep.md)

## What would prove uniform finiteness

Write \(S=\Sha(E/\mathbf Q)\). As a torsion group, \(S\) is the direct sum of its primary groups, and a nonzero \(q\)-primary group contains a point of order \(q\). Thus finiteness is equivalent to two requirements. There is a bound \(B\) with \(S[q]=0\) for all primes \(q>B\), and each \(S[q^\infty]\) with \(q\le B\) is finite. A finite list of exceptional primes still needs individual finiteness proofs. The rank-two Kummer sequence also gives the exact test \(S[q]=0\iff\dim_{\mathbf F_q}\operatorname{Sel}_q(E/\mathbf Q)=2\), since the rational basis is saturated and the curve has trivial torsion. The full-image and divisibility inputs apply prime by prime. Neither imposes an upper bound on this dimension as \(q\) varies. [Stein–Wuthrich, §§6–7](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=19) · [Banwait, §1.1](https://arxiv.org/html/2609.08431v1#S1.SS1)

### A sharp ordinary criterion

Put \(c_2(q)=[T^2]L_q(E,T)\), let \(\alpha\) be the ordinary unit root, and let \(m=q+1-a_q\). The multiplier \(\epsilon_q=(1-\alpha^{-1})^2\) has valuation \(2v_q(m)\) because \(m=(1-\alpha)(1-q/\alpha)\). Rank two forces order at least two for the algebraic characteristic series \(f_q\). Kato's integral divisibility then forces the two lower analytic coefficients to vanish. If \(c_2(q)\ne0\), both orders are exactly two. Schneider and Perrin-Riou's leading-term theorem gives nondegeneracy of the height and finiteness of \(S[q^\infty]\). With Tamagawa product and rational torsion order both one, the bound is
\[
0\le v_q(\#S[q^\infty])\le
D_q:=v_q(c_2(q))-v_q(R_\gamma)-2v_q(m).
\]
In fact integral main-conjecture equality applies here at every good ordinary \(q\ge5\). The residual representation is surjective, and it is ramified at the auxiliary multiplicative prime 389 since \(v_{389}(\Delta)=1\). The quotient of the analytic and algebraic characteristic series is then a unit, so the bound is an equality whenever \(c_2(q)\ne0\). [Stein–Wuthrich, Theorems 6.1, 7.3 and 7.5](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22)

Consequently a sufficient ordinary statement is that for every sufficiently large ordinary \(q\), the analytic order is two and \(D_q=0\). Under Schneider nondegeneracy at those primes this is also necessary for vanishing, by the same order criterion and equality of characteristic ideals. Without nondegeneracy, the tame criterion below still makes sense. The determinant formula in this report can decide the first height digit at each nonanomalous prime. Even a proof of Schneider nondegeneracy for all ordinary primes would leave the valuation of the analytic leading coefficient to establish. At 16,231 both valuations are positive and \(D_q=0\). At anomalous primes the multiplier in \(D_q\) is essential. A route using only ordinary primes also needs a separate argument for supersingular primes. [Ordinary and supersingular leading terms](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=19) · [Fixed-prime computation](prime16231_certificate.md)

### One tame witness for each coefficient prime

For a good prime \(q>3\), call \(r\) eligible when \(r\nmid389q\), \(q^2\mid r-1\), and Frobenius at \(r\) acts trivially on \(E[q]\). For the two rational generators let \(u_P,u_Q\in E[q]\) be their local Kummer translations at \(r\). With \(\zeta=g^{(r-1)/q}\), put \(w_r=\log_\zeta e_q(u_P,u_Q)\). On the eligible primes with \(w_r\ne0\), the ratio \(h_r/w_r^2\) is invariant under a change of ray generator. Under the board's fixed-prime converse, the following horizontal conjecture on the analytic moments is equivalent to finite prime support. Together with finiteness of the remaining primary groups, it is equivalent to full finiteness.
\[
\exists B\ge389\quad\forall\text{ primes }q>B\quad\exists\text{ eligible }r\quad
w_r\ne0\quad\text{and}\quad h_r/w_r^2\in\mathbf F_q^\times .
\]
A nonzero quadratic moment forces the two-dimensional residual Selmer group by the fixed-prime Fitting inclusion and finite duality. Conversely, assuming \(S[q]=0\) at that prime, the board's application of the determinant and specialization theorems produces a positive-density set of such \(r\). The general converse uses theorems stated in preprints, including at supersingular \(q\). The finite computations here use neither direction to produce their digits. This formulation needs only one witness per \(q\), no bound on its size and no fixed positive density as \(q\) grows. [Fixed-prime argument and hypotheses](mt_converse_audit.md) · [Bullach–Honnor](https://arxiv.org/abs/2511.07203) · [Castella–Sano](https://arxiv.org/abs/2601.14504)

**Measured ratios.** All 24 selected witnesses have \(w_r\ne0\) and \(h_r/w_r^2=-2\bmod q\) in the component-period convention. At the failed candidate \((5,13001)\) both digits vanish and the ratio is undefined. At \((31,280446709)\), \(\#E(\mathbf F_r)=280452474\) has valuation three at 31. The full Tate pairing gives \(w_r=23\), \(w_r^2=2\), \(h_r=27\) and ratio \(29\bmod31\). This case needs the full pairing because projection by \(\#E(\mathbf F_r)/q^2\) can kill a torsion direction. Python Miller evaluation and PARI pairings agree across all 25 cases, using the same rational points, torsion basis and root. The analytic digits use the archived symbol bins. Each generator-change check preserves the ratio. [Pairing script](../verified_data/uniformity_wall/ratio/ratios.py) · [Exact residues and controls](../verified_data/uniformity_wall/ratio/ratios.json)

The arithmetic Chebotarev calculation gives relative density \(|\mathrm{GL}_2(\mathbf F_q)|/q^4\) for \(w_r\ne0\) among eligible \(r\) at fixed \(q\). The missing assertion is that at least one of those primes has \(h_r\ne0\), for each sufficiently large \(q\). Any theorem giving positive mass away from zero there would suffice. A theorem independently identifying one such ratio per \(q\) with the reduction of a fixed nonzero rational number would also suffice after excluding its numerator and denominator primes. The observed value \(-2\) motivates that stronger conjecture for this normalization. A formula involving \(\#S\) as a finite integer presupposes the very finiteness at issue. The selected first witnesses cannot establish a distribution over \(r\). [Selection and Kummer density](mt_converse_audit.md) · [Additional fixed-prime ratio experiments](refined_mt_split_primes.md)

### What is known at density one

For this non-CM curve, good ordinary **nonanomalous reduction** occurs for a density-one set of coefficient primes. Apart from finitely many small primes, its complement has \(a_q=0\) or \(1\) by Hasse's bound. For an auxiliary prime \(\ell\) of full residual image, Chebotarev bounds the upper density of these two traces by \(2\ell^3/|\mathrm{GL}_2(\mathbf F_\ell)|\), since fixing a trace leaves at most three free matrix entries. Letting \(\ell\) grow proves the assertion. This argument controls the reduction type only. It gives no constraint on a quadratic cyclotomic coefficient or the Kummer quotient of a rank-two Selmer group. [Full image on this curve](mt_converse_audit.md) · [Serre on Frobenius density](https://www.college-de-france.fr/media/jean-pierre-serre/UPL7902704499476033975_UPL61373_Serre_Chebotarev.pdf)

**No known density-one theorem supplies the required Sha vanishing for 389a1.** Banwait's 2026 survey of the rank-two problem explicitly identifies even vanishing at infinitely many coefficient primes for a fixed curve as open. Stein–Wuthrich and Kundu–Ray give finite ranges. The modern Kurihara and determinant results relate invariants and test classes at a chosen coefficient prime. Weston's density-one unobstructedness theorem in weight two concerns the adjoint deformation problem. The distribution theorems for individual real modular symbols ordered by denominator do not evaluate these jointly conditioned quadratic sums. Even a density-one vanishing result would still permit infinitely many exceptional coefficient primes. [Banwait, §§1.1–1.3](https://arxiv.org/html/2609.08431v1#S1.SS1) · [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32) · [Kundu–Ray](https://arxiv.org/pdf/2102.02411#page=10) · [Kim–Pollack](https://arxiv.org/abs/2505.09121) · [Weston](https://arxiv.org/abs/math/0212091) · [Petridis–Risager](https://doi.org/10.1007/s00222-017-0784-7)

## Reproduction and scope

From the repository root, the release check below reconciles the census, sigma determinants, exceptional coefficient, lift table and ratio receipts using Python alone. The second and third commands recompute the Cartier and division-polynomial digits and compare the 23 Frobenius and height controls using PARI/GP. The last command reruns the Tate and Weil pairings. Set `BSD_GP` to the PARI/GP executable. The underlying census and integer integrations have their own commands, precision and implementation-sharing notes. [Census replay](../verified_data/uniformity_wall/census/README.md) · [Integer integrations](../verified_data/uniformity_wall/lifts/README.md)

~~~powershell
python -B verified_data/uniformity_wall/verify.py
python -B verified_data/uniformity_wall/sigma.py
python -B verified_data/uniformity_wall/sigma_controls.py
python -B verified_data/uniformity_wall/ratio/ratios.py --gp $env:BSD_GP
~~~

The census extends the board's finite range, the integer lifts resolve a choice of section in the proposed archimedean test, and the ratio computations test the conjectural unit at the additional sweep witnesses. The report claims neither literature priority for the formulas nor a proof of full finiteness.
