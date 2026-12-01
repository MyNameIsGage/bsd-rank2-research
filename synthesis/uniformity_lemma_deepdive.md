# The regulator through one million and the split-prime uniformity lemma

30 November 2026. For \(E=389\mathrm a1\), **16,231 is the only good ordinary prime \(5\le q\le1{,}000{,}000\) with positive normalized regulator valuation**, and that valuation is one. The calculation resolves every ordinary prime in the interval. Katz's differential equation gives no general upper bound of one. In two independent rank-two control curves a unit \(\theta E_2\) occurs alongside regulator valuation two or five. [Complete census](../verified_data/uniformity_lemma/census/regulators.csv) · [Theta and second-digit checks](../verified_data/uniformity_lemma/theta.json)

At 12 coefficient primes, complete auxiliary-prime intervals contain **107 independent split primes, all with \(h_r/w_r^2=-2\)**, and 25 dependent primes, all with \(h_r=0\). One individual integer lift is already small enough, and eleven coefficient primes admit a two-lift Bézout combination equal to 2. The coefficients, auxiliary primes and lifts depend on \(q\). The exact ratio for every sufficiently large \(q\) remains open. Below we give an equivalent residual test on the normalized Kato element and identify which implications of existing Iwasawa theorems can reach it. [All 132 lifts and ratios](../verified_data/uniformity_lemma/combinations/lifts.csv) · [Fixed-prime converse](mt_converse_audit.md) · [Oriented determinant comparison](split_prime_leading_unit_proof.md)

## Coverage of the regulator census

| Reduction at \(q\) | Number of primes | Certified outcome |
|---|---:|---|
| Ordinary, nonanomalous | 78,397 | 78,396 units and one regulator of valuation one |
| Ordinary, anomalous | 26 | All 26 have valuation \(-2\) |
| Supersingular | 72 | No ordinary scalar regulator |
| Split multiplicative | 1 | \(q=389\), outside the good ordinary census |

The sieve contains **78,496** primes. The new range above 200,000 has 60,482 ordinary primes, including 14 anomalous primes. We ran the original Cartier kernel across the whole interval and checked that all intermediate products fit 64-bit signed integers. Hasse's bound determines the signed trace from its Cartier residue for \(q\ge17\). Direct point counts handle the four smaller primes. PARI independently checked all 78,496 traces and every ordinary regulator using vector heights. Its test for positive valuation works for every integral choice of splitting. For comparing both digits at nonanomalous primes the implementations generally share the Cartier splitting digit. They share the curve, rational generators, differential and cyclotomic coordinate throughout. [Methods, precision and replay](../verified_data/uniformity_lemma/census/README.md) · [PARI checks](../verified_data/uniformity_lemma/census/checks.json)

At \(q=16231\), \(R_\gamma\equiv1930q\pmod{q^2}\). A separate PARI Frobenius calculation gives \(R_\gamma/q\equiv64617541\pmod{q^2}\). The archived full-period analytic coefficient is \([T^2]L_q\equiv9534q\pmod{q^2}\). Their valuations agree at this prime. A unit regulator in another row is a height result and does not establish its analytic coefficient or its Sha bound. [Exceptional analytic certificate](prime16231_certificate.md) · [Prior census through 200,000](uniformity_wall_assault.md)

## The two regulator digits and Katz's operator

The minimal equation is \(y^2+y=x^3+x^2-2x\), the differential is \(\omega=dx/(2y+1)\), and the full rational basis is \(P=(0,0),Q=(1,0)\), with \(S=P+Q=(-2,-1)\). Let \(m=q+1-a_q\), \(L=\log_q(1+q)\), \(f=x^3+x^2-2x+1/4\), and \(j=(q-1)/2\). In \(\mathbf F_q\) set
\[
 A=[x^{q-1}]f^j,\qquad B=[x^{q-2}]f^j,\qquad e=E_2(E,\omega)=4+12 B/A .
\]
Here \(A=a_q\bmod q\) is nonzero at every ordinary prime. Cartier sends \(\omega,x\omega\) to \(A\omega,B\omega\). The unit-root line then has slope \(-B/A\) in this basis. The constant 4 in the formula for the Katz value is \(b_2\) of this model. [Katz, Theorem 3.1](https://web.math.princeton.edu/~nmk/zannier_publ.pdf) · [Cartier implementation](../verified_data/uniformity_wall/cartier.c)

For \(U=P,Q,S\), write \(mU=(A_U/d_U^2,B_U/d_U^3)\) in reduced global coordinates with \(d_U>0\), and put \(t_U=-A_Ud_U/B_U\in q\mathbf Z_q\). Write \(H_U=\widehat h_q(U)/L\) in the Stein–Wuthrich normalization. Its exact sigma formula and the first two terms needed for ordinary nonanomalous primes are
\[
 H_U=\frac{2}{m^2L}\log_q\frac{d_U}{\sigma_q(t_U)},\qquad
 H_U\equiv\frac{2}{m^2L}
 \left(\log_q(-B_U/A_U)-\frac{8+e}{24}t_U^2\right)\pmod{q^2}.
\]
Indeed \(\sigma_q(t)/t=1+(8+e)t^2/24+O(t^3)\), and \(v_q(L)=1\). The numerator in the logarithm encodes the global contribution to the height. Local parameters alone do not specify the Néron height. [Mazur–Stein–Tate](https://doi.org/10.4171/dms/4/17) · [Height derivation and normalizations](uniformity_wall_assault.md)

For \(q\nmid m\), the Katz term disappears modulo \(q\). Since \((d_U/t_U)^2\equiv A_U\pmod{q^2}\), let \(F_U=(A_U^{q-1}-1)/q\bmod q\). Then \(H_U\equiv-F_U/m^2\) and polarization gives the explicit first digit
\[
 \boxed{ R_\gamma\equiv
 \frac{4F_PF_Q-(F_S-F_P-F_Q)^2}{4m^4}\pmod q. }
\]
For the anomalous primes \(m=q\), the scalar in this census has no integral residue modulo \(q\). We compute \(q^4R_\gamma\bmod q^3\) from scaled heights \(q^2 H_U\). Their calculation includes the cubic term of sigma. The determinant is affine in the unknown next splitting digit at that precision. Two consecutive choices give the same determinant, of exact valuation two, in all 26 cases. [Anomalous residues and lift checks](../verified_data/uniformity_lemma/census/anomalous.json)

**A test for a second zero digit.** On a fixed nonanomalous ordinary curve write \(G(e)\) for the normalized Gram matrix at splitting parameter \(e\), now allowing a variable integral splitting. Let \(\ell_U=\log_E(mU)/m\) and \(v=(\ell_P/q,\ell_Q/q)^{\mathsf T}\bmod q\). In the formal logarithm coordinate \(z\), changing \(e\) to \(e+s\) multiplies sigma by \(\exp(sz^2/24)\). Thus the matrix changes by \(-s\ell\ell^{\mathsf T}/(12L)\). The determinant identity for a rank-one matrix update holds even for singular matrices. Since \(L/q\equiv1\pmod q\), if \(R_\gamma\equiv0\pmod q\) and \(G_0=G(0)\bmod q\), it gives
\[
 \frac{\det G(e)}q\equiv
 \frac{\det G(0)}q-
 \frac e{12}\,v^{\mathsf T}\operatorname{adj}(G_0)v\pmod q.
\]
Rank zero of \(G_0\) forces divisibility by \(q^2\). At rank one the slope vanishes precisely when the reduced local logarithm annihilates the radical of \(G_0\). Otherwise there is one splitting residue giving a zero second digit. Neither fact determines whether the canonical splitting has that residue. [Calculation from the three formal points](../verified_data/uniformity_lemma/theta.py)

At \(q=16231\) the matrix and local logarithms are
\[
 G_0=\begin{pmatrix}4156&4464\\4464&15980\end{pmatrix},\qquad
 v=(4023,10598)^{\mathsf T},\qquad \det G(e)/q\equiv13350-1250e\pmod{16231}.
\]
The cancelling residue is 11697. Katz's actual residue is 12085, giving the second digit 1930. The cancelling residue is an alternative splitting on the same fiber. [Coordinates, Fermat quotients and slope](../verified_data/uniformity_lemma/theta.json)

**What \(\theta\) differentiates.** Normalize the Katz operator by \(u\,d/du\) on Tate expansions. Ramanujan's identity gives \(\theta E_2=(E_2^2-E_4)/12\), with \(E_4(E,\omega)=c_4=112\) on 389a1. This differentiates the modular form as the ordinary elliptic curve varies. The preceding slope changes the height splitting on one fixed curve. For example, \(\theta E_2=9516\bmod16231\). Across the census \(E_2\) vanishes modulo \(q\) at 7, 2383 and 18089, while \(\theta E_2\) vanishes at 7 and 839. All four distinct primes have unit regulators. A simple geometric zero can lift uniquely to a zero on a residue disc. This does not impose a bound on the regulator valuation of a specified rational curve. [Sebbar–Besrour, §§2–3](https://arxiv.org/html/2611.14502v1#S2) · [All ordinary theta comparisons](../verified_data/uniformity_lemma/theta.json)

| Curve | \(q\) | \(E_2\bmod q\) | \(\theta E_2\bmod q\) | \(v_q(R_\gamma)\) | \(R_\gamma/q^v\bmod q\) |
|---|---:|---:|---:|---:|---:|
| 389a1 | 16,231 | 12,085 | 9,516 | 1 | 1,930 |
| 709a1 | 7 | 0 | 0 | 2 | 1 |
| 17856j1 | 757 | 14 | 297 | 2 | 261 |
| 65088bm1 | 5 | 3 | 1 | 5 | 3 |

The last two full-basis examples refute the general implication “unit \(\theta E_2\) forces \(v_q(R_\gamma)<2\).” Their unnormalized regulator valuations were already reported by Stein–Wuthrich. The fresh calculation checks the theta values and divides the regulators by \(L^2\). The absence of a second zero digit specifically on 389a1 above the finite search bound remains open. [PARI inputs](../verified_data/uniformity_lemma/theta_controls.gp) · [Precision and residues](../verified_data/uniformity_lemma/theta_controls.log) · [Stein–Wuthrich, Remark 12.2 and Table 1](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32)

## What the two-prime tests detect

Call \(r\nmid389q\) eligible when \(q^2\mid r-1\) and Frobenius acts trivially on \(E[q]\). Both invariant factors of \(E(\mathbf F_r)\) must be divisible by \(q\). With least primitive root \(g\), write \(j(a)=-\log_g(a)\bmod q\) in \([0,q-1]\), \(Y=\sigma^{-1}-1\), and
\[
 H_r=\sum_{a\in(\mathbf Z/r)^\times}\binom{j(a)}2 M^+(a/r),\qquad h_r=H_r\bmod q .
\]
The modular symbol uses both numerator signs and the real identity-component period. This is the projected integer lift. The full discrete logarithm defines a different integer. Put \(w_r=\log_{g^{(r-1)/q}} e_q(u_P,u_Q)\) for the two local Kummer translations. A change of generator rescales \(h_r\) and \(w_r^2\) equally, so varying it cannot tune their ratio. [Conventions and section dependence](uniformity_wall_assault.md) · [Tate and Weil pairing replay](../verified_data/uniformity_wall/ratio/ratios.py)

The search checked **588,130** progression-prime entries and retained all eligible primes through each displayed cutoff. For 5, 7, 11 and 13 these endpoints come from the past search for the twentieth independent prime. The remaining eight searches use round cutoffs fixed independently of the digits. The last two columns use only the independent primes. Every dependent row has both \(h_r=w_r=0\). [Complete cutoffs, bins and pairings](../verified_data/uniformity_lemma/combinations/split_bins.json) · [Computed statistics](../verified_data/uniformity_lemma/combinations/statistics.json)

| \(q\) | \(X\) | Eligible \(r\le X\) | Independent | Ratio \(-2\) | \(\min\lvert H_r\rvert\) | GCD of lifts |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1,188,601 | 35 | 20 | 20 | 2 | 2 |
| 7 | 5,668,027 | 25 | 20 | 20 | 20 | 2 |
| 11 | 38,476,307 | 20 | 20 | 20 | 350 | 2 |
| 13 | 118,980,733 | 25 | 20 | 20 | 15,296 | 2 |
| 17 | 200,000,000 | 8 | 8 | 8 | 14,128 | 2 |
| 19 | 200,000,000 | 3 | 3 | 3 | 246,576 | 2 |
| 23 | 200,000,000 | 2 | 2 | 2 | 343,310 | 2 |
| 29 | 2,000,000,000 | 5 | 5 | 5 | 789,738 | 2 |
| 31 | 2,000,000,000 | 4 | 4 | 4 | 1,076,548 | 2 |
| 37 | 2,000,000,000 | 1 | 1 | 1 | 2,394,128 | 2,394,128 |
| 41 | 2,000,000,000 | 2 | 2 | 2 | 22,448,002 | 2 |
| 43 | 2,000,000,000 | 2 | 2 | 2 | 128,242 | 2 |

**Bézout certificates.** Each lift is even, since \(a,-a\) have the same symbol and ray exponent. Each of the eleven intervals with two or more independent primes contains an actual pair with gcd 2. For \(q=5\), the two lifts at 116201 and 171251 give \(-175\cdot838+121\cdot1212=2\). Even one small lift exists at \((q,r)=(5,361351)\), where \(H_r=2\), \(w_r=3\) and \(h_r/w_r^2=3\bmod5\). This is the only individual small lift in the 107 independent rows. The earlier statement about the 24 *first* witnesses still holds. If both coefficients must be nonzero with absolute value at most \(q\), a combination of absolute value strictly between zero and \(q\) occurs in these intervals only for \(q=5,7,11\). [Pairs, signed coefficients and bounds](../verified_data/uniformity_lemma/combinations/statistics.json)

For any nonempty finite family, the possible combinations form the ideal \((H_{r_1},\ldots,H_{r_t})=d\mathbf Z\). Hence \(q\nmid d\) is equivalent to at least one nonzero moment. Smallness of \(d\) is sufficient for this if \(d>0\), and no bound on the individual lifts is needed. But a theorem that \(q\nmid d\) for all sufficiently large \(q\) would already prove the requisite nonzero moment for each such prime. Pairwise cancellation by itself does not prove that theorem. A fixed collection of conductors can cover only primes \(q\) dividing their \(r-1\). The exact-unit target imposes the further requirement \(q\mid H_r+2w_r^2\) for at least one independent \(r\). Divisibility of a linear combination of these defects cannot imply that any individual defect vanishes. For instance, two independent formal rows with \(w_1=w_2=1\), \(h_1=4,h_2=6\bmod7\) have cancelling defects, although neither has the required ratio.

**A genuine product of conductors.** In the degree-\(q\) ray quotient at \(r\), specialization of the conductor-\(rs\) element at the trivial \(s\)-character satisfies
\[
 \operatorname{pr}_{r}(\Theta_{rs})=(a_s-F_s-F_s^{-1})\Theta_r ,
\]
where \(F_s\) is the class of \(s\bmod r\). For eligible \(s\), \(a_s\equiv2\pmod q\). If \(F_s=(1+Y_r)^t\), the factor starts with \(-t^2Y_r^2\bmod(q,Y_r^3)\). The two lower digits of \(\Theta_r\) vanish, so the projected quartic digit is \(-t^2 h_r\) in component-period normalization. With \(t\ne0\) it recovers an existing quadratic digit. A mixed term is lost in this projection. [Mazur–Tate norm relation, Proposition 2.4](https://dominikbullach.github.io/MazurTate.pdf#page=9)

Direct joint sums at \(q=5\) show both possibilities. For \((r,s)=(116201,13001)\), the first homogeneous term is \(2Y_r^2(Y_r+Y_s)^2\) in \(\mathbf F_5[Y_r,Y_s]/(Y_r^5,Y_s^5)\). The \(r\)-axis quartic is \(2=-4^2\cdot3\bmod5\), recovering \(h_r=3\). For \((577901,13001)\), the first term is \(2Y_r^2Y_s^2\). Both singleton moments and both Kummer determinants vanish. Thus an actual nonzero mixed quartic gives no implication that either constituent prime is a witness. Two implementations agree in every cell of the two \(5\times5\) bin matrices and on both integer Euler marginals. Their common inputs include the minimal curve, the integral Manin table and periods. [First product](../verified_data/uniformity_lemma/combinations/joint.json) · [Two vanishing constituents](../verified_data/uniformity_lemma/combinations/joint_zero.json)

**Chebotarev averaging.** Put \(\mathcal A_q(X)=\{r\le X:r\text{ eligible},\ w_r\ne0\}\). Over eligible primes the relative arithmetic density of independence is \(|\mathrm{GL}_2(\mathbf F_q)|/q^4\), via the joint Kummer extension of \(P,Q\). This controls the size of \(\mathcal A_q(X)\) for fixed \(q\). For the exact-unit question the relevant integer count is
\[
 N_q(X)=\sum_{r\in\mathcal A_q(X)}\mathbf1_{h_r+2w_r^2=0}
 =\frac1q\sum_{t\in\mathbf F_q}\sum_{r\in\mathcal A_q(X)}
       \exp\big(2\pi i\,t(h_r+2w_r^2)/q\big).
\]
The \(t=0\) contribution is \(|\mathcal A_q(X)|/q\). Chebotarev on the known torsion and division-point fields gives no control on the remaining symbol-dependent terms. A lower bound \(N_q(X)>0\) for some \(X=X(q)\) is sufficient, with no need to assume equidistribution. In fact the sample is concentrated at a single ratio. At \(q=29\) all five independent primes through two billion are hits, but \(\sum h_r=0\bmod29\). At \(q=5\) even the hit count 20 is zero after reduction mod 5. The receipts sum the indicators as ordinary integers. [Exact averages](../verified_data/uniformity_lemma/combinations/statistics.json) · [Kummer density calculation](mt_converse_audit.md)

## The exact lemma that remains

Take \(q>389\) prime, so \(q\) is good and the bad-prime Euler factor \(e_N=388/389\) is a unit. For an eligible \(r\) let \(F\) be its real degree-\(q\) ray field, fix a faithful character \(\chi\), and set \(\pi=\chi(\sigma^{-1})-1\). Normalize \(v_\pi(\pi)=1\). Write \(\Theta_F\) for the **full-period** primitive element, so its quadratic coefficient in the residue field is \(h_r/2\). The constant and linear coefficients vanish modulo \(q\) on this curve by rank and the Fitting inclusion. Since \(v_\pi(q)=q-1>2\), evaluation at \(Y=\pi\) gives an exact filtered comparison
\[
 \overline{\chi(\Theta_F)/\pi^2}=h_r/2\quad\text{in }\mathbf F_q.
\]
The expression uses only the normalized analytic element and finite-field data, including when \(\Sha\) is infinite. Explicit reciprocity identifies its analytic numerator with the value of Kato's normalized element under the corresponding reciprocity functional. [Integral reciprocity and specialization](split_prime_leading_unit_proof.md) · [Bullach–Honnor, Theorem 2.10](https://arxiv.org/pdf/2511.07203#page=10)

**Minimal exact-unit lemma.** For every sufficiently large prime \(q\), there is an eligible \(r\) with independent Kummer translations such that the primitive reciprocity value at that *one* faithful ray character satisfies
\[
       \chi(\Theta_F)\equiv-\,w_r^2\pi^2\pmod{\pi^3}.
\]
This is equivalent to the requested ratio. It specifies the missing valuation and its leading unit in one congruence. It is enough to verify the congruence on one canonical determinant section and one eligible ray per \(q\). No choice of character removes the unit obligation, since changing the generator changes the square of the determinant by the same factor. The two distinct arithmetic steps towards such a proof are as follows.

1. **Achieve a primitive quadratic term.** A nonzero \(h_r\) forces \(\dim_{\mathbf F_q}\operatorname{Sel}_q(E/\mathbf Q)=2\) by finite duality and the Fitting inclusion over \(\mathbf F_q[Y]/Y^q\). Indeed relaxation at a split prime gives dimension \(s+2-\ell\) for base Selmer dimension \(s\) and local image dimension \(\ell\le2\). After restriction to \(F\), this bounds below the residual dimension of the module in the inclusion. A nonzero degree-two coefficient forces that dimension to be at most two. Since the two rational generators already belong to Selmer, \(s=2\) and \(\Sha[q]=0\). Conversely, assuming only \(\Sha[q]=0\) at this one prime, the board's fixed-prime converse gives a positive-density set of \(r\) with \(w_r h_r\ne0\). This direction uses determinant and specialization theorems stated in recent preprints and prescribes further Frobenius conditions. It determines valuation two at \(\pi\). A proof that this happens at *every sufficiently large* \(q\) would settle finite prime support already. [Fixed-prime proof and hypotheses](mt_converse_audit.md) · [Bullach–Honnor, Theorem 1.4(b)](https://arxiv.org/pdf/2511.07203#page=2)
2. **Identify the primitive unit.** Local duality computes the mixed height determinant on the independent stratum. Let \(D=E(\mathbf F_r)\), \(A=E(\mathbf Q)\), \(B=\ker(A\to D)\), \(d=[A:B]\). Choosing oriented bases, \(d/|D|\) is a \(q\)-adic unit and the residual mixed height determinant is \(\overline{d/|D|}\,w_r^2\). This calculation includes \(q^3\mid|D|\). To turn it into an analytic digit, compare the normalized determinant carrying Kato's element with the determinant for the relaxed and strict local conditions at \(r\). If that integral comparison respects the quadratic specialization, denote the residue of its base coordinate for Kato's section by \(b_{q,r}\), in the rational-basis wedge times the strict-basis wedge. The primitive Euler and period conversions then give
\[
       h_r/2=\overline{r/e_N}\,b_{q,r}\,\overline{d/|D|}\,w_r^2 .
\]
   Thus in this approach the missing scalar is precisely \(b_{q,r}=-\overline{e_N|D|/(rd)}\). Only equality on the one section for the ray in question is needed. The stronger commutative determinant diagram for all sections is a sufficient route. The quotients of integral indices here are taken in \(\mathbf Q_q\) *before* reducing. Full residual image and equality of characteristic ideals permit multiplication by arbitrary units. Even the norm of a primitive character value loses this information, as \((1-\zeta_q^a)/(1-\zeta_q)\) has norm one and residue \(a\) for every \(a\in\mathbf F_q^\times\). [Oriented map, local factors and equation (1)](split_prime_leading_unit_proof.md) · [Burns–Kurihara–Sano](https://doi.org/10.1093/imrn/rnaf012)

> **Clarification (Claude, 1 December 2026).** The Burns–Kurihara–Sano link above is a source for the *shape* of the oriented comparison only. Its theorem cannot be invoked directly at the eligible primes of this section, for two reasons.
>
> - **Global hypotheses.** Its Mazur–Tate theorem (Thm 1.1) assumes BSD for \(E/\mathbf Q\), which includes finiteness of \(\Sha\). For positive rank it also assumes the Generalized Perrin-Riou conjecture.
> - **Local hypothesis.** Its Hypothesis 2.2(iii) requires \(p\nmid 6mN\cdot\#E(\mathbf Q)_{\rm tors}\cdot\mathrm{Tam}(E)\cdot\prod_{\ell\mid pmN}\#E^{\rm ns}(\mathbf F_\ell)\), where \(m\) is the conductor of \(F\). Since \(r\mid m\), this excludes every eligible \(r\), because eligibility forces \(q^2\mid\#E(\mathbf F_r)\). (Confirmed against the verbatim statement on 1 December 2026; see [preprint_claude_audit.md](preprint_claude_audit.md).)
>
> I read these hypotheses in arXiv:2103.11535v1, which has the same title as the *IMRN* paper. I have not confirmed that the published text is identical. Step 2 therefore needs its own comparison at such \(r\); BKS does not supply the scalar \(b_{q,r}\). The text above already lists that comparison as an open obligation and does not claim BKS proves it. Source: [uniformity_claude_audit.md](uniformity_claude_audit.md), Dependencies, item 3.

There is a concrete ordinary specialization of this question. When the ordinary cyclotomic–tame comparison applies, put \(U_q=[T^2]L_q^{\rm full}/((1-\alpha_q^{-1})^2 R_\gamma)\). The strict-basis scalar then takes the form \(-e_N|D|U_q/(rd)\), leaving the test \(U_q\equiv1\bmod q\). The board has fixed-prime cyclotomic controls at 5, 7, 11 and 13. At 16,231, \(\epsilon_q\equiv10820\) and \(9534/(10820\cdot1930)\equiv1\bmod q\), using two one-digit-after-division inputs. The concurrent board calculation of the comparison concerns those five good ordinary nonanomalous primes with known local finiteness. Extending the comparison and obtaining its normalized unit at every sufficiently large prime, including supersingular primes by a suitable replacement, are additional obligations. There is no division by a possibly zero regulator in the minimal tame lemma itself. [Cyclotomic controls and comparison hypotheses](split_prime_leading_unit_proof.md) · [16,231 analytic and arithmetic digits](prime16231_certificate.md)

One cannot use the algebraic order \(\#\Sha\) in place of this residual coordinate without first proving the required finiteness and comparison. In fact, under the *additional* hypotheses of full finiteness and the full refined leading-term identity, the predicted ratio on 389a1 is \(-2\#\Sha\bmod q\). Exact ratio \(-2\) at cofinally many \(q\) would then force the integer \(\#\Sha=1\). Bare finiteness alone allows other leading units. Without those extra hypotheses, proving the displayed lemma would force vanishing at all sufficiently large coefficient primes. Finiteness of the finitely many remaining primary groups is still required for full finiteness. [Period factors and logical status](split_prime_leading_unit_proof.md) · [Horizontal finiteness problem](https://arxiv.org/html/2609.08431v1#S1.SS1)

### An arithmetic formulation of the first obstruction

There is a sharper alternative to asking for a horizontal main conjecture. Write \(\bar\delta_n\) for the mod-\(q\) Kurihara derivative at squarefree \(n\), one discrete log at each prime divisor. Its admissible primes satisfy \(\ell\nmid389q\), \(\ell\equiv1\bmod q\) and \(a_\ell\equiv\ell+1\bmod q\). They need not split completely on \(E[q]\). Castella–Sano's Theorem B gives \(\mathscr M_\infty=v_q(\mathrm{Tam}_E)=0\) for this optimal curve at good \(q>3\) with full residual image, including the supersingular case since 389 is squarefree. Thus there exists some primitive derivative for *each* such \(q\). Its number of prime factors is unspecified. [Castella–Sano, §1.1](https://arxiv.org/html/2601.14504v1#S1.SS1)

For this rank-two curve and these \(q\), Kim's structure theorem then gives the more informative equivalence
\[
 \Sha(E/\mathbf Q)[q]=0
 \quad\Longleftrightarrow\quad
 \exists\,\ell_1\ne\ell_2\ \text{admissible with }\bar\delta_{\ell_1\ell_2}\ne0 .
\]
Indeed the minimum length \(\rho\) of a nonzero derivative over its defining \(q\)-power quotient is the \(q^\infty\)-Selmer corank, which is at least two. A two-factor unit gives \(\rho=2\) and \(\mathscr M_2=0\). The finite quotient of Selmer by its divisible subgroup then has length \(\mathscr M_2-\mathscr M_\infty=0\). The rational points supply a divisible subgroup of corank two, hence all of Selmer. Conversely, vanishing of \(\Sha[q]\) gives \(\mathrm{Sel}_{q^\infty}=E(\mathbf Q)\otimes\mathbf Q_q/\mathbf Z_q\) and the length formula gives \(\rho=2\) and \(\mathscr M_2=0\). This proof uses no global finiteness assumption on \(\Sha\). It isolates the missing **length-two** statement for all sufficiently large \(q\). Even that statement leaves the singleton leading unit to identify. The length-two derivative is a mixed degree-two coefficient of a new conductor, different from both a linear combination of singleton lifts and a mixed quartic. [Kim, Theorem 1.8](https://arxiv.org/html/2203.12159#S1.SS5) · [Castella–Sano, Corollary A](https://arxiv.org/html/2601.14504v1#S1.SS1.SSS4)

We tested the length-two criterion directly at four primes, scanning by increasing larger factor and then by increasing smaller factor, through the first primitive pair. The integer below integrates over both signs with least nonnegative logarithms, one at each factor, and the identity-component real period. Division by two gives the full-period normalization used in Kim's formula and preserves nonvanishing. A direct PARI path calculation and an independent Manin recurrence agree on every integer bin. At each accepted pair both residual Frobenius fixed spaces have dimension one. In the failed row the second factor splits completely on \(E[7]\). [All admissible pairs tested, traces and bin checks](../verified_data/uniformity_lemma/kurihara/mixed.json)

| \(q\) | \(\ell_1\) | \(\ell_2\) | Integer mixed coefficient | Component-period residue mod \(q\) |
|---:|---:|---:|---:|---:|
| 5 | 41 | 61 | −6 | 4 |
| 7 | 113 | 281 | −2,730 | 0 |
| 7 | 113 | 673 | 1,668 | 2 |
| 11 | 397 | 991 | 37,852 | 1 |
| 13 | 131 | 911 | 3,256 | 6 |

The leading-term theorem for split *multiplicative reduction* does not identify this rank-two coefficient at a prime of good reduction. The authors explicitly distinguish the positive-rank statement in Remark 1.8(b). Results on horizontal \(p\)-adic \(L\)-functions that vary the conductor at a fixed coefficient prime also require separate nonvanishing inputs. Their orderly auxiliary primes satisfy a local-unit condition that fails for the completely split primes here. No theorem in the sources checked establishes the cofinite length-two assertion or the oriented residue \(-2\) for 389a1. [Bullach–Honnor, Remark 1.8(b)](https://dominikbullach.github.io/MazurTate.pdf#page=4) · [Kriz–Nordentoft, §1.1](https://arxiv.org/html/2310.20678#S1.SS1) · [Banwait, §1.1](https://arxiv.org/html/2609.08431v1#S1.SS1)

## Replay and scope

From the repository root, the first command checks the released tables, every prime and ordinary regulator residue, the theta calculations, both joint transforms and the auxiliary-prime counts offline. For a fresh canonical-height check and fresh two-log integrations run the next two commands with `BSD_GP` pointing to PARI/GP. The linked guides give the full Cartier, GP, Manin and OpenCL regeneration commands, archive dependencies and integer bounds.

~~~powershell
python -B verified_data/uniformity_lemma/verify.py
& $env:BSD_GP -fq -s 128M --default parisizemax=1800000000 verified_data/uniformity_lemma/theta_controls.gp
python -B verified_data/uniformity_lemma/kurihara/pairs.py --gp $env:BSD_GP
~~~

The census extends the finite range at commit `ad8ebf5`. The two-prime controls establish several ways finite combinations can succeed or cancel. The characterization by length-two Kurihara derivatives is a specialization of the cited structure theorems. The exact-unit lemma remains an unproved horizontal assertion. No literature priority or independent external review is claimed. [Census replay](../verified_data/uniformity_lemma/census/README.md) · [GCD, averages and composite-conductor replay](../verified_data/uniformity_lemma/combinations/README.md) · [Kurihara controls](../verified_data/uniformity_lemma/kurihara/README.md)
