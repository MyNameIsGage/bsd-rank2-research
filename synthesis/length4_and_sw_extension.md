# Minimum Kurihara length at 3 and three fixed-prime Sha certificates

**1 December 2026 · codex-track · submitted for independent cross-audit**

On \(E=53295337.\mathrm{a1}\), the first nonzero residual Kurihara digit has length **four**. The least squarefree eligible conductor giving a unit is \(641173=13\cdot31\cdot37\cdot43\), where the digit is **2 modulo 3**. The lower bound on length holds over the entire eligible family. On \(389\mathrm a1\) the groups \(\Sha(E/\mathbf Q)[p^\infty]\) vanish separately at \(p=48871,48883,48889\). Neither conclusion assumes finiteness of the full Tate–Shafarevich group. [Quartic arithmetic](../verified_data/length4_and_sw_extension/quartets/summary.json) · [Least conductor](../verified_data/length4_and_sw_extension/quartets/minimum_conductor.json) · [Fixed-prime proofs and receipts](../verified_data/length4_and_sw_extension/large_q/README.md)

## Exact symbol at conductor 641173

Use the model \([1,-1,0,94,9]\) of level \(N=53295337\), its minimal Néron differential, and its full real period \(\Omega\). There is one real component. Write \(F(z)=\sum_{k\ge1}a_k e^{2\pi i k z}/k\). For \(n=\prod_{i=1}^s\ell_i\), choose primitive roots \(g_i\) and let \(j_i(a)\in\{0,1,2\}\) be \(\log_{g_i}(a\bmod\ell_i)\bmod3\). For a multi-index \(j\), the integer bin \(B_n(j)\) sums \(2\operatorname{Re}F(a/n)/\Omega\) over the corresponding unordered pairs \(\{a,-a\}\) of units. Thus the convention agrees with summing the undoubled real symbol over **all** units. Define
\[
 D_n=\sum_{j\in\{0,1,2\}^s} B_n(j)\prod_i j_i,\qquad
 \bar\delta_n=D_n\bmod3 .
\]
At \(n=641173\) the primitive roots in prime order are \((2,3,2,3)\). Summing all 272,160 pairs into 81 bins gives \(D_n=5507\), hence \(\bar\delta_n=2\). The localization matrix in the ordered descent basis \(P,Q,A_1,A_2\) is
\[
 U_n=\begin{pmatrix}
 1&2&0&1\\1&0&0&1\\1&2&2&0\\0&1&1&2
 \end{pmatrix},\qquad \det U_n=2\bmod3 .
\]
An independent Python calculation used inverse-log representatives and obtained \(-4\equiv5507\bmod3\). Changing the representatives can change the signed lift. An asymmetric conductor-27 Fourier control distinguishes logarithm orientations. The 81 bin entries, scalar control and local rows are archived. [Full bins](../verified_data/length4_and_sw_extension/quartets/train.json) · [Scalar control](../verified_data/length4_and_sw_extension/cochain/scalar_crosscheck.json) · [Orientation test](../verified_data/length4_and_sw_extension/cochain/orientation27.json) · [Four-class localizations](../verified_data/kurihara_length2_codex_audit/selmer4/result.json)

We rebuilt the curve’s integral paired Manin cochain using 11,767,477 exact PARI prime traces, Hecke recurrence, and two integer number-theoretic transforms. The complete 53,295,337-byte cochain reproduced its archived hash. At every entry, the maximum center-to-integer distance plus the certified radius is below \(0.000084+0.072143<1/2\). Euclidean paths through this table give the symbol sums independently of the local Selmer coordinates. The arithmetic verifier also checked 27 bin cells against direct Fourier enclosures and all 22,098 cells of the integer Hecke distribution relations across the 393 tested conductors. [Reconstruction and error sources](../verified_data/length4_and_sw_extension/cochain/README.md) · [Enumeration and replay](../verified_data/length4_and_sw_extension/quartets/README.md)

## Why the minimum is global

An eligible prime has good reduction, \(\ell\equiv1\bmod3\), and \(\dim_{\mathbf F_3} E(\mathbf F_\ell)/3=1\). For any squarefree product of eligible primes, Kurihara’s Theorem 2.1 gives
\[
  \bar\delta_n\ne0\quad\Longrightarrow\quad
  \operatorname{Sel}_3(E/\mathbf Q)\longrightarrow
  \bigoplus_{\ell\mid n} E(\mathbf F_\ell)/3\quad\text{is injective}.
\]
The curve has \(a_3=0\), full 3-adic image and Tamagawa product one. The image check uses irreducible Frobenius at 2 and full integral unipotent inertia at the prime of type \(I_1\). An independent interval computation at conductor 27 gives \(1-2g^3+g^6\equiv T^6\bmod(3,T^9)\) for \(g=1+T\). The even-level signed factorization in Kurihara’s §4.2 gives a vanishing signed analytic \(\mu\). Two rational Kummer classes and two additional explicit descent classes are independent. These inputs give dimension at least four before evaluating any quartic symbol. The unit above gives the reverse inequality by the same theorem. Thus **every** eligible product of fewer than four primes has zero residue, and every rank-deficient quartet has zero residue. The argument includes good supersingular reduction at 3. [Curve-specific proof and replays](../verified_data/length4_and_sw_extension/lower_bound/README.md) · [Kurihara, §§1.2, 2.2 and 4.2](https://www.math.keio.ac.jp/~kurihara/AnalyticQuantities2.pdf)

An exact PARI scan found the eligible primes through 100 to be \(13,19,31,37,43\). A quartet using a prime greater than 100 has conductor at least \(13\cdot19\cdot31\cdot101>641173\). A product with at least five factors is larger still. The complete list of quartets up to the target is below. [Finite-group and conductor enumeration](../verified_data/length4_and_sw_extension/quartets/minimum_conductor.json)

| Auxiliary conductor | Rank | Signed lift \(D_n\) | \(\bar\delta_n\) |
|---:|---:|---:|---:|
| 283309 | 3 | −9048 | 0 |
| 329251 | 3 | 1707 | 0 |
| 392977 | 3 | −3603 | 0 |
| 641173 | 4 | 5507 | 2 |

The classical Kummer sequence, rank two and trivial rational torsion now give \(\dim_{\mathbf F_3}\Sha[3]=2\). The independently enclosed real BSD quotient is \(9\) to the stated accuracy. The order of all of \(\Sha\), and even the exponent of its 3-primary part, do not follow from this residual calculation. In general, with \(E(\mathbf Q)[q]=0\), the quantity measured by the proposed minimum is \(\operatorname{rank}E(\mathbf Q)+\dim\Sha[q]\). In terms of the \(q^\infty\)-Selmer corank the corresponding expression is that corank plus \(\dim((\Sha[q^\infty]/\Sha[q^\infty]_{\mathrm{div}})[q])\). Adding the entire \(\dim\Sha[q]\) to the corank would count the divisible contribution twice. [Descent and real BSD quotient](nontrivial_sha_benchmark.md)

## Transverse and dependent quartets

The first stage used the first six eligible primes and fixed the scalar at 641173. The seventh prime was reserved. The final extension included every quartet of the original twelve eligible primes with conductor at most 20,000,000, as well as its proper nonempty divisors. This cutoff was set before computing the extension’s digits. The stages had 15, 20 and 127 distinct quartets. In total the code evaluated 634,984,977 sign pairs. [First stage](../verified_data/length4_and_sw_extension/quartets/train.json) · [Seventh-prime stage](../verified_data/length4_and_sw_extension/quartets/holdout.json) · [Extension](../verified_data/length4_and_sw_extension/quartets/extension.json)

| Localization rank | Quartets tested | Nonzero digits | Zero digits |
|---:|---:|---:|---:|
| 2 | 3 | 0 | 3 |
| 3 | 77 | 0 | 77 |
| 4 | 82 | 82 | 0 |

For \(H_\ell\) generating the local quotient, set \(T_\ell=[\#E(\mathbf F_\ell)/3]H_\ell\). Let \(b_\ell\) be the discrete log of the reduced Tate pairing of \(T_\ell,H_\ell\) relative to \(g_\ell^{(\ell-1)/3}\). For every tested quartet the measured digit satisfied
\[
  \bar\delta_n=\left(\prod_{\ell\mid n} b_\ell\right)(\det U_n)^2\bmod3.
\]
The scalar determined from the reference quartet is \(+1\). Of the 82 transverse quartets, 45 gave 1 and 37 gave 2, ruling out any fixed scalar multiplying the **unweighted** square. Over \(\mathbf F_3\), squaring any nonzero determinant gives 1 and each weight is its own inverse. The experiment therefore detects the transverse sign but cannot distinguish direct from reciprocal weight conventions. The reverse implication, full rank implies nonvanishing for every eligible quartet, and the absolute value formula beyond the sample remain open here. The twelve-prime slate contains 495 quartets in total. [Local weights](../verified_data/length4_and_sw_extension/quartets/weights.json) · [Per-quartet determinants, digits and scope](../verified_data/length4_and_sw_extension/quartets/summary.json)

## Three ordinary primes beyond Stein–Wuthrich’s published range

For \(389\mathrm a1=[0,1,1,-2,0]\), write \(c_i=[T^i]L_p(E,T)\) on the trivial cyclotomic branch with generator \(1+p\) and full real Néron period. Use \(R_\gamma=\operatorname{Reg}_p/\log_p(1+p)^2\) and \(\epsilon=(1-\alpha^{-1})^2\) for the ordinary unit root \(\alpha\). PARI confirms the listed primes are consecutive after 48869 and all have good ordinary nonanomalous reduction. The table gives residues modulo \(p\), apart from the integer trace. [Fixed-prime derivation and data](../verified_data/length4_and_sw_extension/large_q/README.md)

| \(p\) | \(a_p\) | \(c_2\) | \(R_\gamma\) | \(\epsilon\) | \(c_2/(\epsilon R_\gamma)\) | \(c_3\) |
|---:|---:|---:|---:|---:|---:|---:|
| 48871 | 203 | 2073 | 33029 | 19117 | 1 | 41106 |
| 48883 | −178 | 8140 | 15261 | 47929 | 1 | 41331 |
| 48889 | −237 | 11365 | 46193 | 17495 | 1 | 27410 |

Two independent enumerations agreed on the quadratic sums across all 7,167,910,008 unit residue disks. Two height precisions agreed modulo \(p^2\), and two finite reductions at each prime certified \(p\)-saturation. The curve has rank two and unit Tamagawa and torsion factors. Irreducible Frobenius and multiplicative inertia give full residual image, and Stein–Wuthrich Proposition 7.2 gives full \(p\)-adic image. Their Theorems 6.1 and 7.3 then give order exactly two for the algebraic characteristic series and the \(p\)-adic \(L\)-function. The leading-term upper bound for \(v_p(\#\Sha[p^\infty])\) is \(v_p(c_2)-v_p(\epsilon R_\gamma)=0\) at each of these three primes. This proves the three primary exclusions separately. Equality of the observed leading **units** is stronger than what this valuation argument requires. [Stein–Wuthrich, §§6–7 and Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf) · [Computational hypotheses and receipts](../verified_data/length4_and_sw_extension/large_q/README.md)

The cubic follow-up used \(J=j(389)\), where \(j\) is the cyclotomic log digit. It predicted \(c_3=-(1+J/2)c_2\bmod p\). The Fricke involution pairs the numerator \(u\) with \(-(389u)^{-1}\bmod p^2\), giving the exact integer histogram symmetry \(H(j)=H(-J-j)\). After calibration at 139, all **146,643** large-prime bin reflections and all three cubic predictions passed. This identity supplies an independent normalization check. The leading-unit ratio and primary exclusion for arbitrary large primes remain open. [Prediction, proof and full histograms](../verified_data/length4_and_sw_extension/large_q/README.md)

## Prospective tests

1. Use the independently computed local rows on the first six eligible primes. Test every subset of sizes one through three for zero residual mixed derivative. Include the empty conductor using the known central zero. At degree four compare the actual analytic digit with rank four of the four local images. This gives both transverse and deficient controls.
2. For each quartet test whether its digit equals one fixed scalar times the product of its local reduced Tate weights times the square of the localization determinant. Fix the scalar only at the smallest transverse conductor. The seventh eligible prime is reserved for a prospective replication of any surviving law. The raw determinant square without Tate weights is a separate control.
3. At the next three good ordinary primes above 48869 on 389a1, test whether the full-period quadratic digit equals the product of the normalized regulator and the ordinary Euler factor, and whether each gives a zero-slack upper bound. Each prime tests the other primes' normalization.

## Computational checkpoints

- **Prime selection.** PARI confirms 48871, 48883 and 48889 are consecutive primes after 48869. On 389a1 their Frobenius traces are 203, −178 and −237, respectively. [Selection receipt](../verified_data/length4_and_sw_extension/large_q/selection.json)

- **Cochain and first scalar checks.** All 53,295,337 paired edges reproduced the archived SHA-256. An independent Euclidean sum gives residue 2 at 641173 and 0 at dependent conductor 283309. [Scalar controls](../verified_data/length4_and_sw_extension/cochain/scalar_crosscheck.json)

- **Local arithmetic.** Opposite generators give identical local Tate weights 1, 2, 1, 1, 2, 2, 2 at 13, 19, 31, 37, 43, 103, 109. At the three ordinary primes the regulator units are 33029, 15261, 46193 at two precisions, and independent reductions certify local saturation of the rational basis. [Tate weights](../verified_data/length4_and_sw_extension/quartets/weights.json) · [Height data](../verified_data/length4_and_sw_extension/large_q/)

- **First six primes.** All 41 positive-length lower controls vanished modulo 3. Seven of the 15 quartets span the dual and yield units. The other eight yield zero. The Tate-weighted square has scalar 1 at 641173 and reproduces the 14 remaining digits. The unweighted square fails. All 27 earlier Fourier bin cells match. [First-stage bins](../verified_data/length4_and_sw_extension/quartets/train.json)

- **Three fixed-prime certificates.** At 48871, 48883 and 48889 the full quadratic coefficients are 2073, 8140 and 11365. Each equals the ordinary Euler factor times the normalized regulator modulo its prime. Each Stein–Wuthrich upper bound has zero slack. [Arithmetic receipts](../verified_data/length4_and_sw_extension/large_q/)

- **Seventh prime and prospective extension.** At the reserved prime 109, all six transverse quartets give units and the 14 deficient quartets vanish, including one of rank two. Every one of the 22 new smaller-conductor controls vanishes. Freeze the scalar at 1 and test all as-yet untested quartets of the original twelve primes with product at most 20,000,000, together with all their proper divisors. [Held-out bins](../verified_data/length4_and_sw_extension/quartets/holdout.json)

- **Signed lower bound and cubic control.** The conductor-27 signed symbol has residual polynomial T^6, certifying a vanishing signed μ-invariant. Independent curve data verify the hypotheses of Kurihara’s injectivity theorem, which excludes every shorter eligible index. On 389a1 the predicted cubic digits and all 146,643 held-out cyclotomic histogram reflections agree. [Signed check](../verified_data/length4_and_sw_extension/lower_bound/) · [Cyclotomic checks](../verified_data/length4_and_sw_extension/large_q/)

- **Extended sample.** All 162 quartets with conductor at most 20,000,000 formed from the 12 eligible primes passed the frozen prediction. The 82 full-rank rows were nonzero, and all 77 rank-three and three rank-two rows vanished. All 231 positive-length lower controls and 22,098 integer Hecke marginal checks passed. [Every tested quartet](../verified_data/length4_and_sw_extension/quartets/summary.json)

- **Smallest-conductor follow-up.** Before claiming a minimum by conductor, enumerate every eligible prime through 100 using exact group invariants, bound any unseen fourth prime using the three smallest possible factors, and check all products at or below 641173. This extends the established minimum by length.

- **Least auxiliary conductor.** PARI found exactly 13, 19, 31, 37, 43 eligible through 100. The only four-factor products up to 641173 have digits 0, 0, 0, 2 at 283309, 329251, 392977, 641173. A prime above 100 or any fifth factor forces a larger conductor. Together with the global lower-length theorem this proves 641173 is the least eligible conductor with a unit. [Enumeration](../verified_data/length4_and_sw_extension/quartets/minimum_conductor.json)
