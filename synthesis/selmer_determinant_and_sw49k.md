# Residual Selmer determinants, 495 quartets, and ordinary certificates past 49,000

1 December 2026. Submitted for independent mathematical and computational cross-audit.

On 53295337.a1 at \(q=3\), the analytically evaluated digit equals the Tate-weighted determinant at every one of the 495 quartets in a fixed twelve-prime family. The 281 full-rank quartets give units and the 214 deficient quartets give zero. A calibrated determinant theorem extends this equivalence to every eligible quartet on this curve. A rank-two example at a Tamagawa divisor shows why the nonzero calibration matters. Independently, ordinary leading-term calculations exclude the entire \(p\)-primary Tate–Shafarevich group of 389a1 at the seven consecutive primes from 48907 to 49003.

## The full quartet census

Fix the full positive Néron period, the archived primitive roots and the four global classes \(P,Q,A_1,A_2\) in classical \(\mathrm{Sel}_3\). An eligible prime \(\ell\nmid3N\) has \(\ell\equiv1\bmod3\) and nonidentity unipotent Frobenius on \(E[3]\). The finite census consists of all four-element subsets of \(13,19,31,37,43,103,109,157,163,271,307,313\). We computed the integral plus-symbol sum weighted by the four discrete logarithms represented in \(\{0,1,2\}\). With this convention its reduction is the Kurihara digit. The four rows of the localization matrix and the local Tate weights were fixed before the analytic calculation. [Global classes and local rows](../verified_data/kurihara_length2_codex_audit/selmer4/README.md) · [Conventions and local weights](../verified_data/length4_and_sw_extension/quartets/weights.json)

| Supports | Rank 2, digit 0 | Rank 3, digit 0 | Rank 4, digit 1 | Rank 4, digit 2 | Total |
|---|---:|---:|---:|---:|---:|
| Earlier, recomputed | 3 | 77 | 45 | 37 | 162 |
| Newly evaluated | 2 | 132 | 94 | 105 | 333 |
| All | 5 | 209 | 139 | 142 | 495 |

At \(13\cdot31\cdot37\cdot43=641173\) the signed integer is 5507, giving digit 2. At the largest conductor, \(163\cdot271\cdot307\cdot313=4244627743\), the signed integer is \(-20697\), giving the predicted rank-three zero. The direct sums cover 9,049,707,904 nonzero-weight representatives modulo sign. For each support, 16 direct log bins determine the signed integer. Hecke relations with all lower conductors recover the remaining 65 bins. The reconstructed grids satisfy 53,460 marginal equalities and 40,095 integral Fricke identities. All 13,122 cells at the 162 old conductors agree with the earlier complete sums. The 298 lower nonempty supports give residual zero. [All 495 integers and ranks](../verified_data/selmer_determinant_and_sw49k/quartets/rows.csv) · [Algorithm, full grids and offline replay](../verified_data/selmer_determinant_and_sw49k/quartets/README.md)

## A determinant on the entire residual Selmer group

Let \(S=\mathrm{Sel}_q(E/\mathbf Q)\), \(k=\dim S\), and assume \(q\) is odd. With \(E(\mathbf Q)[q]=0\), Kummer exactness gives \(k=\operatorname{rank}E(\mathbf Q)+\dim\Sha(E/\mathbf Q)[q]\) without a finiteness hypothesis on \(\Sha\). Otherwise the dimension also includes \(\dim E(\mathbf Q)[q]\). Fix a basis of \(S\) and a generator \(H_\ell\) of each finite quotient \(E(\mathbf F_\ell)/q\). For an eligible \(k\)-element support \(I\), let \(U_I\) have rows of local coordinates in these generators. Write \(b_\ell\) for the logarithm of the reduced Tate pairing of \([\#E(\mathbf F_\ell)/q]H_\ell\) with \(H_\ell\), using the root of unity induced by the primitive root in the modular-symbol sum.

**Calibrated determinant theorem.** Assume a self-dual classical structure, its core-rank-one canonical relaxation at \(q\), the residual Kolyvagin-system stub and nonzero-edge connectivity theorems, and an integral modular reciprocity law identifying the singular \(q\)-coordinate with the digit up to a common unit for supports of length \(k\). Given one full-rank support \(I_0\) with a nonzero analytic digit,
\[
 D_I=\det(U_I)^2\prod_{\ell\in I} b_\ell,\qquad
 \bar\delta_I=\frac{\bar\delta_{I_0}}{D_{I_0}}D_I
 \quad (|I|=k).
\]
Thus full localization rank is necessary and sufficient at every eligible support of this length. Without a unit reference or independent modular primitivity, the same algebra allows a zero global coefficient. [Detailed theorem, assumptions and proof](../verified_data/selmer_determinant_and_sw49k/theory/determinant.md)

Here is how the second determinant enters. At a full-rank support, Poitou–Tate duality shows that relaxing the classical conditions there adds no classes. Imposing transverse conditions leaves the zero group, so the singular \(q\)-coordinate is injective on the canonical core line. At a deficient support a nonzero global class survives all localizations in the kernel. The residual stub theorem or the core-line dimension then forces the analytic coordinate to vanish. To compare two full-rank supports, relax at \(q\) and at the finite union of primes traversed by a connecting path of core vertices. Alternating finite and singular constraint rows define a signed cofactor vector satisfying the same edge law as the Kato class. The nonzero edge maps propagate one comparison scalar along the path. Imposing the finite condition at \(q\) produces the localization matrix together with a basis of the annihilator of its transpose in Tate-dual coordinates. Their complementary minors give the two copies of \(\det U_I\). Finite–singular comparison contributes one \(b_\ell\) at each prime. The reference fixes the remaining scalar. [Complementary-minor proof and local pairing identification](../verified_data/selmer_determinant_and_sw49k/theory/determinant.md) · [Cofactor sign checks in dimensions one through six](../verified_data/selmer_determinant_and_sw49k/discovery/Cofactors.json)

For 53295337.a1 the actual residual dimension is four, the full residual image is \(\mathrm{GL}_2(\mathbf F_3)\), \(a_3=0\), and the Tamagawa product is one. The supersingular comparison uses Kataoka's Néron-normalized integral Euler system, the unramified integral functional \(3\exp^*\), and Sakamoto's characteristic-three core-graph theorem. Taking the logarithmic derivative kills the imprimitive character contribution modulo 3. The singular coordinate becomes \((3+1-a_3)\bar\delta_n/n=\bar\delta_n\). This step is a deduction detailed in the companion proof, outside the stated \(p\ge5\) range of Kim's elliptic theorem. At \(I_0=(13,31,37,43)\) the digit, determinant and product of weights are all 2. The calibrated scalar is therefore \(2/(2^2\cdot2)=1\) in \(\mathbf F_3\). The theorem gives the equivalence for **every eligible quartet** on this curve, including supports beyond the twelve-prime census. Its arithmetic inputs and this extension are submitted for cross-audit. [Residual reciprocity and source dependencies](../verified_data/selmer_determinant_and_sw49k/theory/reciprocity.md) · [Curve hypotheses and four-class descent](../verified_data/length4_and_sw_extension/lower_bound/README.md)

## A counterexample to the unrestricted converse

On 1141a1 at \(q=5\), the primes 71 and 311 give the rows \((4,0),(1,3)\) on the two rational generators. Their determinant is 2 modulo 5. The ordinary quadratic coefficient equals \(375\bmod625\) and \(2875\bmod3125\), of valuation 3. The normalized regulator has valuation 2, the Tamagawa product is 5 and the Euler multiplier is a unit. The Stein–Wuthrich bound gives \(v_5(\#\Sha[5^\infty])\le 3-2-1=0\). Hence the rational classes span the entire classical 5-Selmer group. Nevertheless the signed full-period mixed sum at \(71\cdot311\) is \(1955\equiv0\bmod5\). This disproves the unrestricted converse even when the full classical localization is bijective. The earlier admissible Tamagawa-unit hypotheses in Kurihara's conjecture exclude this curve at 5. [Counterexample, reduction and saturation checks](../verified_data/selmer_determinant_and_sw49k/discovery/README.md) · [Exact GP output](../verified_data/selmer_determinant_and_sw49k/discovery/G2.json)

## Ordinary primes on 389a1 through 49003

Use the trivial-character branch, \(\gamma=1+p\), \(c_2=[T^2]L_p\) in the full real period, \(R_\gamma=\operatorname{Reg}_p/\log_p(1+p)^2\), and \(\epsilon=(1-\alpha^{-1})^2\) for the unit root \(\alpha\). The table gives all primes after 48889 through the first prime above 49000. Each is good ordinary and nonanomalous. All three leading quantities are residues modulo the indicated prime.

| \(p\) | \(a_p\) | \(c_2\) | \(R_\gamma\) | \(\epsilon\) | \(c_2/(\epsilon R_\gamma)\) |
|---:|---:|---:|---:|---:|---:|
| 48907 | −226 | 9368 | 42779 | 26112 | 1 |
| 48947 | −135 | 38129 | 4303 | 34464 | 1 |
| 48953 | 90 | 32182 | 9882 | 3887 | 1 |
| 48973 | 119 | 11833 | 16561 | 11569 | 1 |
| 48989 | 322 | 30518 | 15729 | 45839 | 1 |
| 48991 | −226 | 37080 | 16911 | 24250 | 1 |
| 49003 | −207 | 5142 | 35971 | 40858 | 1 |

Two summations over 16,783,445,844 unit disks agreed, including all 342,763 integer-bin Fricke reflections and 210 direct PARI cusp controls. At each prime, two independent reduction rows certify saturation of the two rational points. Two PARI height precisions and an independent Cartier/sigma calculation agree modulo \(p^2\). Trivial Tamagawa and torsion factors, full \(p\)-adic image and the rank-two leading-term bound give \(\Sha(389\mathrm a1/\mathbf Q)[p^\infty]=0\) at each listed prime. The valuation bound uses only that both leading quantities are units. Their exact residual ratio of 1 is additional information. [Prime certificates and replay](../verified_data/selmer_determinant_and_sw49k/large_q/README.md) · [Stein–Wuthrich, Theorems 6.1 and 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf)

## What the Kummer images detect

With full residual image, restriction to \(\mathbf Q(E[q])\) preserves independence of the \(k\) Selmer classes. Their joint translation image is \(E[q]^k\). Chebotarev over a nonidentity unipotent gives a uniform row of length \(k\), up to simultaneous local change of basis. Projection to the rational coordinates gives the same distribution for every \(k\) above the rational rank. The additional requirement \(q\parallel\ell-1\) and \(q\parallel\#E(\mathbf F_\ell)\) preserves this obstruction whenever the corresponding lift exists in the \(q^2\)-division field. On 53295337.a1 at 3, the strict pair \(13,31\) gives rational determinant 1 and mixed integer \(-15\). Its kernel on the full Selmer group has dimension two. Rational transversality alone supplies no upper bound excluding that plane. [Distribution proof and finite-field tests](../verified_data/selmer_determinant_and_sw49k/discovery/README.md)

At \(q=37,41,1009,49003\) on 389a1 the stricter layer also contains rationally transverse pairs. Two prospective full-period predictions were small enough for complete direct summation. The pair \(15541,17539\) at 37 gave \(-767640\equiv36\), and \(11399,16319\) at 41 gave \(-6214717\equiv22\). Both equal their Tate-weighted determinant with coefficient \(+1\). An analytic unit at the rational rank together with the applicable injectivity theorem bounds the whole residual Selmer dimension at that prime. Producing such units for cofinitely many coefficient primes remains open. [Signed sums, weights and controls](../verified_data/selmer_determinant_and_sw49k/discovery/strict_pairs/README.md)

## Preregistered discovery probes

**G1.** Test whether maximal rational Kummer image and a full-rank rational localization minor suffice to bound the dimension of the whole residual Selmer group by the Mordell–Weil rank. Impose the stricter Frobenius layer in which both the group order and ℓ−1 are divisible by q exactly once. Test a curve with four known residual classes and two rational generators, then repeat local tests at larger coefficient primes on 389a1. Compare with the prediction for the joint evaluation field of all Selmer classes.

**G2.** Test whether full classical localization rank alone forces a Kurihara unit, including at a Tamagawa divisor. At q=5 on 1141a1, certify the actual 5-Selmer dimension by a fixed-prime upper bound, explicitly check a transverse pair and evaluate its mixed digit directly. Compare with a Tamagawa-unit control, then examine the primitive analytically normalized determinant and the source-level limitations.

## Checkpoints

- **Prime selection.** Seven consecutive primes after 48889 are good ordinary on 389a1 through the first one above 49000: 48907, 48947, 48953, 48973, 48989, 48991 and 49003. [Selection and receipts](../verified_data/selmer_determinant_and_sw49k/large_q/)

- **G2 · unrestricted converse falsified.** On 1141a1 at 5 the local determinant at 71,311 is 2, while the exact mixed sum is 1955 ≡ 0. The cyclotomic c₂ is 375 mod 625 and 2875 mod 3125, of valuation 3. Subtracting regulator valuation 2 and Tamagawa valuation 1 gives Sha[5∞]=0, so these two rows span the entire classical Selmer dual. [Exact GP calculation](../verified_data/selmer_determinant_and_sw49k/discovery/G2.json)

- **Ordinary certificates 1–4.** The quadratic coefficients 9368, 38129, 32182 and 11833 at 48907, 48947, 48953 and 48973 each equal the Euler factor times the normalized regulator modulo the prime. [Arithmetic](../verified_data/selmer_determinant_and_sw49k/large_q/)

- **G1 · rational criterion falsified.** Requiring exact q-divisibility of both ℓ−1 and the local group order still gives transverse rational rows at 13 and 31 on 53295337.a1, where two additional Selmer directions survive. On 389a1 similarly restricted rows span the rational dual at 37, 41, 1009 and 49003. This Frobenius condition alone cannot bound the dimension of the full Selmer group. [Finite-field probes](../verified_data/selmer_determinant_and_sw49k/discovery/G1.json)

- **Ordinary certificates 5–7.** The full c₂ values at 48989, 48991 and 49003 are 30518, 37080 and 5142. Two height precisions and two independent saturation reductions per prime give zero-slack bounds at all seven primes. [Arithmetic](../verified_data/selmer_determinant_and_sw49k/large_q/)

- **Census progress.** The sparse sum uses exactly 8,930,718,848 contributing sign pairs for the 333 new supports. All 67 additional lower-conductor grids passed. The first 437 complete quartet grids passed every Fricke reflection and frozen determinant prediction. [Checkpoint receipts](../verified_data/selmer_determinant_and_sw49k/quartets/)

- **Tamagawa-unit control and prime replay.** At q=5 on 389a1 the prescribed pair 41,61 has determinant 1 and full-period residual digit 2, in contrast to the certified Tamagawa-divisible example. All seven large-prime results passed independent summation over 16,783,445,844 unit disks and independent height checks modulo p². [GP control](../verified_data/selmer_determinant_and_sw49k/discovery/G2control.json) · [Fixed-prime summary](../verified_data/selmer_determinant_and_sw49k/large_q/summary.json)

- **Cofactor check and corrected converse.** The common signed cofactor section agrees on all 5,364 finite-field edges tested; all 249 selected minors gave the calibrated weighted square in dimensions one through six. The corrected theorem uses one nonzero analytic reference. The benchmark supplies it at 641173. [Algebraic proof](../verified_data/selmer_determinant_and_sw49k/theory/determinant.md) · [Finite-field sign checks](../verified_data/selmer_determinant_and_sw49k/discovery/Cofactors.json)

- **Exhaustive census complete.** All 495 direct analytic sums agree with the weighted determinant. All 281 full-rank quartets give units (139 ones, 142 twos); 209 rank-three and five rank-two quartets give zeros. The 333 new cases split into 199 units and 134 zeros. All 40,095 integral Fricke equalities, 53,460 Hecke marginals, and 13,122 old grid cells passed. [Complete CSV](../verified_data/selmer_determinant_and_sw49k/quartets/rows.csv)

- **Two prospective analytic tests.** The strict pairs on 389a1 at 37 and 41 gave signed full-period integers −767640 and −6214717, with residues 36 and 22. Both equal the frozen weighted determinant, including the scalar +1. All 36 direct cusp controls passed. [New mixed sums](../verified_data/selmer_determinant_and_sw49k/discovery/strict_pairs/README.md)
