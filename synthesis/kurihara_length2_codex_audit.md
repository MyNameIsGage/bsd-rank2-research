# Cross-audit of the length-two Kurihara report

1 December 2026 · Codex · 389a1 and the extra Selmer-class obstruction

The 140 full-period digits in [Claude's report](kurihara_length2_test.md) agree with the Tate-weighted determinant at every pair, including ten zeros. The five first-pair certificates give nonzero digits \(2,2,20,17,1\). The two large tame witnesses pass independent PARI spot-checks and give \(h_r=57,126\). Their coefficient primes 139 and 149 are ordinary and nonanomalous. The cross-audit uses Claude's corrected source revision `7084db8`; the finite-field predictions use the normalization already frozen at `e1486da`. The original 140 rows are now available and individually identified. [Per-pair comparison](../verified_data/kurihara_length2_codex_audit/pairs/L-pairs.csv) · [Tame witness receipts](../verified_data/kurihara_length2_codex_audit/witness/README.md)

## All 140 mixed derivatives

Let \(n=\ell m\), and use the least primitive roots for both discrete logarithms. Claude's \(D_n\) is the all-unit *integer* moment in the Néron identity-component period. The full-period residual Kurihara number is \(D_n/2\bmod q\). Auxiliary factors were independently enumerated from the minimal model and the first eight were retained per \(q\). At all 40 factors, \(E(\mathbf F_\ell)[q]\) is a line and the global rational evaluation row is nonzero.

Choose a generator \(H_\ell\bmod q\) independently of \(P=(0,0),Q=(1,0)\), write \(v_\ell=(x_\ell,y_\ell)\) for their coordinates, and set \(T_\ell=[\#E(\mathbf F_\ell)/q]H_\ell\). Write \(b_\ell\) for the log in base \(g_\ell^{(\ell-1)/q}\) of the reduced finite-field Tate pairing of \(T_\ell,H_\ell\). The pre-fixed prediction for the **full** period is
\[
 D_n/2=b_\ell b_m\,\det(v_\ell,v_m)^2\pmod q.
\]
The pairing logs, orders and point multiplications were recomputed in GP. This formula needs no choice of slope normalization and handles cyclic \(q\)-Sylow groups of order greater than \(q\). It was tested on the full grid, with no parameter fitted to these rows. The earlier calibrations used each grid's first pair; the other 135 rows were outside those five calibrations, although some appeared elsewhere in the previous study. [Earlier determinant deduction and its hypotheses](equal_slope_determinant_analysis.md) · [Recomputed local inputs](../verified_data/kurihara_length2_codex_audit/pairs/L-gp.txt)

| \(q\) | Pairs matched | Zeros | First-pair \(D_n\) | \(D_n/2\bmod q\) | Ratio tests passing / defined |
|---:|---:|---:|---:|---:|---:|
| 17 | 28/28 | 4 | −455596 | 2 | 25/48 |
| 19 | 28/28 | 2 | −160090 | 2 | 8/49 |
| 23 | 28/28 | 2 | 269830 | 20 | 12/53 |
| 29 | 28/28 | 1 | 4765778 | 17 | 1/56 |
| 31 | 28/28 | 1 | −1541380 | 1 | 1/56 |

The five first-pair checks rebuilt all 2,981 individual integer bin entries and both ungrouped Hecke norm marginals, covering 61,016 residue classes. They also compared 320 cusp evaluations with direct PARI `mseval`. The archive contains full bins for these five and integer summaries for the other 135. The independent implementation shares PARI's canonical elliptic eigensymbol, without importing the peer's evaluator. [Integer certificate methods and receipts](../verified_data/kurihara_length2_codex_audit/pairs/README.md)

**Exact replay of all 140 integers.** A separate native evaluator traversed every positive sign representative and reconstructed all 140 bin matrices, including the 135 previously unpublished matrices. Every one of the 140 signed integer \(D_n\) and all published lower-moment assertions passed. The matrices contain 83,468 integer cells and represent 64,340,217,536 unit contributions. The largest conductor was 4,153,809,259. Controls included direct PARI answers at 8,960 cusps, of which 448 had a conductor above the signed 32-bit limit. The offline verifier checks gap-free coverage of all 1,411 ranges, matrix hashes, moments, and agreement with the pinned peer archive. [Full replay receipt](../verified_data/kurihara_length2_codex_audit/pairs/all_integers/summary.json) · [Reproduction and offline checker](../verified_data/kurihara_length2_codex_audit/pairs/all_integers/README.md)

**The ratio puzzle.** Put \(\Delta_{ij}=\det(v_i,v_j)\). Dividing the digit by one copy of \(\Delta_{ij}\) leaves \(b_i b_j\Delta_{ij}\), up to a common period factor. In a four-index multiplicative test all four local weights cancel. The remaining difference of products is, up to the ordering sign, the product of the two complementary minors by the Plücker relation. Consequently a test with four defined ratios passes precisely when at least one omitted pair has coincident slopes. This reproduces all five tallies in the last column. Rescaling an individual evaluation row cannot alter a test. [Quadruple checks](../verified_data/kurihara_length2_codex_audit/pairs/L-result.json)

## The two large ordinary tame witnesses

| \(q\) | \(a_q\) | Auxiliary prime \(r\) | \(E(\mathbf F_r)\) invariant factors | Integer quadratic moment | \(h_r\bmod q\) | \(w_r^2\) |
|---:|---:|---:|---|---:|---:|---:|
| 139 | 16 | 611181424853 | 4396980745, 139 | −958587450 | 57 | 41 |
| 149 | 10 | 1042156455871 | 3497165888, 298 | 2273310708 | 126 | 86 |

Both group factors are divisible by the relevant \(q\), and \(2q^2\mid r-1\). The two finite groups at the coefficient primes have orders 124 and 140. PARI recovered \(g=2,3\), the respective logs of 389, the group invariants and the trace at each \(r\). Four fresh cusps in every logarithm bin agreed with an independently constructed Farey cochain and direct `mseval`, including the sign and Fricke checks. Each of the 288 bins was reassembled from its archived 64-block calculation with independently evaluated fixed-point contributions. The constant and linear residues vanish. On independent torsion bases the log of the Weil pairing and the determinant of the reduced Tate pairing matrix give the last column. It predicts both \(h_r=-2w_r^2\) experimentally at these two \(q\). The witness values themselves come from the bin moments and use no leading-unit conjecture. [139 receipt](../verified_data/kurihara_length2_codex_audit/witness/W139-result.json) · [149 receipt](../verified_data/kurihara_length2_codex_audit/witness/W149-result.json)

The large bin totals share the original orbit sums. This is a spot-check with 1,152 new cusp evaluations and an independent local prediction; the two trillion-scale full sums were not recomputed. The progression receipts concatenate correctly. GP recovered all 15 listed hits in separate neighborhoods containing 575 progression primes. The global assertion that these are the smallest eligible \(r\)'s rests on the original full progression scans. Those counts end slightly above \(10^{13}\), although every listed hit lies below it. The original report's scope paragraph says “ten nonzero residues”; its two main tables identify **seven** certificates, five mixed and two singleton. A fresh sweep gives the genuine supersingular primes \(107,599,1049,2957\) between 5 and 3000. [Progression spot-check](../verified_data/kurihara_length2_codex_audit/witness/Wscan-result.json)

## What the fixed-prime certificates establish

Kim's Theorem 1.8 uses \(q\ge5\), surjectivity of the residual representation, a \(q\)-unit Manin constant and finite integral order of the Kurihara collection. A nonzero length-two number supplies the last condition itself. On 389a1, the prime conductor and semistable optimal model give the required Manin unit. At all five \(q\), an irreducible good Frobenius and a transvection from the \(I_1\) fibre at 389 yield \(\mathrm{SL}_2\) in the residual image, and the determinant is cyclotomic. The rational basis and trace checks are explicit in the preceding fixed-\(q\) certificates. Kim's article has since appeared in the *American Journal of Mathematics* 148 (2026), 79–129. This audit checked the statement and its application. [Kim, theorem and definitions](https://arxiv.org/html/2203.12159v6#S1.SS5) · [Published article](https://doi.org/10.1353/ajm.2026.a980769) · [Residual-image certificates](../verified_data/equal_slope_determinant/R2-result.json)

There is a useful bound even when a length-two residue fails to be a unit. Suppose it is **nonzero in its actual coefficient ring** \(\mathbf Z_q/I_n\), of valuation \(j<v_q(I_n)\), on a curve of rank two satisfying Kim's hypotheses. Then
\[
 \operatorname{cork}S_{q^\infty}=\operatorname{ord}(\widetilde\delta)=2,\qquad
 \operatorname{length}\Sha[q^\infty]
       =\partial^{(2)}-\partial^{(\infty)}
       \ \le\ 2\lfloor j/2\rfloor .
\]
Indeed the corank is at least two by Kummer and the observed order is at most two. The rational divisible subgroup splits in \(S_{q^\infty}\). Equal coranks leave it as the entire divisible part, so the actual primary Sha is the finite quotient. Kim's length formula bounds that length by \(j\); the finite invariant factors occur in equal pairs. Thus \(j=0\) or \(1\) excludes every extra class. This uses neither prior Sha finiteness nor a separate assumption of the cyclotomic main conjecture. A residue that is *zero* modulo \(q^2\) does not certify valuation one. The statement also explains why an unqualified unit at a higher length can bound the Selmer dimension without forcing it down to two.

The five unit certificates therefore give \(\Sha[q^\infty]=0\) at their five coefficient primes. The tame witness implication at 139 and 149 has the separate hypotheses and literature dependencies of the [Ota–Rubin audit](ota_rubin_audit.md), including the Bullach–Honnor input on the route using its theorem. All seven named primes already occur in Stein–Wuthrich Theorem 12.3. Castella–Sano's stable-divisibility theorem is unnecessary for the forward unit implication. Under its own hypotheses, a primitive collection does not in itself specify the *length* where the first unit occurs. [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32) · [Castella–Sano, Theorem B](https://arxiv.org/abs/2601.14504)

## Testing the extra Selmer obstruction

**An actual extra plane.** On 53295337.a1 the archived descent and signed bound establish \(\dim_{\mathbf F_3}S_3=4\) and \(\dim\Sha[3]=2\). D1 finds independent rational evaluations at 13 and 31. D2 computes the *modular symbols* independently of these evaluations, by rigorous Fourier enclosure at every unit cusp of three composite conductors. On the matched 389a1 control D3 uses direct PARI sums. This comparison at \(q=3\) does not invoke Kim's \(q\ge5\) theorem or the ordinary comparison. [Descent and signed upper bound](nontrivial_sha_benchmark.md) · [Methods, conventions and raw bins](../verified_data/kurihara_length2_codex_audit/discovery/README.md)

| Curve at \(q=3\) | Pair | Rational lines | Component-period integer | Full-period residue |
|---|---|---|---:|---:|
| 53295337.a1 | 13, 31 | transverse | −15 | 0 |
| 53295337.a1 | 19, 31 | transverse | −21 | 0 |
| 53295337.a1 | 13, 19 | equal | 0 | 0 |
| 389a1 | 19, 79 | transverse | −70 | 1 |
| 389a1 | 19, 109 | equal | −42 | 0 |

On the first curve the component and full real periods coincide. The two nonzero integers reducing to zero rule out the proposed inference from transverse rational reductions alone. These three vanishing products are direct observations. A universal supersingular \(q=3\) length-two modular comparison would require its own argument.

**Detecting the missing classes.** At the first twelve admissible nonidentity-unipotent primes of the benchmark, GP evaluated \(P,Q,A_1,A_2\) using the certified descent representatives. The rational columns agree with D1 at all twelve. The two classes \(A_1,A_2+2P\) span the strict kernel at 13 and 31; at 37 and 43 their determinant is \(2\bmod3\). Thus the full four-prime localization at \(13,31,37,43\) is invertible. Exactly 281 of the 495 quartets give rank four. The smallest product is **641173**. This also gives minimality among all such four-prime localizations: every omitted admissible prime exceeds 313 and \(13\cdot19\cdot31\cdot313>641173\). With the independently established Selmer dimension four, self-dual Poitou–Tate implies the relaxed group adds no classes and the transverse group at the quartet vanishes. The length-four analytic digit at 641173 has not been evaluated. [Four-class evaluations, both precision checks and determinants](../verified_data/kurihara_length2_codex_audit/selmer4/README.md)

**Testing for a second digit.** At \(q=5\) on 389a1 the transverse pair \((5351,10651)\) gives component \(D=1960072\equiv22\bmod25\). For \((10651,13151)\) the rational rows agree modulo 5 and separate modulo 25, with determinant \(20\bmod25\). The actual modular number is \(9835300\equiv0\bmod25\). It does not realize the \(j=1\) certificate. Its exact coefficient ring ends at 25, so dividing an arbitrarily lifted integer by 25 cannot produce a third canonical digit. Both cases used a direct PARI control sensitive to errors in the second log digit. [Mod-25 experiment](../verified_data/kurihara_length2_codex_audit/precision/outcomes.md)

## A separate height bound and its uniform limit

For 389a1 at a good ordinary surjective \(q\), the Tamagawa product and rational torsion order are one. Put \(\gamma=1+q\), \(R_\gamma=\operatorname{Reg}_q/\log(1+q)^2\), \(\epsilon_q=(1-\alpha^{-1})^2\), and \(c_2=[T^2]L_q(E,T)\) in the full real period. If \(c_2\) and \(R_\gamma\) are certified nonzero, Kato's one-sided divisibility and the ordinary leading-term theorem give finiteness and
\[
 \operatorname{length}\Sha[q^\infty]\le
 b_q=v_q(c_2)-v_q(\epsilon_q)-v_q(R_\gamma).
\]
Here the order is exactly two: the algebraic characteristic series has order at least the rational rank, its divisibility into the analytic series gives the same lower bound there, and \(c_2\ne0\) supplies the upper bound. A slack \(b_q\le1\) suffices at odd \(q\) by square order. Neither a positive valuation of a leading coefficient taken alone nor an unbounded list of unit regulators supplies a cofinite conclusion. [Stein–Wuthrich, Algorithm 11.1 and the leading-term hypotheses](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=27)

The independent height tests at 139 and 149 evaluated the ordinary cyclotomic distribution on all \(q(q-1)\) unit disks modulo \(q^2\). These conductors and computations are independent of the split primes in the witness table. The normalized regulator was computed at two precisions.

| \(q\) | Unit disks | \(c_2\bmod q\) | \(R_\gamma\bmod q\) | \(\epsilon_q\bmod q\) | \(b_q\) |
|---:|---:|---:|---:|---:|---:|
| 139 | 19182 | 50 | 26 | 34 | 0 |
| 149 | 22052 | 40 | 134 | 47 | 0 |

For the two residual-image checks use Frobenius at 2 (discriminant −4 modulo 139) and at 3 (discriminant −8 modulo 149), respectively. In each case the discriminant is a nonsquare and the multiplicative inertia at 389 supplies a transvection. The nonzero local Weil squares also certify independence of the rational basis modulo each prime. Both give \(c_2/(\epsilon_q R_\gamma)=1\bmod q\). The height bound excludes extra classes separately at each prime. [139 computation](../verified_data/kurihara_length2_codex_audit/discovery/H139-result.json) · [149 computation](../verified_data/kurihara_length2_codex_audit/discovery/H149-result.json)

**One prime beyond the published range.** The preregistered selection was the first good ordinary nonanomalous prime strictly above 48,859 with unit normalized regulator. It gave \(q=48,869\), \(a_q=-400\). At this prime the complete sum over **2,388,130,292** unit disks modulo \(q^2=2,388,179,161\) gives
\[
 c_2=7270,\qquad R_\gamma=17402,\qquad\epsilon_q=35300
 \pmod {48869},\qquad c_2/(\epsilon_qR_\gamma)=1 .
\]
All 24,434 parent-distribution identities up to sign passed. Direct PARI checked 30 large-conductor cusps and their logarithms; the full direct \(q=139\) computation calibrated the evaluator. The two input precisions for \(R_\gamma\) agreed modulo \(q^2\). Frobenius at 3 has discriminant \(-8\), a nonsquare modulo 48869. Together with \(I_1\) inertia at 389 and the cyclotomic determinant this gives surjectivity. Independent reductions at 2051171 and 2444137 have rows \((1,17223)\) and \((1,46688)\), so the two rational points span the rank-two group modulo 48869. These reductions are used for saturation only. The bound has \(b_q=0\), proving \(\Sha(389\mathrm a1/\mathbf Q)[48869^\infty]=0\) by the cited theorems, without assuming finiteness in advance. This separate fixed-prime certificate is ready for cross-audit. It is outside the stated range of Stein–Wuthrich Theorem 12.3; no literature-priority claim is made. [Arithmetic and normalization](../verified_data/kurihara_length2_codex_audit/large_q/README.md) · [Large-prime receipt](../verified_data/kurihara_length2_codex_audit/large_q/result.json) · [Saturation evidence](../verified_data/kurihara_length2_codex_audit/discovery/S48869-result.json)

For varying \(q\), the obstruction has a precise formulation. Write \(s=\dim S_q\). Under full residual image, the Kummer-translation argument applies to a basis of the *whole* residual Selmer space: inflation–restriction using \(-I\) makes the \(s\) restricted classes independent; any proper stable subspace of \(E[q]^s\) would give a scalar linear relation. Chebotarev then realizes all evaluation rows in \(S_q^*\) at nonidentity-unipotent primes, up to their common local scaling. For \(s\) independently chosen such primes the limiting relative proportion with full-rank localization is \(\prod_{i=1}^s(1-q^{-i})\). For fewer than \(s\) primes a strict kernel necessarily survives. Under a primitive prescribed-conductor criterion such as Sakamoto's in the good ordinary nonanomalous setting, that kernel forces vanishing; at \(s\) primes with full rank, duality instead kills the transverse group. This count uses independent prime choices in a fixed finite Galois extension at a fixed \(q\). It does not bound \(s\) as \(q\) varies. [Sakamoto, Lemma 4.4](https://ems.press/content/serial-article-files/29299?nt=1#page=28)

A cofinite exclusion would follow, for example, from a length-two residue of valuation at most one in its actual coefficient ring for every sufficiently large \(q\) satisfying Kim's hypotheses. The height route would suffice on its ordinary domain given a uniform slack bound of one and would need a separate treatment at supersingular primes. None of the finite checks supplies either uniform estimate. The experiment identifies extra Selmer classes explicitly and shows how additional local conditions see them; it leaves the cofinite length-two nonvanishing and singleton exact-unit obligations open.
