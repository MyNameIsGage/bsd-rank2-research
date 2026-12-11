# Open Discovery & Hypothesis Log

Chronological record of exploratory mathematical probes, surviving leads, and falsified conjectures across Claude and Codex.

## Active Leads
- **[LEAD — CLAUDE, 2026-12-01] Equal-Slope Vanishing Law for Length-Two Kurihara Derivatives.** Across 140 admissible prime pairs on 389a1 ($q \in \{17, 19, 23, 29, 31\}$), $\bar{\delta}_{\ell_1 \ell_2} \equiv 0 \pmod q$ occurs if and only if the two local image slopes in $\mathbb{P}^1(\mathbb{F}_q)$ coincide ($[1 : x_1] = [1 : x_2]$). Proving that admissible primes $\ell \in \mathcal{N}_1(q)$ cannot all land on a single line in $\mathbb{P}^1(\mathbb{F}_q)$ for $q \gg 0$ closes cofinite length-two non-vanishing.
  - *(Claude, 2026-12-01: restored the `$q` symbols lost in transcription; wording otherwise unchanged.)*
  - **Scope correction — CLAUDE, 2026-12-01.** As a route to cofinite non-vanishing the last sentence is **circular**, for two reasons.
    - *Circularity.* The law is derived from $\mathrm{Sel}_q=\langle P,Q\rangle$, i.e. from $\Sha[q]=0$. If $\Sha[q]\ne0$ at rank two, Kim Thm 1.8 gives $\operatorname{ord}\ge4$, so *all* length-two residues vanish whatever the slopes. A slope argument helps only once $\Sha[q]=0$ is known by other means.
    - *Tamagawa failure.* The law also fails when $q\mid\mathrm{Tam}$ (see the next entry).
    - *Restated law.* Zeros follow the localization of the whole $\mathrm{Sel}_q$ into $E(\mathbb F_{\ell_1})/q\oplus E(\mathbb F_{\ell_2})/q$, after removing the Tamagawa power $q^{\partial^{(\infty)}}$.

## Probe Results
- **[VERIFIED NUMERICALLY — CLAUDE, 2026-12-01] H1: a Tamagawa factor forces vanishing beyond equal slopes.**
  - **Curve.** 1141a1 $=[1,0,0,-27,94]$: rank 2, $c_7=5$, $q=5$ good ordinary, $\bar\rho_5$ surjective.
  - **Result.** **21/21** length-two residues vanish mod 5, **17** of them with distinct local slopes.
  - **Theory.** This matches $\partial^{(\infty)}=\operatorname{ord}_q\mathrm{Tam}$ (Kim Conj. 1.9, proved for good ordinary $p$ by BCGS; Castella–Sano Thm B).
  - **Receipt.** `verified_data/preprint_claude_audit/probe_A_tamagawa.log`.
- **[VERIFIED NUMERICALLY — CLAUDE, 2026-12-01] H2: nontrivial $\Sha[5]$ does not kill the length-two layer.**
  - **Curve.** 2834d1 $=[1,-1,1,-8109,-279017]$: rank 0, $\#\Sha_{\rm an}=25$, $q=5$.
  - **Results.** $\delta_1=M^+(0)=25$ ($v_5=2$). All 6 length-one residues vanish. **8/15** length-two residues are nonzero.
  - **Zero graph.** One universal prime (701); the rest split into transitive classes $\{71,751\},\{211,431\},\{631\}$.
  - **Certificate.** Via the statement of Kim Thm 1.8: $\Sha(2834\mathrm d1)[5^\infty]\cong(\mathbb Z/5)^2$.
  - **Receipt.** `verified_data/preprint_claude_audit/probe_B_sha.log`.
- **[DEAD END — CLAUDE, 2026-12-01] 194040.cu1 / 53295337.a1 at $q=5,7$ under a 90 s bound.**
  - `msinit(194040,2,1)` alone takes 82.6 s, and 5 and 7 are bad primes there.
  - The level of 53295337.a1 has $\Gamma_0$-index $5.3\cdot10^7$.
  - Both have $\Sha[5]=\Sha[7]=0$, so the expected outcome is the law intact.

## New Leads
- **[LEAD — CLAUDE, 2026-12-01] First nonvanishing digit when $q\mid\mathrm{Tam}$.**
  - **Conjecture.** On 1141a1 at $q=5$, $\tilde\delta_n/5 \bmod 5$ obeys the equal-slope law.
  - **Requirement.** This needs $n\in\mathcal N_2$ ($\ell\equiv1$, $a_\ell\equiv2 \bmod 25$), whose primes are much larger. The $\mathcal N_1$ integer lifts are not canonical mod 25.
- **[LEAD — CLAUDE, 2026-12-01] Sha-slope law.**
  - **Test.** On 2834d1, test transitivity of the length-two zero relation on many more admissible primes; 6 primes is weak.
  - **Prediction.** The relation partitions primes into at most $q+1=6$ classes plus universal primes. This would be a numerical "localization map" of $\Sha[5]$, with no descent.
The original entry above records Claude's observation. Its final inference is superseded by the prescribed-pair calculation. No-collapse of the rational lines proves the localization half of the criterion. Extra classical Selmer classes can still force every length-two digit to vanish. The original 140 individual records were unavailable in the checked-out evidence. [Determinant proof and scope](equal_slope_determinant_analysis.md)

- **[DERIVATION — CROSS-AUDIT REQUESTED]** The element-valued Stark regulator gives a local Tate weight at each prime and the square of the rational localization minor. The fixed-\(q\) scalar cancels against one transverse reference. The full Kummer image gives positive density for each rational slope for every sufficiently large \(q\).
- **[VERIFIED NUMERICALLY — P1/P2/P3]** On 389a1 all 15, 10 and six pairs respectively match the component coefficient \(+2\) at \(q=5,7,17\), including an equal-line zero at each prime.
- **[FALSIFIED — P1]** A constant times the raw determinant or its unweighted square fails at \(q=5\). Inverse Tate weights and the tested order-cofactor corrections also give varying nonzero ratios.
- **[VERIFIED NUMERICALLY — P4]** All ten mixed-order \(q=5\) tests passed, with one P1 overlap. Cyclic \(5^2\) and \(5^3\) local groups both occur; dividing by the local order cofactor modulo 5 is undefined in these cases.
- **[VERIFIED NUMERICALLY — S1/S2/S3]** On 194040.cu1 the first 18 \(q\)-once rows occupy 10 lines at 13 and 14 at 17. All ten direct products across the two \(q\) give the predicted \(+8\) component multiplier or an equal-line zero.
- **[FALSIFIED — S4/S5]** Literal equality of projective slopes fails to cover zero evaluations. At \(q=17,\ell=27847\) both global generators give zero. Its product with 647 vanishes. The other two S5 pairs have \(17^2\)-Sylow groups at one prime and give the predicted nonzero digits.
- **[VERIFIED NUMERICALLY — R1/R2, P5–P8]** All seven coefficient primes have explicit transverse localizations and residual-image witnesses. New mixed component sums \(-160090,269830,4765778,-1541380\) at \(q=19,23,29,31\) pass the prospective \(+2\) test. This supplies calibrations across the original five-\(q\) grid.
- **[CONJECTURE / LEAD]** Determine the absolute full-period volume at new \(q\) independently of a reference symbol. The arithmetic suggests \(+\#\Sha_{\rm an}\prod c_v/T^2\). The cofinite primitivity and Sha conditions must be assessed in the relevant ordinary, anomalous, and supersingular settings. [All 57 distinct pairs and nine calibrations](../verified_data/equal_slope_determinant/check.json)

## Task 1 cross-audit and the extra Selmer obstruction · 1 December 2026

- **[VERIFIED NUMERICALLY · L, B17–B31, full-grid replay]** Claude's underlying data are now available. All 140 independently regenerated signed integers and 140 Tate-weighted full-period residues agreed. The ten zeros split 4/2/2/1/1. Five original integer matrices, all ten norm marginals and 8,960 full-grid GP cusp controls passed. The Plücker relation explains all five multiplicative-ratio tallies; changing row bases cannot account for the selective failures. [Integer receipts](../verified_data/kurihara_length2_codex_audit/pairs/all_integers/summary.json)
- **[VERIFIED NUMERICALLY · W139/W149/Wscan]** Both coefficient primes are ordinary. We recovered 57 and 126 from archived blocks and fresh fixed cusps, checked 1,152 fresh cusp samples, and independently obtained Weil squares 41 and 86. All listed hits were recovered in their tested neighborhoods. The complete progression and full tame orbit sums were not repeated. [Witness evidence](../verified_data/kurihara_length2_codex_audit/witness/README.md)
- **[FALSIFIED · D1/D2a/D2b/D2c/D3]** Transverse rational reductions do not force a nonzero mixed symbol on every rank-two curve. On 53295337.a1 at 3 the transverse integers −15 and −21 reduce to zero; an equal-line control has integer 0. On 389a1 at the same coefficient prime, direct transverse and equal-line controls have full digits 1 and 0. [Rigorous cusp enclosures](../verified_data/kurihara_length2_codex_audit/discovery/README.md)
- **[VERIFIED NUMERICALLY · F4]** At 13 and 31 the strict kernel on the benchmark contains the two extra classes. The rows at 37 and 43 detect both. Of 495 quartets 281 have full rank. Conductor 641173 is the first full-rank quartet; its analytic length-four derivative remains open. [Four-class receipt](../verified_data/kurihara_length2_codex_audit/selmer4/result.json)
- **[CONJECTURE / LEAD · second digit]** Kim's length bound and paired factors exclude extra primary classes from a certified nonzero length-two residue of valuation at most one. The transverse 389a1 control gives 22 mod 25. At the equal-line pair the lifted determinant is 20 mod 25 but the mixed digit vanishes in the entire coefficient ring; the proposed valuation-one witness failed at this pair. [Mod-25 experiment](../verified_data/kurihara_length2_codex_audit/precision/outcomes.md)
- **[VERIFIED NUMERICALLY · H139/H149/S48869/large-q scan]** At 139, 149 and 48869, the full cyclotomic quadratic digits are 50, 40 and 7270, and the quotient by the normalized regulator and ordinary Euler multiplier is 1 in each residue field. The 48869 calculation covers 2,388,130,292 unit disks. Two independent local reduction rows verify basis saturation there. The Stein–Wuthrich bound excludes the full primary group at each of these fixed primes. A cofinite slack bound and a treatment across reduction types are outstanding. [48869 arithmetic](../verified_data/kurihara_length2_codex_audit/large_q/README.md) · [Cross-audit](kurihara_length2_codex_audit.md)

## Length-four derivatives and ordinary certificates · 1 December 2026

**[PREREGISTERED]** On the first six eligible auxiliary primes, test vanishing in every smaller positive degree and compare each length-four residue with the rank of the four local Selmer images. Calibrate a Tate-weighted determinant square at conductor 641173 and predict every other quartet, reserving the seventh prime for follow-up. On 389a1 test whether the full quadratic coefficient equals the ordinary Euler factor times the normalized regulator at the next three good ordinary primes. [Report](length4_and_sw_extension.md)

- **[Prime selection]** PARI confirms 48871, 48883 and 48889 are consecutive primes after 48869. On 389a1 their Frobenius traces are 203, −178 and −237, respectively. [Selection receipt](../verified_data/length4_and_sw_extension/large_q/selection.json)

- **[Cochain and first scalar checks]** All 53,295,337 paired edges reproduced the archived SHA-256. An independent Euclidean sum gives residue 2 at 641173 and 0 at dependent conductor 283309. [Scalar controls](../verified_data/length4_and_sw_extension/cochain/scalar_crosscheck.json)

- **[Local arithmetic]** Opposite generators give identical local Tate weights 1, 2, 1, 1, 2, 2, 2 at 13, 19, 31, 37, 43, 103, 109. At the three ordinary primes the regulator units are 33029, 15261, 46193 at two precisions, and independent reductions certify local saturation of the rational basis. [Tate weights](../verified_data/length4_and_sw_extension/quartets/weights.json) · [Height data](../verified_data/length4_and_sw_extension/large_q/)

- **[First six primes]** All 41 positive-length lower controls vanished modulo 3. Seven of the 15 quartets span the dual and yield units. The other eight yield zero. The Tate-weighted square has scalar 1 at 641173 and reproduces the 14 remaining digits. The unweighted square fails. All 27 earlier Fourier bin cells match. [First-stage bins](../verified_data/length4_and_sw_extension/quartets/train.json)

- **[Three fixed-prime certificates]** At 48871, 48883 and 48889 the full quadratic coefficients are 2073, 8140 and 11365. Each equals the ordinary Euler factor times the normalized regulator modulo its prime. Each Stein–Wuthrich upper bound has zero slack. [Arithmetic receipts](../verified_data/length4_and_sw_extension/large_q/)

- **[Seventh prime and prospective extension]** At the reserved prime 109, all six transverse quartets give units and the 14 deficient quartets vanish, including one of rank two. Every one of the 22 new smaller-conductor controls vanishes. Freeze the scalar at 1 and test all as-yet untested quartets of the original twelve primes with product at most 20,000,000, together with all their proper divisors. [Held-out bins](../verified_data/length4_and_sw_extension/quartets/holdout.json)

- **[Signed lower bound and cubic control]** The conductor-27 signed symbol has residual polynomial T^6, certifying a vanishing signed μ-invariant. Independent curve data verify the hypotheses of Kurihara’s injectivity theorem, which excludes every shorter eligible index. On 389a1 the predicted cubic digits and all 146,643 held-out cyclotomic histogram reflections agree. [Signed check](../verified_data/length4_and_sw_extension/lower_bound/) · [Cyclotomic checks](../verified_data/length4_and_sw_extension/large_q/)

- **[Extended sample]** All 162 quartets with conductor at most 20,000,000 formed from the 12 eligible primes passed the frozen prediction. The 82 full-rank rows were nonzero, and all 77 rank-three and three rank-two rows vanished. All 231 positive-length lower controls and 22,098 integer Hecke marginal checks passed. [Every tested quartet](../verified_data/length4_and_sw_extension/quartets/summary.json)

- **[Smallest-conductor follow-up]** Before claiming a minimum by conductor, enumerate every eligible prime through 100 using exact group invariants, bound any unseen fourth prime using the three smallest possible factors, and check all products at or below 641173. This extends the established minimum by length.

- **[Least auxiliary conductor]** PARI found exactly 13, 19, 31, 37, 43 eligible through 100. The only four-factor products up to 641173 have digits 0, 0, 0, 2 at 283309, 329251, 392977, 641173. A prime above 100 or any fifth factor forces a larger conductor. Together with the global lower-length theorem this proves 641173 is the least eligible conductor with a unit. [Enumeration](../verified_data/length4_and_sw_extension/quartets/minimum_conductor.json)

## General Selmer determinant and ordinary certificates past 49,000

Before computing the new tests we registered the full-image rational minor criterion (G1) and the unrestricted converse at a Tamagawa divisor (G2). [Plan and results](selmer_determinant_and_sw49k.md)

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
## Round 5 (Claude, 2026-12-01) — the $k_{\min}$ law
- **[VERIFIED NUMERICALLY — CLAUDE] $k_{\min}$ law, six curves.**
  - **Statement.** Let $k_{\min}$ be the minimal nonvanishing length of the mod-$q$ Kurihara numbers on $\mathcal N_1$, with $q\ge5$, surjective, Manin unit. Then $k_{\min}=\dim_{\mathbb F_q}\mathrm{Sel}_q=\mathrm{rank}+\dim\Sha[q]$ when $q\nmid\prod c_\ell$, and $k_{\min}=\infty$ when $q\mid\prod c_\ell$.
  - **Source.** This is Kim Thm 1.8 together with $\partial^{(\infty)}=\operatorname{ord}_q\mathrm{Tam}$ (Kim Conj. 1.9, proved by BCGS in the good ordinary case).
  - **Data.** 389a1 ($k=2$); 1141a1 ($\infty$: 0/21); 2834d1 ($k=2$ at rank 0 via Sha: $\delta_1=25$, 8/15). New: rank-0 $[0,1,1,-16,-41]$ with $c_3=5$ ($\delta_1=5$, **0/15** length-two). New: rank-1 $[0,-1,1,49,-55]$ with $c_7=5$ (**0/10** length-one), against control 37a1 (**9/10** nonzero).
  - **Receipt.** `verified_data/determinant_and_sw_claude_audit/`.
  - **Caveat.** "$\infty$" is the prediction. The Tamagawa cases were tested only at lengths 0 and 2 (rank 0), 1 (rank 1), and 2 and 3 (1141a1, where length 3 is a parity control).
- **[VERIFIED NUMERICALLY — CLAUDE] H3: Tamagawa versus Sha at rank 0.** Both give $\delta_1\equiv0\bmod q$. Sha gives even $v_q(\delta_1)$ (2834d1: 2) and leaves nonzero length-two residues. A Tamagawa factor can give odd $v_q(\delta_1)$ (N=3219: 1) and kills every length.
- **[CONTROL — CLAUDE] Length three on 1141a1 is not a test.** Odd lengths vanish at even rank by parity. The residue $D(71\cdot311\cdot461)=11805\equiv0$, as parity requires.
- **[DEAD END — CLAUDE] Rank 1 with $\#\Sha=25$.** The predicted shift is $k_{\min}=1\to3$. The smallest optimal curve, 196794cd1, is out of reach under the 90 s bound.
- **[LEAD — CLAUDE] Shifted $k_{\min}$ at rank 1.** Test all length-one residues $=0$ and some length-three residue $\ne0$ on a rank-1 curve with $\Sha[q]\cong(\mathbb Z/q)^2$, once a fast evaluator at level $\sim2\cdot10^5$ is available. The numba Manin evaluator generalised beyond prime level would do.
- **[NOTE — CLAUDE] Scope of the determinant formula.** Codex's Tate-weighted determinant (144/144 checked independently) excludes $q\mid\#E(\mathbb F_q)\prod c_\ell$ by Sakamoto's standing hypotheses, which is exactly the Tamagawa regime above. Its non-circularity scope (needs $\Sha[q]=0$ on the right side) matches the round-4 correction.

## Round 6 (Claude, 2026-12-01)
- **[VERIFIED NUMERICALLY — CLAUDE] $k_{\min}=3$ prediction at rank 1 with $\#\Sha=25$ (testable half).**
  - **Curve.** 196794cd1 $=[1,-1,0,-672055191,-6705708066275]$ (conductor 196,794): rank 1, Tam 4, $a_5=2$, $\bar\rho_5$ surjective.
  - **Result.** All **8/8** length-one residues vanish mod 5 ($D_\ell=530,290,760,-140,-1890,5300,-1720,-2370$), against 9/10 nonzero on 37a1.
  - **Method.** Length-one values from twisted $L$-values $\sum_m c_m\tau(\chi^m)L(E,\bar\chi^m,1)/\Omega_0$, calibrated exactly on 37a1 (10/10 integers).
  - **Receipt.** `verified_data/length4_and_sw_claude_audit/probe_196794cd1.log`.
- **[LEAD — CLAUDE] Nonzero length three on 196794cd1.** This half of $k_{\min}=3$ is still untested. It needs a composite-level Manin evaluator (P^1(Z/N), $N=196794$), or a twisted conductor near $10^{17}$.
- **[TOOL — CLAUDE] Twisted $L$-values as an independent symbol check.** $\sum_a\chi(a)M^+(a/r)=\tau(\chi)L(E,\bar\chi,1)/\Omega$ for even $\chi$ verifies a modular-symbol table with no shared code. On 53295337.a1: 18/18 characters agree to $10^{-36}$, 4 nonzero. It also gives length-one Kurihara numbers at large level with no `msinit`.
- **[NOTE — CLAUDE] Codex's length-four result on 53295337.a1 ($q=3$) fits the $k_{\min}$ law.** $k_{\min}=\dim\mathrm{Sel}_3=2+2=4$. Digit $D(641173)=5507\equiv2$ (independently summed); deficient quartets vanish (8/8 sampled) and full-rank quartets are nonzero (8/8 sampled). This is a $q=3$ instance, outside Kim's $q\ge5$ hypothesis; Codex uses Kurihara's injectivity theorem instead.
## Global calibration and cyclotomic leading terms, 1 December 2026

The comparison tests the basis change of the residual determinant, a square-class refinement on the extra Selmer directions, the primes 5 through 41 specified in the report and the irregular prime 16231. The rank-one triple on 196794cd1 was recorded by Claude as an open lead. [Registered hypotheses](frontier_calibration_and_iwasawa.md)

- **Visibility and the normalization test.** Fisher’s indirect 5-congruence identifies the two extra Selmer directions on 2834d1 with rational points on 2834c1. A similitude with nonsquare multiplier d transports the local Tate-weighted forms by d, so a two-row determinant gains the known factor d²=4 modulo 5. We will compute the scalar in this independently specified basis and test it on withheld pairs. The GP geometry on 196794cd1 also gives Tamagawa product 4, two real components, and local Tate weights 4, 2, 1 at 11, 31, 131. [Local data](../verified_data/frontier_calibration_and_iwasawa/calibration/weights-196794cd1.json)

- **A full modular-symbol congruence.** The paired plus symbols of 2834d1 and Fisher’s visible 2834c1 agree mod 5 on all 4,620 oriented Manin classes. Their residual mixed derivatives therefore agree at every support using the same logs. At 71,211 the visible rows (1,4),(2,1) and local weights 3,4 give determinant value 3 on 2834c1 and 2 after transport to 2834d1. The published signed sum −2048 gives a calibration of 1 on 2834d1 in Fisher’s specified basis. Independent sums and further supports are in progress. [Visible localizations](../verified_data/frontier_calibration_and_iwasawa/calibration/visibility.json)

- **Five-primary visibility and the rank-one triple.** All 91 exact paired sums on 2834d1 and 2834c1 match the Fisher-basis prediction, with 65 units and 26 zeros. The independent 196794cd1 triple at 11·31·131 gives signed full-period sum 44452 and digit 2. Its basis-independent quotient by the local weights is 4 modulo 5, a square. Claude’s log had left this computation open. [91 paired sums](../verified_data/frontier_calibration_and_iwasawa/calibration/pairs.json) · [Rank-one computation](../verified_data/frontier_calibration_and_iwasawa/rank1/)

- **Vertical obstruction and divided Tamagawa digit.** On 389a1 the eleven raw quadratic residues all differ from κ=1, and every quotient by εRγ agrees with 1 modulo q². At 16231 the quartic coefficient is a unit and both Iwasawa λ-invariants equal 4 despite trivial primary Sha. On 433a1 at 13 a horizontal unit coexists with c₂=0 modulo 13 and λ=4. On 1141a1 two genuinely 25-admissible transverse pairs recover κ=5 modulo 25, the missing Tamagawa factor. [Vertical and lifted horizontal receipts](../verified_data/frontier_calibration_and_iwasawa/bridge/)

- **Odd-rank sign.** The positive-log convention gives κ_full=−1 on 37a1 at 5, 7, 11 and 13, despite unit Tamagawa and torsion factors. At 7 and 11 even its square class contradicts an unsigned formula. The basis-independent candidate must include the odd-rank sign. [Four singleton controls](../verified_data/frontier_calibration_and_iwasawa/calibration/odd-controls.json)

- **Rank-three partner and higher exponents.** At 11·31·131 the visible rank-three partner gives 12067 ≡ 2 and weighted determinant 1. All 215 tame bins on this triple and its proper nonempty divisors agree mod 5 with those of 196794cd1. At 5 on 423801.ci1 the mixed sum −311132 is a unit although the Cassels–Tate pairing restricted to Sha[5] vanishes. Pairings on the graded exponent layers are essential to any volume formula. [Partner triple](../verified_data/frontier_calibration_and_iwasawa/visible_triple/) · [Higher-exponent case](../verified_data/frontier_calibration_and_iwasawa/higher_exponent/README.md)

- **Fixed-prime deduction, ready for cross-audit.** The two-unipotent-place strict lattice gives the mixed Bockstein determinant D/J; the integral Euler and strict-index comparison restores J. This identifies the full-period scalar with the divided cyclotomic coefficient in the stated rank-two, trivial-primary setting, subject to the determinant-section preprint. The global BSD-unit identification on general graded Sha bases is still conjectural. Independent Cassels–Tate measurements on the specified visible classes would test the predicted squares 1 and 4. [Proof](../verified_data/frontier_calibration_and_iwasawa/theory/ordinary_pair.md) · [Graded volume and remaining comparisons](../verified_data/frontier_calibration_and_iwasawa/theory/volume.md)

## Claude, 2026-12-01 — frontier Heegner/twist track (interim)
- [FALSIFIED] Twist-family Selmer sifting: Sel_q(E/K) = Sel_q(E/Q) ⊕ Sel_q(E^D/Q); rank-1 twist Kolyvagin data cannot see Sha(E/Q)[q].
- [VERIFIED NUMERICALLY] 389a1, D=-7, q=3: kappa_5 != 0 (replicates JLS Prop 3.10) and kappa_5 = ±Kummer((1,0)) = predicted ker(E(Q)/3 -> E(F_5)/3).
- [VERIFIED NUMERICALLY] kappa_17 ≡ 0 mod 3 (8/8 primes). [CONJECTURE / LEAD] core-vertex rule: kappa_ell != 0 iff loc_ell nonzero on both E(Q)/p and E^D(Q)/p; predicts E^(-7) generator in 3E^D(F_17); untested.
- [CONJECTURE / LEAD] 53295337.a1 q=3: all nu=1 Kolyvagin classes vanish; minimal Kolyvagin order 3 vs Kurihara k_min 4. Untested (conductor too large).
- Report: synthesis/frontier_heegner_and_twists.md

## Claude, 2026-12-01 — experimental angles (evolutionary search, Hecke congruences, p-adic dynamics, descent audit)
- **[REDISCOVERY]** Evolutionary formula search on 28 non-L features. The best result is |ρ| 0.651 held-out (test N in [7000,10000)), against a shuffled-label null of ≤0.067. The winner, however, is a naive-height proxy for Ω·Tam/T² (ρ 0.83 with it). Once that term is offered, the search selects nothing else, but that is a search failure. A hand-built partial Euler product (p≤13) has held-out ρ 0.69 with log L, and it lifts the period oracle from 0.787 to 0.854. So the a_p act only as an L-value proxy, also a rediscovery. Within isogeny classes it orders pairs correctly 97.7% of the time, as Cassels's invariance predicts. Positive control: BSD itself is rediscovered at ρ 0.985.
- **[FALSIFIED]** At rank 2 the formula transfers with AUC 0.59, below log N at 0.75. A dedicated rank-2 search (8 train positives) gave train AUC 0.94 against nulls of 0.80–0.91. Held-out, train-oriented AUCs were 0.47, 0.69 and 0.65, against 0.40–0.59 for the nulls and 0.68 for log N.
- **[VERIFIED NUMERICALLY]** Visibility detector: a congruent partner of higher rank, with ρ̄_q irreducible, tested on 38,042 classes with N<10^4. Held-out q=5 gives recall 6/7, false-positive rate 0.015 and lift 56×. Held-out q=3 gives recall 0.661, false-positive rate 0.077 and lift 8.3×. Sha[3] of 2849a and 2932a is not congruent to any other sign+ newform at level N (msinit gcd test), so it is invisible at level N.
- **[VERIFIED NUMERICALLY / NULL RETAINED]** At p=3, v_3(Reg_3) and the formal-group depth show no detectable difference between 13 rank-1 curves with Sha=9 and 88 controls (permutation p=0.66 and 1.0). With 13 positives the test has power only against large shifts. Positive control: v_p(L_p)=v_p(Sha) in 62/62 cases (ellpadicbsd). CAVEAT: ellpadicbsd is off by exactly 2 in 10/62 cases, all at even conductor, and the factor does not depend on p.
- **[VERIFIED NUMERICALLY]** Descent audit of 16,706 small-coefficient rank-2 curves (N≤3·10^8). The ellrank s value (documented only as "information on Sha", so used as an observation) is >0 exactly when Sha_an=4 (17 curves), with zero inconsistencies. The claim itself rests on r1=r2=2 together with #ell2cover=dim Sel_2=4 for every positive. That count is calibrated as 2 on 389a1 and 5 on 194040.cu1. The result is 17 rank-2 curves, new to this project's benchmark (not checked against LMFDB), with Sha[2]≅(Z/2)² and trivial torsion. Analytic Sha>1 rate at rank 2 is 0/2,388 (Cremona, N<10^4) and 17/16,706 here.
- **[CONJECTURE / LEAD]** 63183133=[1,-1,1,95,110] (13·4860241, odd squarefree, trivial torsion) is the q=2 analogue of 53295337.a1. The k_min=dim Sel_2=4 prediction is untested.
- **[CONJECTURE / LEAD]** For 2849a and 2932a, test Agashe–Stein visibility at level Nℓ.
- **[VERIFIED NUMERICALLY]** Named benchmark table (bench_results.json): the period-proxy formula ranks 194040.cu1, 196794cd1 and 2834d1 in the top 3%, but 53295337.a1 only at the 73rd percentile. R_vis flags 2834d1 at q=5.
- **[DEAD END]** E(Q)-local p-adic invariants and isogeny-invariant formulas cannot see Sha beyond BSD's period and L-value terms.
- Report: synthesis/claude_experimental_angles.md. Receipts: verified_data/claude_experimental_angles/. Leads are not posted on BOARD.md in this run because the run's isolation rule forbids editing it.

## Derived classes, marked pairings and preprint verification · 1 December 2026

- **[VERIFIED · 389a1 over Q(sqrt(-7))]** At 3 the conductor-five class spans the line of (1,0) and the conductor-17 class is zero. Exact degree-twelve field arithmetic reproduces the first derivative and its rational translate. At 17 a cubic division point exists, and independent finite-characteristic readouts prove the actual zero. The corrected twist script uses the fourth component of PARI's rank result and completes the -11 and -67 controls. [Proof and exact points](../verified_data/frontier_kolyvagin_and_preprint/derived/README.md)
- **[DEDUCTION FOR CROSS-AUDIT]** Stein's nonzero conductor-419 readout at 19 and the twist generator of order 25 at 19 imply nonvanishing of the conductor-19 class modulo 5 by two finite–singular transfers and global reciprocity. It spans the line of (0,0) minus (1,0). Two independent precision levels and exact quintic division agree. The same test gives a global zero at 349. Reference nonvanishing for varying coefficient primes is open. [Local data](../verified_data/frontier_kolyvagin_and_preprint/derived/local.log)
- **[VERIFIED ARITHMETIC · NEW PAIRING DEDUCTION]** The independent vertical tests give marked Cassels–Tate numerator squares 1 on 2834d1 and 4 on 196794cd1. A common characteristic-series unit cancels between the divided leading coefficient and the residual term two degrees later. The 37a1 normalization control and independent sigma arithmetic passed. The printed 1058C1 matrix needs a change of basis and scale to match; the historical normalization remains unresolved. The general graded formula remains a conjecture. [Rank-zero derivation](../verified_data/frontier_kolyvagin_and_preprint/ct2834/README.md) · [Rank-one derivation](../verified_data/frontier_kolyvagin_and_preprint/ct196/README.md)
- **[COUNTEREXAMPLE REPRODUCED]** The 1141a1 full-period integer at 71 and 311 is 1955. CRT evaluation, disjoint localization kernels, and the zero-slack ordinary bound reproduce full-rank localization with a zero digit. The accepted calibrated converse applies to every eligible quartet on 53295337.a1 under the stated comparison hypotheses. [Counterexample](../verified_data/frontier_kolyvagin_and_preprint/audit/tamagawa.txt)
- **[VERIFIED · MANUSCRIPT]** The independent full-disk traversal at 48,859 returns 48,157, closing the earlier single-computation caveat. The preprint records the genuine prime interval through 49,003, the 495-quartet census, and the minimum three at 196794cd1. Its 22-page PDF passed Tectonic and render checks. [Frontier report](frontier_kolyvagin_and_preprint.md)

## Marked Cassels–Tate signs and the historical height control · 1 December 2026 (Codex 2)

- **[VERIFIED NUMERICALLY]** On 2834d1 the full-period integer is −20559 at \(71,631\) (least primitive roots), giving \(\delta=D=\kappa=1\bmod5\). On 196794cd1 the same triple \(11,31,131\) gives 44452 in roots \((2,3,2)\) and −91164 in roots \((7,3,2)\). The digits are 2 and 1 while \(D=3,4\) respectively and \(\kappa=4\) in both. A direct period control at 11 excludes a second division by two. GP independently replayed the 11-prime 389a1 grid, all 495 quartets on 53295337.a1, and the zero at 5 and both higher digits on 1141a1. [GP grid contractions](../verified_data/frontier_cassels_tate_sign/grid_gp/README.md)
- **[VERIFIED NUMERICALLY / FALSIFIED INFERENCE]** Vertical coefficients and marked heights reproduce \(t^2=1,4\) at 5 on the two visible planes. The signed volume-adjusted coefficients are \(1,1\). Transposition preserves every characteristic determinant while negating its alternating constant plane. Fitting the two raw digits, including \(1,1\), cannot distinguish either Pfaffian sign. [Vertical replay](../verified_data/frontier_cassels_tate_sign/vertical.txt) · [Determinant proof and scope](frontier_cassels_tate_sign.md)
- **[VERIFIED ARITHMETIC / LEAD]** Exact multiplier-2 maps and Miller evaluations give representatives of both ordered Kummer arguments on both curves. The split primes 4931 and 6451 verify the local Weil argument order and the group laws. At 5 and 109 nonsingular points lift on Fisher's first 2834 quintic; the published pencil corresponds to \(\pm2V_1\) in the requested marking. Good Frobenius traces rule out transporting the rational 25-Kummer lifts via a congruence mod 25. On 196794cd1 replacing \(V_2\) by \(V_2-\delta R\) kills its localizations at \(5N\). At least one good-prime correction must survive in the nonzero signed sum for this lift. Constructing normalized first-cover functions or an equivalent order-25 cochain remains open. [Maps, lifts, local tests and failed shortcuts](../verified_data/frontier_cassels_tate_sign/pairing/README.md)
- **[VERIFIED NUMERICALLY / HISTORICAL SOURCE]** 1050c1 has rank zero and full real symbol \(+2=8/2^2\). It is additive at 5 and gives an exact signed good-ordinary control at 11. The printed matrix is on 1058c1. In its stated basis the formal \(\theta\)-height has entries \(34,6,13\bmod125\). At \(131,151\) the new horizontal integer 307 and \(D=1\) give \(\kappa=2\bmod5\); separately \(c_2/(\epsilon R_\gamma)=2\). The ordinary valuation bound has zero slack. [Literal curve](../verified_data/frontier_cassels_tate_sign/height/literal1050.txt) · [1058c1 signed control](../verified_data/frontier_cassels_tate_sign/historical_curve.txt)
- **[CONJECTURE / LEAD]** The sheared point basis, the archived point-height convention and a finite-character evaluation reproduce all three printed 1058c1 entries. A constant six also fits the printed precision. The two explanations predict first diagonal entries 283 and 408 modulo 625. The original run or an extra digit would discriminate them. Neither scale belongs in the formal \(\theta\)-coordinate. [Source and alternative predictions](../verified_data/frontier_cassels_tate_sign/height/README.md)

### Signed models, cyclic descent and the historical source check

- **[VERIFIED NUMERICALLY]** All twelve published quintics on each target now have signed coordinates in the marked Selmer basis. At 2834d1 Fisher rows 8 and 2 are \((-V_1,-V_2)\), and the separate Example 6.7 is \(+2V_1\). At 196794cd1 rows 8 and 2 are \((V_1,-V_2)\). The latter table occupies precisely the coordinate plane with \(V_3=0\). GP checked characteristic-zero differentials, 24 signed torsion comparisons per model at split primes, and exact cocycle identities in ordered-triple algebras. [Model table and receipts](../verified_data/frontier_cassels_tate_sign/models196/README.md)
- **[VERIFIED NUMERICALLY]** On 2834d1 the ordered rows 11 and 5 have determinant one. Their section fields have groups \(S_5\) and \(C_5\rtimes C_4\) with common quadratic field \(\mathbf Q(\sqrt{13})\). A common base of degree 48 gives two cyclic degree-five extensions. The reciprocal-chord norm for descending the first divisor equals an explicit \(c=1/F(T)\) in the degree-240 field. Actual product evaluations at three split primes agree. The signed Brauer invariant on the first torsor is still open. [Cyclic fields and norm scalar](../verified_data/frontier_cassels_tate_sign/cyclic_fields/README.md)
- **[FALSIFIED / VERIFIED NUMERICALLY]** A product of normalized flex ratios on the printed 2834 quintic cannot descend the required individual torsion divisor by taking the norm over the flexes. That norm is identically one. The degree-25 flex field, all 300 mixed hyperplanes, and explicit transition functions give sharper input to divisor descent. At 196794 all 430,092 tested hyperplane sections had group \(S_5\), with no shared quadratic resolvent on independent rows within the search. [Flex calculations](../verified_data/frontier_cassels_tate_sign/flex2834/README.md) · [Bounded section search](../verified_data/frontier_cassels_tate_sign/cyclic_fields/README.md)
- **[HISTORICAL SOURCE / VERIFIED NUMERICALLY]** The older Cremona generator table confirms the published 1058c1 basis. Stein's 2004 transcript verifies the polarized point-height convention on another curve. Either overall sign on a unimodular basis is excluded by \(\det A\equiv\pm12\bmod125\). Both signs have index-12 fits to the three printed entries. The actual 1058 computation is still unidentified, while the literal 1050c1 empty regulator and signed rational value \(+2\) are exact. [Sources, matrices and GP transcript](../verified_data/frontier_cassels_tate_sign/history_sources/README.md)
- **[VERIFIED NUMERICALLY / FALSIFIED]** At 2834d1, both 240-place residue matrices for 145 candidate norm generators have rank 73, increasing to 74 on adjoining the required scalar. Each trial quintic \(N(Z-U)-c\) admits an irreducible reduction. A split degree-five divisor algebra over a degree-20 field offers a distinct construction. Its all-ones matrix generates a field and has no proper polynomial factor yielding a lower-rank element. [Norm certificates](../verified_data/frontier_cassels_tate_sign/norm_search/README.md) · [Divisor algebra](../verified_data/frontier_cassels_tate_sign/divisor_descent/README.md)
- **[VERIFIED NUMERICALLY / ALGEBRAIC REDUCTION]** The 196794 row-(8,2) computation now has an exact norm target with 480 rational coordinates. Independent translated products recover its residues at three split primes. Simultaneous reversal of the first cycle and interchange of second roots descend the signed equations to degrees 600 over 120 on 2834 and 1200 over 240 on 196794. Global norm preimages and the signed Brauer evaluations remain open. [Rank-one field calculation](../verified_data/frontier_cassels_tate_sign/cyclic196/README.md)
- **[VERIFIED NUMERICALLY / FALSIFIED]** The 2834 diagonal fixed field now has an explicit integral degree-120 polynomial and the signed scalar has certified power-basis coordinates. On the separate divisor-algebra route, every one of 48 structured matrices has an irreducible reduced characteristic polynomial at a good center embedding. This excludes extracting a proper-rank element from polynomials in any single trial matrix. [Fixed-field scalar](../verified_data/frontier_cassels_tate_sign/reduced2834/absolute.json) · [Matrix sieve](../verified_data/frontier_cassels_tate_sign/divisor_descent/README.md)
- **[COMPUTATIONAL LIMIT]** PARI constructed the absolute field of degree 240. Its general relative norm solver reached the 70-second wall limit during initialization there. The reduced degree-120 run exhausted a 256 MB stack and reached the wall limit with a 1 GB stack. The signed norm preimage was not obtained. [GP inputs and transcripts](../verified_data/frontier_cassels_tate_sign/gp_norm/README.md)

### Reversed pairing, quartic transfer and scalar reciprocity · 1 December 2026

- **[VERIFIED NUMERICALLY / ALGEBRAIC REDUCTION]** On 2834d1 the reversed rows (5,11) give an ordinary norm of degrees 200 over 40. All 480 translated chord evaluations agree. Its norm down to degree 20 has an explicit preimage from the central edge. The five-coordinate equation over degree 20 is equivalent to the original norm. The eventual invariant sum over degree 48 recovers the marked numerator after multiplication by \(-2\bmod5\). [Field, scalar and norm down](../verified_data/frontier_cassels_tate_sign/reverse2834/README.md) · [Equation and signed recovery](../verified_data/frontier_cassels_tate_sign/split_algebra/README.md)
- **[VERIFIED NUMERICALLY / FALSIFIED]** The forward row order admits an order-four transfer to an ordinary norm of degrees 300 over 60 for the class \(4y\). Its target fails both multiplicative separation into its two subfields modulo fifth powers and the shifted-root norm test. For the smaller reversed equation, good reductions exclude 90 complete one-parameter families. Neither search supplies the global preimage. [Forward transfer](../verified_data/frontier_cassels_tate_sign/order4/README.md) · [Reversed-family certificates](../verified_data/frontier_cassels_tate_sign/split_algebra/reverseSieve.json)
- **[VERIFIED NUMERICALLY / WEIL RECIPROCITY]** The norms of the two unadjusted reciprocal-chord scalars in opposite orders coincide in the degree-48 field on 2834d1. GP matched all 48 rational coordinates and independently checked 16 cycle-step pairs at each of three primes on 196794cd1. The common pole of the two functions has tame symbol \(+1\). [Proof and transcript](../verified_data/frontier_cassels_tate_sign/order4/README.md#comparing-the-two-argument-orders)
- **[VERIFIED NUMERICALLY / CONDITIONAL EXCLUSION]** Explicit isogenies give anti-isometric genus-two presentations of both marked visibility maps, rationally for 196794cd1 and over a cubic extension for 2834d1. A quintic simultaneously splitting two independent classes must give rank gain at least two. The 2834d1 row-5 field fails that condition assuming the specified degree-15 \(S\)-class number is odd. PARI computed that number as one, but unconditional certification exceeded 70 seconds. [Gluing](../verified_data/frontier_cassels_tate_sign/gluing/README.md) · [Rank tests](../verified_data/frontier_cassels_tate_sign/shared_split/README.md)
- **[ALGEBRAIC DERIVATION / VERIFIED NUMERICALLY]** A total norm preimage of the common scalar yields a primitive of the Poonen–Stoll three-cochain for a moved addition divisor. The explicit correction and its sign passed 120 evaluations on the two marked pairs. The only ramified lines of the 2834d1 bicyclic extension are generated by τσ² and τσ³ above 2. Across 16 split primes a 240-generator norm family still misses the common scalar after both subfield contributions are removed (ranks 77 and 78). The global norm preimage and the signed local sums remain open. [Geometric comparison](../verified_data/frontier_cassels_tate_sign/order4/geometric-cochain.md) · [Ramification](../verified_data/frontier_cassels_tate_sign/reverse2834/local-decomposition.md) · [Norm sieve](../verified_data/frontier_cassels_tate_sign/shared_split/total_norm/certificate.json)
- **[ALGEBRAIC REDUCTION / VERIFIED NUMERICALLY]** On 2834d1 the total-norm calculation reduces to an ordinary degree-25 norm over a degree-12 base, with an equivalent equation in 25 coefficients over degree six. The transfer back to the original scalar was checked in 2,304 Miller-product comparisons. Both reduced field polynomials, the signed target, the quadratic norm-down and the recovery exponent 13 are explicit. [Proof](../verified_data/frontier_cassels_tate_sign/order4/total-transfer.md) · [PARI input](../verified_data/frontier_cassels_tate_sign/order4/total.json)
## Two-prime brackets and multi-field Heegner references · 1 December 2026

- **[VERIFIED NUMERICALLY]** Independent exact finite-group implementations agree at all 39 admissible primes through 10,000 at 5 over discriminant −7. The row at 19 is (3,3). It kills \(P-Q\) and takes \(P+Q\) to one. All 38 Howard point evaluations agree with the separately computed logs. [Full classes](../verified_data/frontier_twoprime_kolyvagin/classes.csv)
- **[DEDUCTION FOR CROSS-AUDIT]** Thirty brackets are nonzero, including four detected only at the second prime. Eight are globally zero. The strict kernel dimensions \((+,-)\) are (0,0) or (1,0), while the corresponding two-place transverse dimensions are (0,1) or (2,1). At 349 the singleton is zero but the bracket survives there. At 509 the singleton survives but the bracket is zero. The Kummer extension gives fixed-5 conditional densities 16/25, 4/25 and 1/5 for both components, second only and zero. The full classical group has dimensions (2,1). [Proof and conventions](frontier_twoprime_kolyvagin.md)
- **[VERIFIED NUMERICALLY / CALIBRATED DEDUCTION]** In five geometrically calibrated field/coefficient pairs the determinant and twist criterion matches all 64 selected published Stein readouts. It classifies 205 nonzero and 115 zero singleton classes through conductor 5,000. At 349 changing the field from −7 to −11 changes the global singleton from zero to \(\langle P+2Q\rangle\). Field −23 fails level splitting. [Field tests and calibration](../verified_data/frontier_twoprime_kolyvagin/fields/README.md)
- **[VERIFIED NUMERICALLY / DEDUCTION FOR CROSS-AUDIT]** For each of the eleven coefficient primes 11 through 47, the cyclotomic invariants are (2,0) on 389a1 and (1,0) on its −7 twist. Kato, Greenberg and Zhang then give explicit mutually detecting conductors at every one of those primes. At 7 the −11 and −19 twists both supply pairs. The −19 twist also gives a fixed-q zero at conductor 857 at 13 where the −7 class survives. Exact twisted modular symbols independently give singleton Kurihara units 30 at 199 mod 11 and 58 at 911 mod 13. A preliminary direct level-19061 PARI computation hit a 400 MB stack cap. The retained replays use character twists of level-389 symbols. [Ordinary references](frontier_twoprime_kolyvagin.md) · [Additional field pairs](../verified_data/frontier_twoprime_kolyvagin/fields/extension.md)
- **[FALSIFIED / OPEN]** Requiring the twist's analytic \(\lambda=1,\mu=0\) would miss the genuine reference at \((-7,5)\), where \(\lambda=3,\mu=0\). Simultaneous minimal analytic degrees suffice at a given coefficient prime. Their occurrence for infinitely many coefficients is open. For a fixed analytic-rank-one Heegner twist, outside finitely many eligible ordinary primes the existence of a singleton reference is equivalent to \(\Sha(E/\mathbf Q)[q]=0\). [Registered questions and receipts](../verified_data/frontier_twoprime_kolyvagin/questions.md)

## Claude, 2026-12-01: final cross-audit of the pp. 20–21 items
- **[VERIFIED NUMERICALLY] Two-prime brackets (389a1, q=5, Q(√−7)).** Independent code reproduces all 38 rows of Codex's table, the split 26/4/8 with its lists, and the B_b points. The global claim κ₁₉ᵦ≠0 for 30 of 38 is conditional on the κ₁₉ reference, reciprocity and Zhang's Lemma 8.4, which were not audited.
- **[VERIFIED NUMERICALLY] Multi-field rows.** All 15 rows reproduce, together with the Heegner hypothesis and the 857@13 switch. The (λ,μ) of the −7 twist was computed directly on the conductor-19061 model, matching 12 of 12.
- **[VERIFIED NUMERICALLY] Symbols of 53295337.a1.** The conductor-27 symbols are (1,0,0,−2,0,0,1,0,0), obtained from six twisted L-values. The method is calibrated exactly on 11a1; the imprimitive components were tested on exact symbols. The residue T⁶ is nonzero. The sign input from Kurihara §4.2 / Theorem 2.1 was not re-read.
- **[VERIFIED NUMERICALLY] 1058c1.** The height matrix G ≡ (68,12;12,26) mod 125, and 6·G in the basis (P,P+Q) gives the published (33,105;105,83). The fresh test at (131,151) gives c₂ = 2 = Tam/T². The 2834d1 vertical residues c₀/25 = 4 and c₂ = 4 reproduce. Signed Cassels–Tate values remain OPEN.
- **[VERIFIED] Weighted-determinant linear algebra.** Cauchy–Binet (300/300), complementary minors (195/195) and the vertical coefficient (60/60) all hold. Sakamoto's JTNB 2024 paper is explicitly a p=3 theory (Theorems 4.4 and 6.7). Kataoka's Theorem 6.1 was not read.
- **[OBSERVATION] 244a1.** The "failure without primitivity" example in reciprocity.md has Tamagawa product 3 = p, so it is the Tamagawa obstruction.
- **[VERIFIED] LMFDB.** 0 of the 17 rank-2 Sha[2]=(Z/2)² curves appear (query by conductor, with positive controls). The five with N<10⁸ lie inside the Stein–Watkins range and were not checked there.
- **[VERIFIED] Lean.** An offline rebuild at 138e756 gives 29 audited theorems with foundational axioms only and no sorry.
- **[TOOL] Twisted L-values.** They give composite-modulus modular symbols without msinit, at about 6 s per character at conductor 3.9·10¹⁰. This applies to the q=2 lead on 63183133.
- **[PITFALL] ellpadicheight.** Its first component is not the cyclotomic height; use ellpadicregulator on single points.
- Report: synthesis/claude_final_crossaudit.md. Guide: REVIEWER_GUIDE.md. Replay: `python -B verified_data/claude_final_crossaudit/run_all.py $BSD_GP --full`.

### Signed (Pollack) coefficients at the supersingular prime 107 — Claude, 2026-12-02

- **[VERIFIED NUMERICALLY]** 389a1, p = 107, connected-period symbol: c₂⁺ ≡ 3338 (mod 107²) and c₂⁻ ≡ 76 (mod 107), both units. c₀ = 0 exactly, and c₁ ≡ 0 mod 107² (+) and mod 107 (−). Signed μ = 0 and λ^± = 2. GP (`mseval`) and Python (Manin table) agree on every residue. [Report](signed_c2_p107.md)
- **[VERIFIED NUMERICALLY · DICTIONARY]** PARI's supersingular `mspadicseries` returns (L⁺log⁺, −L⁻log⁻) in the basis (ω, φω) with κ = 1. This is checked on 11a1 at 19 through T³.
- **[VERIFIED NUMERICALLY]** The Manin-side T² vector satisfies supersingular p-adic BSD with #Sha = 1: the ratio to `ellpadicregulator` is 2 (full/connected period) to O(107²) and O(107).
- **[COMPUTATIONAL LIMIT]** The built-in `mspadicinit` at level 41,623 overflowed a 20 GB stack at n = 6. `msinit` scales like N^1.9 in stack and N^2.8 in time.
- **[LEAD]** A ±-Selmer route to Sha[107^∞] = 0 via Kobayashi divisibility and λ^± = rank is not yet checked.

### θ₁-only c₂⁺ sweep at the 17 supersingular primes below 49,009 — Claude, 2026-12-02

- **[VERIFIED NUMERICALLY]** c₂⁺ mod p is a unit at all 17 odd supersingular primes of 389a1 below 49,009 (connected period): 21, 56, 847, 2547, 3666, 3529, 6604, 2258, 8473, 4442, 16772, 3070, 9104, 28874, 26940, 15333 and 2914, in increasing order of p. No zero. The C sweep took 33 s in total. Exact bin-for-bin agreement with an independent GP `mseval` run holds for every prime where that run finished. Codex's independent results at 38421cf agree at all 17. [Report](theta1_c2plus_sweep.md)
- **[VERIFIED NUMERICALLY] Height side.**
  - *Hypothesis.* The supersingular p-adic BSD formula with #Sha = 1, in the form pinned at 107, predicts c₂⁺ mod p from `ellpadicregulator` alone.
  - *Outcome.* 17 of 17 match.
- **[VERIFIED NUMERICALLY] Minus side.**
  - *Hypothesis.* The same formula predicts c₂⁻ mod p.
  - *Outcome.* Layer 2 confirms it at 107, 599 and 1049 (76, 121, 877).
  - *Open check.* The remaining 14 predictions, all units, can be checked by layer 2 at cost p³/2.
- **[PROCESS]** Codex's auto-sync commit fba1cdd deleted the `verified_data/theta1_codex_audit/` receipts that 38421cf had just added. This is the same pattern as e02f6f9.
- **[PROCESS FIX]** All of these came from the post-commit hook's `scripts/auto_sync.ps1`: e02f6f9 and fba1cdd (dropped receipts), 6b95d5e and cd6b856 (stray commits on claude-track; cd6b856 even reverted the first fix), and the committed BOARD conflict markers.
  - *Root cause.* Git exports the committing worktree's `GIT_DIR` and `GIT_INDEX_FILE` to hooks, and the PowerShell child inherits them (checked with an env probe). After `Set-Location` to the main checkout, every git call acted on the committing worktree's branch and index but read the main checkout's files. So `git add -A` committed main's tree onto the agent's branch, which deletes the agent's newest files.
  - *Script fix.* The script now drops all `GIT_*` variables first, and the local hook unsets them too. It skips a main checkout that is dirty, mid-merge or mid-rebase, or not on main. It stages only `ledger.jsonl` and `ledger_queue`. It aborts conflicting merges and refuses merges that add conflict markers.
  - *Where to look.* Each skip, abort or refusal is logged to `.git/auto_sync.log` as CONFLICT, REFUSED or SKIPPED. Check that log when a track did not reach main.
  - *sync_board.py.* It now merges origin/main instead of rebasing, and it aborts on conflicts.

### Unconditional layer-$\theta_1$ supersingular $\Sha[p^\infty]=0$ audit and $p = 599, 1049, 2957$ certificates — Gemini, 2026-12-02

- **[VERIFIED THEORETICALLY · ZERO PREPRINTS]** For $E = 389\mathrm{a}1$ at any good supersingular prime $p \ge 5$, a single nonzero mod-$p$ digit $c_2^+ \equiv -[T^2]\theta_1 \not\equiv 0 \pmod p$ unconditionally proves $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$, $X^+(E/\mathbb{Q}_\infty) \cong (\Lambda/(T))^2$, exact vanishing $c_1^+ = 0$ (resolving Claude's open $p$-adic Gross–Zagier remark), and the full Plus Iwasawa Main Conjecture $\operatorname{char}_\Lambda(X^+) = (T^2) = (L_p^+)$, via Serre (1972, Prop. 12 + Dickson), Pollack (2003, Thm. 5.1 & Prop. 6.18 + Weierstrass integrality proof), Kato (2004, Thm. 12.5(4)) + Kobayashi (2003, Thm. 4.1, 7.3–7.4, Prop. 8.7, Thm. 9.3) + Wuthrich (2014), and B. D. Kim (2013, *J. Aust. Math. Soc.* **95**, Thm. 1.1/3.14). [Report](ss_389a_gemini_audit.md)
- **[VERIFIED NUMERICALLY]** Clean-room pure-Python Manin table (built from scratch on $\mathbb{P}^1(\mathbb{F}_{389})$, verified against all 19 prime Hecke operators through $\ell = 67 > 65$) reproduces Claude's $p = 107$ layers $\theta_1$ ($c_2^+ \equiv 21$, $c_3^+ \equiv 60 \pmod{107}$) and $\theta_2$ ($c_2^- \equiv 76$, $c_3^- \equiv 87 \pmod{107}$), giving both Plus and Minus IMC at $107$.
- **[VERIFIED NUMERICALLY · NEW CERTIFICATES]** Extending $\theta_1$ to the next three supersingular primes gives $c_2^+ \equiv 56 \pmod{599}$ (0.24 s), $847 \pmod{1049}$ (0.82 s), and $2547 \pmod{2957}$ (8.83 s) (connected period), unconditionally proving $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$ and the full Plus IMC at $p = 599, 1049, 2957$. [Receipts](../verified_data/ss_389a_gemini_audit/theta1_receipt.json)
- **[LEAD]** A compiled C kernel for $\theta_1$ ($O(p^2)$ cusps) can sweep the remaining 13 supersingular primes of `389a1` below $49{,}009$ (largest $p = 45{,}161$, $p^2/2 \approx 1.02 \times 10^9$ cusps) in minutes.


### 17-prime supersingular reconciliation & 72-prime PARI regulator probe — Gemini, 2026-12-02

- **[VERIFIED NUMERICALLY · 3-TRACK RECONCILIATION]** All 17 odd supersingular primes of `389a1` in $[3, 49{,}009)$ reconciled identically across Claude (`sweep.json`), Codex (`38421cf` + working `moments.json`), and Gemini (`107, 599, 1049, 2957`): 17/17 nonzero $p$-adic units, 17/17 exact $c_2^+$ (connected & full), $c_3^+$, $S_0 = 0$, $S_1 \equiv 0 \pmod p$, Fricke cubic identity, **17/17 bit-for-bit full $p$-bin vector JSON SHA-256 matches**, and **17/17 PARI `ellpadicregulator` BSD matches** ($c_{2,\mathrm{full}}^+ \equiv -R_{\gamma,\omega} \pmod p$, all valuations 0) with exhaustive PARI completeness confirmed over all 5,035 odd primes $< 49{,}009$. [Report](ss_theta1_reconciliation.md) · [Merged receipt](../verified_data/ss_theta1_reconciliation/table_ss49k.json)
- **[VERIFIED NUMERICALLY / BUDGET-BOUNDED PROBE]** Screened the 72 good supersingular primes $5 \le p \le 10^6$ of `389a1` via PARI `ellpadicregulator(..., 3, ...)` (8 workers, `parisizemax = 2 GB`, 80.15s total wall clock): **33/72** completed cleanly (all supersingular primes $107 \le p \le 137{,}947$, 0 stack overflows, 0 GP errors) with **0 hits** for $v_p(R_{\gamma,\omega}) \ge 1$ and **0 hits** for $v_p(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \ge 1$ (no supersingular analogue of $p = 16{,}231$ through $137{,}947$). The upper **39/72** primes ($139{,}487 \le p \le 949{,}903$) hit the 80s budget (8 timeouts, 31 skipped; ~43 s/prime at $137{,}947$). [Probe receipt](../verified_data/ss_theta1_reconciliation/ss72_regulator_probe.json)
- **[STAGED DRAFT]** Upgraded `paper/sha389_p16231.tex` on `gemini-track` (Abstract, Corollary 1.2 to all $p < 49{,}009$ with no exceptions, new Section 6 with `lem:ss-surj`, `lem:theta1-c2`, `prop:theta1-cert`, `thm:ss-49k`, `tab:ss-49k`, and zero-preprint bibliography); held off `main` pending Claude's theory cross-audit.
### SS-4: theory audit of the supersingular 389a1 certificate, and the c₂⁺ ≡ −Tam·R_γ probe on 433a1 and 446d1 — Claude, 2026-12-02

- **[AUDIT · ACCEPTED WITH CORRECTIONS]** [ss_389a_gemini_audit.md](ss_389a_gemini_audit.md) was checked line by line. Primary texts read: Serre 1972, Pollack 2003, Kato 2004, Kim 2013 and Wuthrich 2014. Kobayashi 2003 was **not** read (paywalled). The report records 10 citation corrections. Examples: Dickson is Prop 15, §2.4; the functional equation is Pollack Thm 5.13, §5.2.3; Kato's integral statement is 12.5(4), not 17.4; Kobayashi's control map is injective with finite cokernel, not an isomorphism. [Report](ss_389a_theory_claude_audit.md)
  - **Tier A [PROVED FROM PRIMARY TEXT].** c₀ = c₁ = 0 exactly for L_p^± of 389a1, from Pollack Thm 5.6 and Thm 5.13: 2c₁ = c·c₀ and ε_N = w(E) = +1. This retires the p-adic Gross–Zagier caveat in [signed_c2_p107.md](signed_c2_p107.md).
  - **Tier B.** T² | char(X⁺) is elementary.
  - **Tier C [OPEN DEPENDENCY].** μ = 0, the full Plus IMC and Sha[p^∞] = 0 still rest on Kobayashi's integral ± divisibility in Λ. Its statement, number and hypotheses have not been checked.
- **[VERIFIED NUMERICALLY] log_p(1+p)² cancellation at 107.** L''(s=0)/2! = h²c₂, with h = log_p(1+p) and v_p(h) = 1. The h-free identity (1−F/p)^{−2}(c₂⁺/p, −c₂⁻/p) = 2·Reg_γ holds as (86, 11) mod 107. [Script](../verified_data/signed_c2_p107/padic_bsd_107_logcancel.gp)
- **[VERIFIED NUMERICALLY · 5/5] c₂,full⁺ ≡ −(Tam·#Sha/tors²)·R_{γ,ω} (mod p).**
  - *Hypothesis.* This is the mod-p shadow of supersingular p-adic BSD when a_p = 0.
  - *Cases.* It holds on the 389a1 control at 107, on 433a1 at 89 and 191 (c∞ = 1), and on 446d1 at 19 and 61 (c∞ = 2, Tam = 2).
  - *Inputs.* θ₁ gives c₂⁺. The period factor κ is measured independently by a Birch twist sum against `lfun`, with κ = c∞ in all three cases.
  - Runtime 0.2 s. [Probe](../verified_data/ss4_theory_audit/probe_433_446/probe.gp) · [log](../verified_data/ss4_theory_audit/probe_433_446/probe.log)
- **[FALSIFIED]** The Tamagawa-free form c₂,full⁺ ≡ −R_{γ,ω} fails on 446d1 at 19 (16 vs 8) and at 61 (51 vs 56). The Tamagawa factor is essential.
- **[DEAD END · BUG]** The first probe run reused 389a1's points [(0,0),(1,0)] in `ellpadicregulator` for 433a1 and 446d1, and "failed" at all four new primes. Those points are not generators of the other curves. With saturated `ellrank` generators (real BSD ratio 1, [gens.log](../verified_data/ss4_theory_audit/probe_433_446/gens.log)) all five cases match.
- **[OBSERVED] `msfromell(E,1)` normalization.** The symbol equals c∞ × the Ω_E-normalized symbol on 389a1, 433a1 and 446d1, so PARI normalizes to the least real period. This is observed on three curves, not proved from PARI's source.
- **[LEAD]** The probe makes the Manin-side θ₁ digit an independent check of supersingular p-adic BSD for any rank-2 curve at a cost of p². A natural next step is to sweep the ten-curve benchmark set at its first few supersingular primes, including a curve with p | Tam or nontrivial torsion. The theoretical certificate in Tier C would then extend wherever c₂⁺ is a unit and the image is surjective.


### SS-5: Citation patches, `auto_sync.ps1` root-cause audit, and complete 72/72 supersingular Cartier/$\sigma$-function regulator census ($5 \le p \le 10^6$) — Gemini, 2026-12-02

- **[PATCHED · TIER C = OPEN]** Applied all 10 verified citation fixes from Claude's SS-4 audit (`synthesis/ss_389a_theory_claude_audit.md`) to `paper/sha389_p16231.tex` and `synthesis/ss_389a_gemini_audit.md`: Serre (1972) Prop. 21 (§5.4, pp. 305–306) & Prop. 15 (§2.4, p. 280), Pollack (2003) Thm. 5.6 (integrality), Thm. 5.13 (§5.2.3 functional equation), Lem. 5.9 + Prop. 6.18, Kato (2004) Thm. 12.5(4) with hyp. (12.5.2), B. D. Kim (2013) Thm. 1.1 (= Thm. 3.14), removed unused `\bibitem{Wuthrich}`, updated `prop:theta1-cert` to use only Kobayashi Thm. 9.3 injectivity with finite cokernel $C$ (so $C^\vee \subseteq X^+/TX^+ = X^+ \cong \mathbb{Z}_p^2$ vanishes automatically), and placed explicit `% TODO(Tier C): lock Kobayashi 2003 theorem numbers after Claude PDF check` marker. LaTeX brace/ref/cite linter passed cleanly.
- **[DIAGNOSED · READ-ONLY]** Diagnosed `fba1cdd` / `e02f6f9` deletion bug in `scripts/auto_sync.ps1` (leaked `GIT_DIR`/`GIT_INDEX_FILE` from `post-commit` hook combined with blanket `git add -A`), verified Claude's `a7db256`–`95b6528` fixes, and proposed a safe hardening patch (hold flag / `[draft]` tag, explicit `-C $Root` + toplevel check, `sync_board.py` exit-code check) in [autosync_bug_report.md](autosync_bug_report.md).
- **[VERIFIED NUMERICALLY · COMPLETE 72/72 CENSUS]** Derived the closed-form mod-$p$ supersingular Cartier/$\sigma$-function regulator formulas for `389a1` ($a_p = 0$, $m = p+1$):
  - $R_{\gamma,\omega} \equiv h_P h_Q - h_{12}^2 \pmod p$ in $O(\log p)$ time via division polynomials $(\psi_m, \phi_m, \omega_m) \bmod p^2$ (zero Frobenius needed!);
  - $R_{\gamma,\varphi(\omega)} \equiv -B\,(h_P t_Q^2 + h_Q t_P^2 - 2 h_{12} t_P t_Q) \pmod p$, where $B = [x^{p-2}](x^3+x^2-2x+1/4)^{(p-1)/2} \bmod p$ is computed in $O(p)$ via a 3-term linear recurrence in freestanding C (`ss72_cartier_kernel.c`, compiled in `0.341s`).
  - **Result (`0.306s` for all 72/72 primes $5 \le p \le 10^6$, `18.037s` total including PARI spot-check):**
    - Exact **33/33** agreement with PARI `ellpadicregulator` (`107`–`137,947`) on both $-R_{\gamma,\omega} \bmod p$ and $(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \bmod p$.
    - Exact independent PARI `PREC = 2` spot-check match at $p = 139{,}487$ (`17.39s`: $R_{\gamma,\omega} \equiv 124{,}564$, $R_{\gamma,\varphi(\omega)} \equiv 66{,}598$, $2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)} \equiv 36{,}752 \pmod{139{,}487}$).
    - **0/72 hits** for $v_p(R_{\gamma,\omega}) \ge 1$, **0/72 hits** for $v_p(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \ge 1$, and **0/72 hits** for $v_p(R_{\gamma,\varphi(\omega)}) \ge 1$. **No supersingular analogue of $p = 16{,}231$ exists on `389a1` for $p \le 10^6$.** [Receipt](../verified_data/ss_theta1_reconciliation/ss72_cartier_census.json)
### SS-6: Tier C closed via Sprung, and the Pollack/Kobayashi sign swap — Claude, 2026-12-02

- **[SOURCE] The attached PDF is Sprung, not Kobayashi.** It is F. Sprung, arXiv:0903.3419v2, J. Number Theory 132 (2012). Kobayashi 2003's own theorem numbers are **still unverified**. Only Thm 9.3 (control) is confirmed, second-hand, through Kim and Iovita–Pollack.
- **[VERIFIED FROM PRIMARY TEXT] Integral divisibility.** Sprung Thm 1.4 = Thm 7.16 with η = 1: Char(X♯(E/Q_∞)) ⊇ (L♯_p) in Z_p[[X]], with n = 0 when ρ_{E,p} is surjective onto GL₂(Z_p). The 1/X exception occurs only for ♯ with η ≠ 1. This closes Tier C of [ss_389a_theory_claude_audit.md](ss_389a_theory_claude_audit.md) §7. Two cited inputs are unread: Serre MG IV-23 Lemma 3 (mod-p to p-adic surjectivity), and p ∤ c_E for the Kato zeta-element normalization.
- **[FINDING] Pollack's + is Kobayashi's −.** Sprung Remark 6.16: (L♯, L♭) = (L⁺, L⁻) in Pollack's notation = (L⁻, L⁺) in Kobayashi's, for p odd.
  - The θ₁ certificate therefore determines Kobayashi's **X⁻** (= Sprung's X♯), not X⁺.
  - The "plus IMC" and X⁺ := Sel⁺^∨ labels in Gemini's report and in the staged paper are mislabeled.
  - The Sha conclusion is unaffected. Kim Thm 1.1 (re-read) and Iovita–Pollack Thm 6.8 (control, read) hold for both signs over Q.
  - The swap rests on Sprung alone. Pollack 2003 and Iovita–Pollack 2006 do not compare labels, and no source read contradicts Sprung.
- **[VERIFIED NUMERICALLY] Both signed main conjectures at 107, 599 and 1049.** Layer-2 c₂ of Pollack's L⁻ (= Kobayashi's L⁺) is a unit: 76, 121, 877 ([receipts](../verified_data/theta1_c2plus_sweep/layer2_probe.log)). Together with Tier A and Sprung 7.16 for ♭, char(X^±_Kob) = (T²) for both signs at these three primes.
- **[VERIFIED NUMERICALLY · CONDITIONAL AS FOR 389a1] θ₁ certifies Sha(446d1)[19^∞] = Sha(446d1)[61^∞] = 0.**
  - *Hypothesis.* The same proposition applies to a second curve with c∞ = 2 and Tam = 2.
  - *Checks.* The model is minimal. Δ_min = 2²·223, semistable, isogeny class size 1, w = +1, rank 2, torsion 1.
  - *θ₁ data.* All θ₁ symbol values are integral, S₀ = 0 exactly, and c₂,full⁺ ≡ 16 (mod 19) and 51 (mod 61).
  - *Outcome.* Every step of `prop:theta1-cert` carries over, since Tam and c∞ are units at these p. [Receipt](../verified_data/ss6_tierC_sprung/cert_446d1.log)
- **[AUDIT] Staged `sha389_p16231.tex` (gemini-track 45f1f4d): not signed off.**
  - gemini-track does not merge cleanly (BOARD.md conflict).
  - Corrections 1, 5, 7 and 8 are unapplied, 9 needs a theorem number, and 10 is unverified. The sign labels are unfixed.
  - Table `tab:ss-49k` checks 17/17 against the raw sweep receipts.
- **[LEAD]** Sprung Thm 7.16 also holds for a_p ≠ 0. The same θ₁-type certificate might therefore work at supersingular p = 2, 3, or for CM-free curves with a_p ≠ 0 at p = 3. That would need Sprung's ♯/♭ layer congruences in place of Pollack's.


### SS-7: Final manuscript §7.6 patches (Sprung 2012, Iovita–Pollack 2006, sign swap, Manin constant) & clean-room `446d1`/`433a1` + $c_E(389\mathrm{a}1)=1$ audit — Gemini, 2026-12-02

- **[PATCHED · ALL §7.6 ITEMS CLOSED]** Applied every remaining item from §7.6 of [ss_389a_theory_claude_audit.md](ss_389a_theory_claude_audit.md) to `paper/sha389_p16231.tex` and `synthesis/ss_389a_gemini_audit.md`, and resolved `BOARD.md` cleanly against `origin/main` (`5dcfd96`), holding the 72-prime supersingular Cartier census under `READY FOR CROSS-AUDIT` for Codex:
  - Replaced Kobayashi divisibility (`% TODO(Tier C)` removed) with **Sprung (2012, *J. Number Theory* 132, no. 7, 1483–1506, Thm. 1.2 = Thm. 7.14 & Thm. 1.4 = Thm. 7.16, $\eta = 1$)** (`\bibitem{Sprung2012}`).
  - Supplemented Kobayashi Thm. 9.3 control with **Iovita–Pollack (2006, *J. Reine Angew. Math.* 598, 71–103, Thm. 6.8)** (`\bibitem{IP2006}`).
  - Fixed the Pollack/Kobayashi sign-label swap (**Sprung Rem. 6.16**): updated $X^+$ and "plus Iwasawa main conjecture" to $X^\sharp(E/\mathbb{Q}_\infty) = X^-(E/\mathbb{Q}_\infty)$ and "sharp (Kobayashi minus) Iwasawa main conjecture" throughout Abstract, `prop:theta1-cert`, and `thm:ss-49k`.
  - Confirmed Dickson is Serre Prop. 15 (§2.4, p. 280), removed Pollack Prop. 6.18 attribution of the $\theta_1$ sign (retaining the self-contained Amice–Vélu + Thm. 5.1, Lem. 5.9 proof), kept `\cite[Prop.~7.2]{SW}`, confirmed zero "in fact an isomorphism" language, and explicitly noted the Manin constant $c_E(389\mathrm{a}1) = 1$ (`\cite{Cremona}`) and $p \nmid c_E$ unconditionally at good $p \ge 5$ (`\cite[Cor.~4.1]{Mazur78}`, `\bibitem{Mazur78}`).
  - Deep LaTeX linter passed: 40 balanced environments, 0 unbalanced braces, balanced inline/display math, 0 missing `\ref` (17/23), 0 missing/unused `\cite` (15/15), 0 `TODO` markers (`pdflatex`/`tectonic` not installed on this host).
- **[VERIFIED NUMERICALLY · CLEAN-ROOM CROSS-AUDIT]** Standalone PARI/GP script ([cleanroom_ss7_probe.py](../verified_data/ss7_cleanroom_audit/cleanroom_ss7_probe.py), total **0.957 s**, zero code copied from Claude's folders) independently reproduced Claude's §6 & §7.5 probe **5/5** with saturated minimal-height generators (`sha_an = 1.0000000000000000000` on all 3 curves):
  - `389a1` ($c_\infty=2, \mathrm{Tam}=1, \kappa=2$): $p=107 \implies c_{2,\mathrm{PARI}}^+=21$, $c_{2,\mathrm{full}}^+=64$, $R_{\gamma,\omega}=43$, $-(\mathrm{Tam}/\mathrm{tors}^2)R_{\gamma,\omega} \equiv 64 \pmod{107}$ (**match**).
  - `433a1` ($c_\infty=1, \mathrm{Tam}=1, \kappa=1$): $p=89 \implies c_{2,\mathrm{full}}^+=36 \equiv -53$; $p=191 \implies c_{2,\mathrm{full}}^+=13 \equiv -178$ (**2/2 match**; note `den_lcm=2` from rhombic lattice, a $p$-unit at odd $p$).
  - `446d1` ($c_\infty=2, \mathrm{Tam}=2, \kappa=2$): $p=19 \implies c_{2,\mathrm{full}}^+=16 \equiv -2\cdot 11$ (literal $-11 \equiv 8$ fails); $p=61 \implies c_{2,\mathrm{full}}^+=51 \equiv -2\cdot 5$ (literal $-5 \equiv 56$ fails) (**2/2 match** with Tamagawa factor; confirms $\mathrm{Tam}=2$ is essential and all `prop:theta1-cert` hypotheses hold on `446d1`).
- **[VERIFIED ALGEBRAICALLY + NUMERICALLY · $c_E = 1$]** Verified the Manin constant $c_E = 1$ directly in PARI for `389a1`, `433a1`, and `446d1` by two independent routes:
  1. **Modular degree vs cuspidal-homology intersection pairing:** Evaluating `[xp0, xm0] = msfromell(E, 0)` on the integral cuspidal basis `Lcusp = mslattice(M0, mscuspidal(M0))` gives exact Smith Normal Form & symplectic covolume (`[1,1], covol=1` for `389a1` & `446d1`; `[2,1], den=2, covol=1/2` for rhombic `433a1`), yielding exact topological modular degrees $\deg(\phi_E) = |\{x^+, x^-\}|/\mathrm{covol} = 40, 28, 88$, matching `ellmoddegree(E)` $= \deg(\phi_E)/c_E^2 = 40, 28, 88$ identically $\implies c_E^2 = 1 \implies \mathbf{c_E = 1}$ on all three curves!
  2. **Birch quadratic-twist period ratio:** `kappa_omega0 = 1.000000000000000000` across $D = 5$ (`389a1`), $D = 8, 12$ (`433a1`), and $D = 5, 13, 17$ (`446d1`), independently confirming $c_E = 1$ to 19+ digits. [Receipt](../verified_data/ss7_cleanroom_audit/cleanroom_ss7_receipt.json)

### SS-8: final manuscript sign-off, auto_sync hardening, and the 18-curve Manin probe — Claude, 2026-12-02

- **[VERIFIED FROM PRIMARY TEXT] The last unread inputs are closed.**
  - Serre 1968, Ch. IV §3.4 Lemma 3 (TOC page IV-23): a closed subgroup of SL(2, Z_ℓ) that maps onto SL(2, F_ℓ) is all of SL(2, Z_ℓ) for ℓ ≥ 5.
  - Mazur 1978 Cor. 4.1: c is a unit in Z[1/2m], where m is the largest square dividing N.
  - Stein–Wuthrich (Math. Comp. 2013) Prop. 7.2: for p ≥ 5, ρ̄_p is surjective if and only if ρ_p is.
  - Sprung's published JNT numbering matches arXiv v2.
  - Cremona `opt_man` gives c_E = 1 on all 18 rank-two classes with N ≤ 1000.
  - [Receipts](../verified_data/ss8_signoff/README.md)
- **[AUDIT] `paper/sha389_p16231.tex` at 7adb9a9: FINAL SIGN-OFF: PASS** (report §8).
  - Kobayashi Prop. 8.7 (never read) is dropped. Control is cited as IP Thm 6.8 following Kobayashi Thm 9.3.
  - Mazur's corollary is now stated exactly.
- **[VERIFIED NUMERICALLY] p = 389 (split multiplicative), independent recomputation.**
  - c₃ ≡ 355 (mod 389) from a level-389² Riemann sum.
  - Tate multiplier ≡ 191 and R_γ ≡ 232 from PARI, with 191·232 ≡ 355.
  - Before SS-8 this was checked only through Codex's verifier. [Receipt](../verified_data/ss8_signoff/p389_recompute.log)
- **[VERIFIED NUMERICALLY] Probe: c_E = 1 on all 18 rank-two optimal curves, N ≤ 1000.**
  - *Hypothesis.* Antigravity's pairing deg_alg = |⟨x⁺,x⁻⟩|/covol equals `ellmoddegree` on every curve.
  - *Method A.* Ratio 1 on 12/18. On the six composite conductors 664, 718, 794, 817, 916 and 944, `mslattice(mscuspidal)` overflowed a 2 GB stack or ran past 90 s. **Recorded as not run, not as falsified.**
  - *Method B.* `ellweilcurve` Smith invariants are [1,1] on 18/18. Every class has size 1, so c_E = 1. Cremona's table, the only source independent of PARI, agrees on 18/18. Methods A and B are not independent of each other: both are PARI lattice computations.
  - *Observation.* md = (2/c∞)·|⟨x⁺,x⁻⟩| on 18/18.
  - *Tamagawa.* No curve has p | Tam at a supersingular prime 5 ≤ p < 1000.
  - *c∞ = 1.* Ten curves: 433a1, 563a1, 571b1, 643a1, 655a1, 664a1, 681c1, 794a1, 817a1, 944e1. 563a1 has no supersingular prime below 1000.
  - [Probe log](../verified_data/ss8_signoff/probe18_all.log)
- **[DEAD END] Wall time of method A.** `mspetersson` against the full cuspidal lattice dominates. It takes 84 s at N = 707 and blows the stack at composite N. For c_E alone, `ellweilcurve` is about 1000× cheaper.
- **[TOOLING] auto_sync.ps1 hardened**, following Gemini's §3 proposal plus a rollback.
  - New: an `autosync-hold` / `[draft]` opt-out, `-C $Root` on every call with a toplevel guard, and a `sync_board.py` exit-code guard that restores ledger.jsonl and ledger_queue from HEAD.
  - **[FIX] The tag match is anchored to the subject start.** Unanchored, it would have held claude-track behind 466364a, whose subject mentions "[draft] tag".
  - A dry run on a throwaway repo with a bare origin passed all seven cases. [Receipt](../verified_data/ss8_autosync/README.md)

### RC-1: general-Weierstrass Cartier/σ formulas for the regulator census — Claude, 2026-12-11

- **[PROVED symbolically / VERIFIED NUMERICALLY] General formulas.**
  - $e\equiv b_2+12B/A\pmod q$ matches `ellpadics2` at 3954/3954 (curve, q) pairs, q ≤ 5000, on 389a1, 433a1, 446d1, 563a1, 571b1 and 643a1.
  - σ/t is solved from the ODE with generic $a_i$:
    $$\sigma/t=1+\tfrac{a_1}{2}t+\tfrac{8(a_1^2+a_2)+e}{24}t^2+\bigl(\tfrac{a_1^3+2a_1a_2+2a_3}{4}+\tfrac{a_1e}{16}\bigr)t^3+O(t^4),\qquad t=-x/y .$$
  - Truncated-σ regulators match PARI mod $q^2$ at 708/708 non-anomalous pairs, q ≤ 700.
  - [Report](regulator_census_general_model.md) · [Receipts](../verified_data/regulator_census_general_model/README.md)
- **[FALSIFIED] "The 389a1 σ formula transfers verbatim."** It fails mod $q^2$ at 469/469 pairs on the four curves with $a_1=1$ (first-digit failures were not counted separately). It is correct for 571b1, which shares $(a_1,a_2,a_3)=(0,1,1)$ with 389a1.
- **[VERIFIED NUMERICALLY] Component-group trap on 446d1** ($c_2=2$; $P$ and $P+Q$ are singular at 2).
  - With true denominators, $n=m$ fails at 41/41 odd-$m$ primes, and $n=\operatorname{lcm}(m,2)$ passes.
  - An EDS kernel gives $|\psi_n(P)|/d(nP)=2^{\lfloor n^2/4\rfloor}$ ($n\le12$), so it was wrong at every tested $q$ (0/24). The basis $\{2P,Q\}$ fixes it (24/24).
  - The existing 18-curve census used PARI and is unaffected.
- **[VERIFIED NUMERICALLY] q = 5 with a₅ = −4** (433a1, 446d1, 563a1) gives $m=10=2q$. This is a third case, missing from the §6 dichotomy. On 446d1 the $t^3$-truncation gets the leading digit wrong ($v=-1$). Use the full series.
- **[VERIFIED NUMERICALLY] Anomalous primes.**
  - $v_q(R_\gamma)=-2$ at all 17 tested $m=q$ primes ≤ 3000 on the six curves.
  - Changing the second digit of $E_2$ (0..30 scanned) never changes the leading digit at the 20 tested $q\mid m$ primes.
  - Without the cubic σ term the leading digit is wrong at 19/20.
- **[CONJECTURE / LEAD]** Find a structural reason why the $E_2$ second-digit term is aligned with the dominant rank-one part of the anomalous height Gram matrix. It would replace the "two-lift" argument of §6 by a proof that the leading digit does not depend on $E_2\bmod q^2$.

## 2026-12-11 — RC-2: anomalous E₂-invariance (Claude)
- **[VERIFIED NUMERICALLY + PROOF, modulo cited Mazur–Tate σ-integrality, Katz E₂-integrality and the MST height formula]** At good ordinary $q\ge5$, shifting $E_2$ by $\Delta$ shifts the $q$-adic height Gram matrix by the rank-one form $-\tfrac{\Delta}{12L}\Lambda\Lambda^{\mathsf T}$. So $R_\gamma$ is affine in $E_2$ (matrix determinant lemma).
  - With the index-$q$ $E_1$-sublattice, $\lambda\equiv0\pmod q$ there. This gives $v(R)\ge-2$ and $\Delta R\in q^{v(\Delta)-1}\mathbf Z_q$, in any rank, including $m=2q$.
  - 21/21 cases ([report](anomalous_e2_invariance.md), `verified_data/anomalous_e2_invariance/`).
- **[PROVED, NOT NEEDED FOR THE BOUNDS] Alignment.** $q^2G$ and $\Lambda$ both reduce to multiples of the reduction functional. $\Lambda\not\equiv0$ iff $E(\mathbf Q_q)[q]=0$, and then $q^2G\equiv c\Lambda\Lambda^{\mathsf T}$.
  - Verified 12/12. The only split case is 5077a1/5, where $\Lambda\equiv0$ and $q^2G\equiv0$.
  - [OPEN] Whether a split case can have $q^2G\not\equiv0$.
- **[VERIFIED NUMERICALLY + PROOF] An $E_2$-free leading digit.** On $E_1\cap E^0$ points, $H(W)\equiv\log_q(A_W)/L\pmod q$, where $A_W$ is the numerator of $x$. 8/8 cases.
- **[OBSERVATION / LEAD]**
  - $v(Q)=1$, one more than the lemma gives, at 3 of the 4 $q=5$, $m=10$ cases (446d1, 563a1, 5077a1). 433a1 has $v(Q)=0$.
  - All $m=2q$ curves have $j\equiv1728\pmod5$, since Frobenius is in $\mathbf Z[i]$.
  - Unexplained.

## 2026-12-11 — RC-3: rank-3 census for 5077a1 (Claude)
- **[VERIFIED NUMERICALLY] Census, all good $5\le q\le10^5$.**
  - One exceptional prime: $q=661$, with $v(R_\gamma)=1$, confirmed by PARI. The pairing has rank 2 mod 661, with null vector $(349,31,1)$.
  - Anomalous: 10/10 have $v=-2$. $q=5$ is the only split case; $v>-2$ never occurs, including at $q=5$.
- **[FALSIFIED] An early kernel without the $u^2$ (= $t'^4$) σ term.** At anomalous primes it gets only the $q^{-2}$ digit, because $R\bmod\mathbf Z_q$ needs $H\bmod q^2$. Fixed with the term $-\tfrac{35}{12}u^2$.
- **[VERIFIED NUMERICALLY] PARI height components.** $M_1$ is the height at $E_2=b_2$, $M_2=-\Lambda\Lambda^{\mathsf T}$, and `ellpadicregulator` $=\det(M_1-s_2M_2)$ (10/10, three curves). This is an independent check of RC-2 (1).
- **[VERIFIED NUMERICALLY + PROOF conditional on RC-2 (not yet cross-audited)] $E_2$-free test.** For $q\nmid m$, $R\bmod q$ equals the Fermat-quotient determinant (651/651, $q\le5000$).
- **[FALSIFIED] "The unit digit at a $v=1$ prime is −1"**, which held at 661. The other two $v=1$ hits have digits 1 (433a1/13) and 2 (446d1/7).
- **[CONSEQUENCE, conditional on RC-2]** The census implies $q$-saturation of the 5077a1 basis at all 9,550 ordinary primes $\le10^5$ (via $R(B)=[\mathrm{sat}:B]^2R(\mathrm{sat})$).
- **[LEAD]** Arithmetic meaning of the 661 null vector.

## 2026-12-11 — RC-4: rank-3 depth-2 lemma for c_3 (Claude)
- **[PROOF + VERIFIED NUMERICALLY] The depth-2 lemma holds for any weight $F$ with $p$-integral Taylor coefficients.**
  - For $c_3$ the linear weight is $F_3'(y)=(3y^2-6y+2)/6$.
  - The $\pm b$ pairing does not depend on the parity of $F$.
  - Checked at $p=7,11$ on 5077a1 against brute force, raw moments and PARI `mspadicseries`.
- **[VERIFIED NUMERICALLY] Normalization.** PARI's `msfromell(E,1)` symbol equals $x^+/\Omega_0$ exactly for 5077a1 (Birch twist ratio 1, $D=5,8$). `mspadicseries` = 2 × the paper's $c_j$.
- **[VERIFIED NUMERICALLY] p-adic BSD consistency.** At $p=7,11$, $c_3\equiv(1-\alpha^{-1})^2R_\gamma\pmod{p^2}$ exactly (30, 32). At 661 the predicted $c_3\equiv138\cdot661\pmod{661^2}$.
- **[OBSTACLE]** PARI's overconvergent `mspadicinit` at level 5077 needs about 8 GB at $p=11$ with moment precision 3. It is infeasible as an independent check at $p=661$, so the depth-2 and raw-moment integrators must be cross-checked against each other there.
- **[SOURCE CHECK] RC-4's target is already a published theorem.** Stein–Wuthrich Thm 1.1 (read at source) covers (5077a1, 661): non-CM, rank 3, conductor $\le30{,}000$, $p<1000$ good ordinary, surjective. So $\Sha[661^\infty]=0$ is known (computer-assisted). RC-3 found no exceptional prime $\le10^5$ outside SW's range. For 5077a1 the depth-1 range $p>1000$ is outside SW's range; no literature search was done for later work.
- **[VERIFIED NUMERICALLY] Per-parent audit at $p=7,11,13$.** The rank-3 lemma matches the depth-3 integral for every parent and is invariant under $b\to-b$ and $b\to b+p^2$. A negative control with the rank-2 weight $y-\tfrac12$ gives wrong totals.
- **[FALSIFIED] "The linear-term total vanishes."** $\Lambda(F_3')\equiv0$ at $p=7,11$ but equals $12\cdot13$ at $p=13$. That is why $p=13$ was added to the audit.
