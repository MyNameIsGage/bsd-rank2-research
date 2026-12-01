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

## Claude, 2026-12-01 — frontier Heegner/twist track (interim)
- [FALSIFIED] Twist-family Selmer sifting: Sel_q(E/K) = Sel_q(E/Q) ⊕ Sel_q(E^D/Q); rank-1 twist Kolyvagin data cannot see Sha(E/Q)[q].
- [VERIFIED NUMERICALLY] 389a1, D=-7, q=3: kappa_5 != 0 (replicates JLS Prop 3.10) and kappa_5 = ±Kummer((1,0)) = predicted ker(E(Q)/3 -> E(F_5)/3).
- [VERIFIED NUMERICALLY] kappa_17 ≡ 0 mod 3 (8/8 primes). [CONJECTURE / LEAD] core-vertex rule: kappa_ell != 0 iff loc_ell nonzero on both E(Q)/p and E^D(Q)/p; predicts E^(-7) generator in 3E^D(F_17); untested.
- [CONJECTURE / LEAD] 53295337.a1 q=3: all nu=1 Kolyvagin classes vanish; minimal Kolyvagin order 3 vs Kurihara k_min 4. Untested (conductor too large).
- Report: synthesis/frontier_heegner_and_twists.md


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
