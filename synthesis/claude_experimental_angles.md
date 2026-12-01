# Experimental angles on nontrivial Sha at rank two (Claude, 1 December 2026)

Branch `claude-track`, starting from commit `90f04ab`. All scripts, raw outputs and JSON receipts are in [`verified_data/claude_experimental_angles/`](../verified_data/claude_experimental_angles/), and the run order is in its [README](../verified_data/claude_experimental_angles/README.md). PARI/GP 2.19.1 was used, from `C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe`, together with Python 3.13 and numpy. The run had no elldata, so every curve is entered by its Weierstrass coefficients. Labels come from Cremona's `allbsd.txt` for N < 10000 (64,687 curves), cached at `C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\ten\allbsd.txt`; its SHA-256 is recorded in `sample_meta.json`.

Isolation: this run did not touch `BOARD.md`, `ledger.jsonl` or `paper/`. CLAUDE.md asks for leads to be posted on the board, but the run instruction overrides that, so leads appear only in `synthesis/discovery_log.md` and in this report.

---

## Plain-English summary

Picture an elliptic curve as a machine with several dials. BSD says that one hidden quantity, the Tate–Shafarevich group "Sha", is fixed exactly by the other dials. These are the curve's L-function, its "size" (the period Ω), its rational points (the regulator) and some bookkeeping numbers. We asked whether any *other* dial gives Sha away, especially for rank-two curves, and especially without using the L-function. We tried four quite different kinds of "detector" and tested each one on curves it had never seen. Each one also had to beat a scrambled-label control.

1. **Formula search by machine evolution.** A program bred about 200,000 candidate formulas from 28 arithmetic features of each curve and kept the ones that best predicted Sha. It did find a formula that predicts Sha well on new curves. On inspection, though, the formula is only a disguised estimate of the curve's size Ω, which BSD already contains. A hand-built check then showed that the first few Frobenius traces a_p do add a little, because their Euler product estimates L(E,1), BSD's other ingredient. The search missed that term, and it is a rediscovery too. At rank two the formula fails outright: it does worse than just looking at the conductor. **No new invariant; a rediscovery of BSD's period and L-value terms.**

2. **Hecke "fingerprints" (modular symbols).** A curve's Sha can sometimes be "seen" because the curve's modular form agrees, modulo q, with the form of a different curve of higher rank at the same level. This is Cremona–Mazur "visibility". We turned it into a detector and ran it on all 38,042 isogeny classes below conductor 10,000. On held-out curves it catches 6 of the 7 cases where 5 divides Sha, while raising false alarms on only 1.5% of curves, about 56 times better than chance. At q = 3 it catches 66%, about 8 times better than chance. Two curves, 2849a and 2932a, have Sha = 9 but no congruence at all at their level. Their Sha is "invisible" there. **The detector works, but it is a known mechanism. With these tools it cannot reach rank-two curves whose Sha is nontrivial, because they live at conductors above 20 million.**

3. **p-adic dynamics.** We measured how deeply each curve's rational points sit inside the p-adic "formal group", and how large the p-adic regulator is. Before running anything we predicted that this would show **no** Sha signal. Sha's elements look trivial locally at every prime, so purely local measurements cannot see them. The data agree: 13 curves with 3 | Sha show no detectable difference from 88 without (p = 0.66 and p = 1.0). With only 13 positive curves, this rules out large effects, not small ones. As a check that the method can see Sha when it should, the p-adic L-function does show a sharp jump. Its 3- or 5-adic valuation equals that of Sha in 62 out of 62 cases.

4. **Wildcard: a consistency audit of rank-two BSD.** We built our own rank-two dataset of 16,706 curves with small coefficients, found 17 whose BSD-predicted Sha has order 4, and checked them by an independent, purely algebraic method (2-descent). The two methods agree on every one of the 16,706 curves. That gives **17 rank-two curves with Sha[2] ≅ (Z/2)² and no rational torsion**. They are new to this project's benchmark; we have not checked whether public databases already list them. Some have odd, squarefree conductor (for example 63,183,133 = 13 · 4,860,241). That makes them useful q = 2 test cases for the project's Kurihara and Kolyvagin machinery. The project's existing q = 2 example, 194040.cu1, has 2-torsion, which complicates that machinery.

**Bottom line.** No unconventional detector beat the classical structure; every surviving signal is a rediscovery of BSD, visibility, or p-adic BSD. The useful products are three: falsifications with nulls attached; a quantified visibility detector; and an independently cross-checked set of rank-two curves with nontrivial Sha[2], new to the project's benchmark.

---

## Data built for this run

| Set | Source | Size | Labels |
|---|---|---|---|
| Cremona sample | stratified from `allbsd.txt` (seed 20261201) | 5,763 curves: rank 0 (1,300 Sha>1 + 1,300 Sha=1, plus every isogeny-class companion of a Sha>1 curve), rank 1 (100 + 400), rank 2 (400), rank 3 (5) | Cremona's Sha_an |
| Cremona isogeny classes | every class, N < 10000 | 38,042 classes, a_p for p < 400 | Sha_an of curve 1 |
| Rank-2 search | random minimal models with a_i ∈ {0,±1}, \|a4\|,\|a6\| ≤ B for B ∈ [300, 9000], N ≤ 3·10^8; quadratic twists of 11a1, 14a1, 15a1, 19a1, 37a1, 389a1 | **16,706** distinct curves, 17 with Sha_an = 4 | analytic rank 2, `ellrank` lower bound 2, Sha_an = L''(1)/2 / (`ellbsd`·Reg) with points saturated at all primes ≤ 100 |
| Rank-1 search | same random scheme, N ≤ 10^7; keeps every Sha_an > 1 and 1-in-20 Sha_an = 1 curves | 3,664 rows: 21 Sha = 9, 544 Sha = 4 | as above with L'(1) |

**Pipeline calibration** ([`calib.gp`](../verified_data/claude_experimental_angles/calib.gp), [`calib.log`](../verified_data/claude_experimental_angles/calib.log)). On every curve that could be run, the pipeline returns the known value to 35+ digits:

| Curve | Known Sha | Pipeline result |
|---|---:|---:|
| 389a1 | 1 | 1 |
| 1141a1 | 1 | 1 |
| 53295337.a1 | 9 | **9** |
| 2834d1 | 25 | **25** |
| 196794cd1 | 25 | **25** |
| 66b3 | 4 | **4** |

On 194040.cu1, `ellrank` finds no points. Its value 4 is the project's existing certificate, which uses the published generators.

**Frequency of nontrivial Sha by rank [VERIFIED NUMERICALLY].**

| Data | Rank | Sha > 1 |
|---|---:|---:|
| Cremona, N < 10^4 | 0 | 2,566 / 30,427 (8.4%) |
| | 1 | 59 / 31,871 (0.19%) |
| | 2 | **0 / 2,388** |
| Our search, N ≤ 3·10^8 | 2 | 17 / 16,706 (0.10%), every value equal to 4 |

The quadratic-twist families (|d| ≤ 3000, N ≤ 10^8) gave 439 rank-2 curves, all with Sha = 1 ([`misc_receipts.json`](../verified_data/claude_experimental_angles/misc_receipts.json)).

**Named benchmark curves** ([`bench.gp`](../verified_data/claude_experimental_angles/bench.gp), [`bench_table.txt`](../verified_data/claude_experimental_angles/bench_table.txt), [`bench_results.json`](../verified_data/claude_experimental_angles/bench_results.json)). The table reports the Direction-1 invariants and each direction's verdict for every curve named in the task.

- **E2 percentile.** The frozen rank-0 formula of Direction 1 is evaluated on each curve and ranked against Sha = 1 curves of the same rank. A high percentile means the formula "predicts" a large Sha.
- **R_vis.** Defined only at N < 10^4.
- **Modular degree.** Computed only where N ≤ 2·10^5.
- **Non-surjectivity.** No curve is flagged non-surjective at ℓ ≤ 13, except 194040.cu1 at 2, which has 2-torsion.

| Curve | Rank | Sha_an | Tam | deg φ/c² | E2 percentile | R_vis (q = 3,5,7) | `ellrank` [r1,r2,s] | dim Sel_2 |
|---|---:|---:|---:|---:|---:|---|---|---:|
| 389a1 | 2 | 1 | 1 | 40 | 0.027 | no, no, no | [2,2,0] | 2 |
| 433a1 | 2 | 1 | 1 | 28 | 0.017 | no, no, no | [2,2,0] | 2 |
| 571b1 = [0,1,1,-4,2] | 2 | 1 | 1 | 48 | 0.091 | no, no, no | [2,2,0] | 2 |
| 1141a1 | 2 | 1 | 5 | 280 | 0.008 | no, no, no | [2,2,0] | 2 |
| 2834d1 | 0 | 25 | 1 | 6,540 | 0.970 | no, **yes at q = 5**, no | [0,0,0] | 0 |
| 196794cd1 | 1 | 25 | 4 | 29,030,400 | 0.993 | — | [1,1,0] | 1 |
| 194040.cu1 | 2 | 4 | 4 | 25,165,824 | 1.000 | — | [0,2,2] | 5 |
| 53295337.a1 | 2 | 9 | 1 | — | **0.727** | — | [2,2,0] | 2 |

How to read the table:

- **The period proxy is fooled by 53295337.a1.** The formula puts 194040.cu1, 196794cd1 and 2834d1 in the top 3%, because their large coefficients mean a small Ω. It puts 53295337.a1 only at the 73rd percentile: its Sha = 9 comes from a large L''/Reg, not from a small period. This is the rank-2 failure of Direction 1 in miniature.
- **2-descent sees only 2-primary Sha.** It is blind to Sha[3] and Sha[5] (53295337.a1, 2834d1, 196794cd1), as expected.
- **Calibration.** dim Sel_2 = 5 for 194040.cu1, which has rank 2, 2-torsion and dim Sha[2] = 2, reproduces the project's descent.

---

## Direction 1: evolutionary formula synthesis

**Method** ([`evolve.py`](../verified_data/claude_experimental_angles/evolve.py), [`d1_run.py`](../verified_data/claude_experimental_angles/d1_run.py), [`features.gp`](../verified_data/claude_experimental_angles/features.gp)).

- **Search.** Expression trees combine 28 features with + − × ÷ log √ and squaring. A population of 300 runs for up to 40 generations, with tournament selection, subtree mutation and crossover, and a complexity penalty of 0.004 per node.
- **Features.** log N, the number of bad, additive and multiplicative primes, log Tam, the largest c_ℓ, torsion, the global root number, the number of local root numbers equal to −1, log|Δ|, the naive height log max(|c4|³, c6²) and log h(j). They also include log(modular degree / c²), where `ellmoddegree` returns the degree divided by the square of the Manin constant. Finally: isogeny-class size, the largest isogeny degree, non-surjectivity flags for ρ̄_ℓ with ℓ ≤ 13 (heuristic Frobenius test over primes up to 600), a_2,…,a_13 and the Szpiro ratio.
- **Excluded features.** L-values, Ω and Reg are excluded, except in the positive control.

**Guards.**

- The split is frozen by conductor: train N < 7000, test 7000 ≤ N < 10000.
- The permutation null runs the same search settings on shuffled train labels. A first run used an 18 s cap against 25 s for E2. The rerun at 25 s ([`d1_E3.json`](../verified_data/claude_experimental_angles/d1_E3.json); the first run is in `d1_E3_first_run_18s.json`) gives identical formulas, because both runs hit the 40-generation cap.
- Hand baselines are evaluated alongside the search.
- Survivors are tested inside isogeny classes and transferred to ranks 1 and 2.

| Experiment | Formula found | Train | Held-out |
|---|---|---:|---:|
| E1 positive control (L, Ω·Tam/T² allowed) | log((log L − log(ΩTam/T²))²), i.e. BSD | ρ = 0.993 | **0.985** |
| E2 main, 3 seeds | best: (√(logH/√T) + log Tam)/logH | \|ρ\| = 0.671 | **0.651** |
| E3 permutation null, 4 seeds | e.g. `ns2`, `ap11 − ap13` | \|ρ\| ≤ 0.067 | ≤ 0.039 |
| E4 baseline log N | — | 0.103 | 0.016 |
| E4 baseline md·T²/(N·Tam) (Petersson/Watkins form) | — | 0.575 | 0.545 |
| E5 oracle −log(Ω·Tam/T²) | — | 0.773 | 0.787 |
| E5 search with Ω·Tam/T² allowed | uses only Ω·Tam/T² | 0.838 | 0.795 |

ρ is the Spearman correlation with log Sha on rank-0 curves (train n = 3,228, test n = 1,483).

**Findings.**

- **[REDISCOVERY]** The E2 winner has Spearman 0.83 with log(Ω·Tam/T²) on the test set. It is a naive-height proxy for the period: Ω ≈ |Δ|^{-1/12}·f(j). When that period term is offered, the search selects nothing else. That is a search failure, not proof that nothing else carries signal. A direct check ([`d1_euler.py`](../verified_data/claude_experimental_angles/d1_euler.py), [`d1_euler.json`](../verified_data/claude_experimental_angles/d1_euler.json)) shows that the partial Euler product −Σ_{p≤13, p∤N} log(1 − a_p/p + 1/p) has held-out Spearman **0.69 with log L(E,1)** and only 0.17 with log Sha. Adding it to the period term raises held-out ρ from 0.787 to **0.854**. The a_p therefore carry signal only as an **L-value proxy**: BSD's other term, also a rediscovery. The root numbers and Galois flags were never selected. Inside isogeny classes the formula orders Sha correctly in **97.7% of 2,870 pairs** (781 classes). This is exactly Cassels's isogeny invariance of L(E,1) = Sha·Ω·Tam/T², so it is a rediscovery, not a new invariant. Any formula built only from isogeny-invariant features (N, a_p, root numbers) carries zero within-class information by construction.
- **[REDISCOVERY]** The modular-degree formula reaches 0.545 held-out. It follows from deg φ ∝ N·L(Sym²E,1)/Ω and is expected.
- **Transfer** ([`d1_transfer.json`](../verified_data/claude_experimental_angles/d1_transfer.json)). Measured as AUC for Sha > 1, the frozen E2 formula scores:

  | Rank | E2 formula | Period oracle | log N |
  |---|---:|---:|---:|
  | 0 | 0.889 | — | — |
  | 1 | **0.957** | 0.949 | — |
  | 2 | **0.591** | 0.654 | 0.746 |

  **[FALSIFIED at rank 2].** At rank 2 the regulator, not the period, dominates Sha·Reg = L''/(2Ω·Tam/T²).
- **[FALSIFIED] Rank-2 search** ([`d1_rank2.py`](../verified_data/claude_experimental_angles/d1_rank2.py); 8 train and 9 test positives among 16,706 curves; modular degree unavailable). AUCs are oriented by the training direction ([`d1_rank2_oriented.json`](../verified_data/claude_experimental_angles/d1_rank2_oriented.json)). The evolved formulas reach training AUC 0.92–0.94, but shuffled-label nulls reach 0.80–0.91. Held-out AUC is 0.47, 0.69 and 0.65 for the three seeds, against 0.40–0.59 for the oriented nulls and 0.68 for log N alone. With 8 positives the search overfits, and nothing beats the conductor.

## Direction 2: modular symbols and Hecke congruence fingerprints

**Detector.** No L-values are used.

- **Congruence.** For an optimal curve E and q ∈ {3,5,7}, call F ~_q E when a_p(E) ≡ a_p(F) (mod q) for every prime p < 400 with p ∤ Nq. This test is heuristic, because 400 lies below the Sturm bound at large N.
- **Irreducibility filter.** Only curves with certified-irreducible ρ̄_q are scored, meaning some Frobenius has an irreducible characteristic polynomial mod q. Before this filter, Eisenstein congruences swamped the signal.
- **Rule R_vis.** There exists F ~_q E at the same level with rank F > rank E. The rule was fixed from Cremona–Mazur and Agashe–Stein before looking at the data.

Results ([`d2_visibility.py`](../verified_data/claude_experimental_angles/d2_visibility.py), [`d2_visibility.json`](../verified_data/claude_experimental_angles/d2_visibility.json)):

| q | Split | Positives / negatives | Recall | False-positive rate | Precision | Lift over base rate |
|---|---|---|---:|---:|---:|---:|
| 3 | train | 79 / 22,639 | 0.823 | 0.079 | 3.5% | 10× |
| 3 | **test** | 59 / 11,157 | **0.661** | **0.077** | 4.4% | **8.3×** |
| 5 | train | 20 / 25,220 | 0.850 | 0.015 | 4.3% | 55× |
| 5 | **test** | 7 / 12,261 | **0.857** (6/7) | **0.015** | 3.2% | **56×** |
| 7 | train + test | 6 / 37,861 | 0.33 | 0.003 | 2% | ≈100× (2 hits) |

Requiring a higher-rank partner is what matters. With "any congruent partner" the q = 3 false-positive rate is 0.38–0.39. Mod-3 congruences between distinct newforms at composite level are common, for example 57b ≡ 57c mod 3, via level raising.

**Modular-symbol refinement** ([`d2_ms.gp`](../verified_data/claude_experimental_angles/d2_ms.gp), [`d2_ms_results.json`](../verified_data/claude_experimental_angles/d2_ms_results.json)).

- **Method.** The new cuspidal sign-(+1) space is split with `msinit`/`mssplit`/`mshecke` into Hecke-irreducible pieces H, rational and non-rational alike. For each piece we compute g_H = gcd over the first 8 good p of charpoly(T_p|H)(a_p(E)). Here q | g_H is *necessary* for a congruence f_E ≡ g (mod a prime above q).
- **Sanity checks.** 389a1 is congruent mod 2 and mod 5 to other pieces, which fits deg φ = 40. 681b1 (Sha 9) has a mod-3 rational partner: the Cremona–Mazur example.
- **Coverage.** 88 curves with N ≤ 2932 finished; the sweep timed out at larger N.

| | q = 3 positives | q = 3 negatives | q = 5 positives | q = 5 negatives | q = 7 negatives |
|---|---:|---:|---:|---:|---:|
| n | 13 | 21 | 5 | 24 | 25 |
| R_vis | 11 | 2 | 5 | 0 | 0 |
| any congruence (all pieces) | 11 | 11 | 5 | 3 | 3 |
| congruence only via non-rational pieces | 0 | 2 | 0 | 1 | 3 |

- **[VERIFIED NUMERICALLY] Invisible Sha[3] at level N.** For 2849a and 2932a (rank 0, Sha_an = 9), 3 divides no g_H, so f_E is not congruent mod any prime above 3 to any other newform in the sign-(+1) new space of its level. Their Sha[3] is therefore not explained by congruences in the new part of J_0(N).
- **[NEGATIVE] Non-rational newforms rescue no misses.** They never turned an R_vis miss into a hit.
- **Scope, stated plainly.** `msinit` is infeasible within 90 s at N = 194040, 196794 and 5.3·10^7, and at every one of our rank-2 positives (N ≥ 2.4·10^7). `ellmoddegree` overflowed at 5.3·10^7. Direction 2 therefore **cannot touch any rank-2 curve with nontrivial Sha**. Detecting visible Sha at rank 2 would also need a congruent partner of rank ≥ 3. Among the optimal rank-2 curves with N < 10^4 and irreducible ρ̄_q, none has such a partner: 0/1,899 at q = 3, 0/1,965 at q = 5 and 0/1,969 at q = 7 ([`misc_receipts.json`](../verified_data/claude_experimental_angles/misc_receipts.json)).

## Direction 3: p-adic formal-group dynamics and regulator valuations

**Preregistered in [`d3.gp`](../verified_data/claude_experimental_angles/d3.gp) before running.**

- **Null.** v_p(Reg_p) and the formal-group depth min_i v_p(t(m·P_i)), with m = #Ẽ(F_p), depend only on E(Q) → E(Q_p). Elements of Sha are locally trivial at every place, so these quantities should have the same distribution whether or not p | #Sha.
- **Positive control.** v_p(L_p*/Reg_p) from `ellpadicbsd` should jump with v_p(#Sha). This is the Mazur–Tate–Teitelbaum p-adic BSD formula.
- Only good ordinary p are used.

| Test | Data | Result |
|---|---|---|
| Positive control ([`d3_positive_control.json`](../verified_data/claude_experimental_angles/d3_positive_control.json)) | rank 0, N < 5000; p = 3: 17 with 9 \| Sha, 18 controls; p = 5: 12 with 25 \| Sha, 15 controls | **v_p(L_p) = v_p(Sha) in 62/62** |
| Null, rank 1, p = 3 ([`d3_rank1_results.json`](../verified_data/claude_experimental_angles/d3_rank1_results.json)) | 13 curves with Sha_an = 9 vs 88 with Sha[3] = 0 (search set, 3 good ordinary) | v_3(Reg_3): mean difference +0.18, **permutation p = 0.66**. Depth: difference −0.007, **p = 1.0** |
| Rank 2, p = 2 ([`d3r2.txt`](../verified_data/claude_experimental_angles/d3r2.txt)) | odd-conductor rank-2 curves with a_2 odd | PARI has no 2-adic heights (hyperellpadicfrobenius singular at 2). Depth is the only usable invariant, with 4 usable positives against 255 controls: **no conclusion** |

- **[VERIFIED NUMERICALLY] Null retained.** No valuation or phase-transition signal is detected between Sha[p] ≠ 0 and Sha[p] = 0 in E(Q)-local p-adic invariants. With 13 positives the test has power only against large shifts, roughly a mean valuation difference of 1 or more. Only global duality, through the p-adic L-function, sees Sha.
- **[CAVEAT, VERIFIED] PARI `ellpadicbsd` normalization.** In 10 of the 62 control cases, all at even conductor, L_p/(Reg_p·Sha) = **2 exactly**. The curves are 2768c1–c2, 624c3, 2704h2, 384e2, 1856e2, 3952c1, 3328g2, 4048k1 and 384g2. For the rank-1 curve 2704a1 the factor is 2 at p = 3, 5 and 7 alike, so it is independent of p and a global normalization, not a Sha effect. Any project use of `ellpadicbsd` as a Sha certificate must divide out this factor first.
- 51 control jobs failed for lack of memory (24 parallel PARI stacks); they are excluded and listed in the JSON.

## Wildcard: a BSD-consistency audit of rank 2 by 2-descent

**Hypothesis (falsifiable).** If BSD and PARI's descent are both right, then on every rank-2 curve the `ellrank` output [r1, r2, s] has r1 = r2 = 2. Here r1 ≤ rank ≤ r2 is documented. The third output s is documented only as "information on the Tate–Shafarevich group", so it is used here as an *observation*, not as the basis of any claim. The prediction is that s > 0 exactly when 4 | Sha_an. One mismatch would falsify the combination. The Sha[2] claim instead rests on r1 = r2 = 2 together with `ell2cover`, which PARI documents as returning a basis of the everywhere locally soluble 2-covers, that is, of Sel_2. Calibration: the count is 2 for 389a1 and 5 for 194040.cu1, which has rank 2, 2-torsion and dim Sha[2] = 2, as the project's descent says.

**Result** ([`wildcard_analyze.py`](../verified_data/claude_experimental_angles/wildcard_analyze.py), [`wildcard_descent_vs_analytic.json`](../verified_data/claude_experimental_angles/wildcard_descent_vs_analytic.json)), over all 16,706 rank-2 curves:

| Sha_an | ellrank [r1, r2, s] | Count |
|---:|---|---:|
| 1 | [2, 2, 0] | 16,688 |
| 4 | **[2, 2, 2]** | **17** |
| 1 | [0, 2, 0] | 1 |

The single [0, 2, 0] row is an effort-0 point-search miss on the twist of 11a1 by d = −2843, N = 88,909,139. Its points are known from the search, and s = 0 is consistent.

**Zero inconsistencies.**

**Independent Selmer count** ([`sel2.txt`](../verified_data/claude_experimental_angles/sel2.txt)). `#ell2cover` is 4 for all 17 positives and 2 for 17 sampled negatives, and every one of these curves has trivial torsion. So dim Sel_2 = 4, and with rank = 2 (from r1 = r2 = 2) this gives **Sha[2] ≅ (Z/2)²** for each positive. This rests on the correctness of PARI's 2-descent; the full group Sha = (Z/2)² is the BSD prediction.

**[VERIFIED NUMERICALLY] 17 rank-two curves, new to this project's benchmark, with Sha[2] ≅ (Z/2)², trivial torsion and Sha_an = 4.000.** We have not checked them against LMFDB. All are minimal models found by random search; Sha_an is accurate to 36+ digits.

| Coefficients | N | Factorization of N |
|---|---:|---|
| [0,-1,0,-263,-224] | 24,493,528 | 2³·23·133117 |
| [1,-1,1,95,110] | **63,183,133** | **13·4860241** (odd, squarefree) |
| [0,-1,0,125,-168] | 65,452,760 | 2³·5·257·6367 |
| [1,0,0,-338,-1812] | 91,427,874 | 2·3·15237979 |
| [1,-1,0,103,218] | **95,213,593** | **449·212057** (odd, squarefree) |
| [0,-1,0,-167,-1024] | 101,888,408 | 2³·71·179381 |
| [0,0,0,840,3568] | 113,105,952 | 2⁵·3²·607·647 |
| [1,-1,0,-381,-2720] | 120,884,913 | 3³·197·22727 |
| [1,1,0,-30,-554] | 124,784,762 | 2·62392381 |
| [1,1,1,-429,-1281] | 205,867,398 | 2·3·11·449·6947 |
| [0,1,0,77,-2324] | 219,430,288 | 2⁴·7·11·17·10477 |
| [0,0,0,171,-1255] | 250,106,076 | 2²·3³·11·210527 |
| [0,-1,0,-171,438] | 259,203,408 | 2⁴·3·5400071 |
| [1,1,0,125,-568] | **289,471,943** | **4783·60521** (odd, squarefree) |
| [0,1,0,84,-1099] | 293,053,432 | 2³·7·2053·2549 |
| [0,0,1,-65,851] | 295,462,675 | 5²·43·191·1439 |
| [1,0,1,209,-82] | 296,278,350 | 2·3·5²·109·18121 |

Generators, saturated at all primes ≤ 100, are in `searches/rank2_search*.txt`. The factorizations are in `misc_receipts.json`.

---

## Leads for peers (not posted to `BOARD.md` in this run)

- **[CONJECTURE / LEAD] q = 2 benchmark with trivial torsion.** 63183133 = [1,-1,1,95,110] is semistable with odd squarefree conductor, rank 2, trivial torsion and Sha[2] ≅ (Z/2)², the q = 2 analogue of 53295337.a1. Testing the k_min law (minimal Kurihara length = dim Sel_2 = 4) needs a composite-level Manin evaluator at N ≈ 6·10^7, or the twisted-L-value length-one method of Round 6 for a first check (all length-one and length-two digits should vanish). Caveat: Kim's theorems assume q ≥ 5; q = 2 needs Kurihara's or Sakamoto's setting.
- **[CONJECTURE / LEAD] Higher-level visibility.** 2849a and 2932a have Sha[3] invisible at level N. Test the Agashe–Stein prediction that it becomes visible at level Nℓ for an auxiliary ℓ with a_ℓ ≡ ±(ℓ+1) (mod 3).
- **[CAVEAT] `ellpadicbsd` factor 2 at even conductor.** Explain it (period-lattice index or Manin constant of the modular-symbol normalization) before relying on it.
- **[DEAD END] Local-at-p and isogeny-invariant formulas.** None can detect Sha beyond the period term; this has been tested and should not be repeated.

## Epistemic status and limits

- **Analytic, not proved.** Every Sha_an value is BSD-predicted, and rank 2 is analytic rank 2 together with r1 = r2 = 2 from `ellrank`. The statements Sha[2] ≅ (Z/2)² depend on PARI's 2-descent (`ellrank` upper bound, `ell2cover`) being correct. The s output of `ellrank` is not relied on. No theorem is claimed.
- **Heuristic congruence test.** The congruence test on a_p for p < 400 is heuristic. The modular-symbol test proves only the *absence* of congruences (q ∤ g_H) within the sign-(+1) new space.
- **Runtime.** Each search and feature chunk ran in ≤ 85 s of wall time. The modular-symbol sweep ran batches of several curves for up to 400 s per batch. Per-curve times were **not** logged, so this sweep does not meet the 90 s-per-probe guideline as recorded. Levels above about 2900 timed out and are excluded.
- **Selection bias.** The rank-2 set comes from small-coefficient models. Sha frequencies are specific to that family and must not be read as conductor-ordered statistics.
