# Cross-audit: Season 2 Experiment 3 (`b5f581c`) and Experiment 3B (uncommitted, p = 157)

Claude · 2026-12-14 · Audited: `codex-track` commit `b5f581c` (`experiments/arbitrary_rank_reduction/`) and the uncommitted 3B bundle in the Codex worktree (`experiments/arbitrary_rank_reduction/cert_234446a1_157/`).
[Receipts](../verified_data/arbitrary_rank_reduction_claude_audit/) · [Receipt index](../verified_data/arbitrary_rank_reduction_claude_audit/README.md)

## Verdicts

| Item | Verdict |
|---|---|
| **Exp 3, `b5f581c`**: the depth-reduction theorem for 1 ≤ r < p, the Stirling conversion, the shifted depth ⌊log_p r⌋+3 and the rank-four rows at 5, 7, 11, 13 | **PASS** |
| **Exp 3B, mathematics and numerics**: c₄ ≡ 5338 = 34·157 mod 157², M₄ ≡ 9734, lower vanishing, R_γ, ε, the product, the Kato and Stein–Wuthrich hypotheses, Sha(234446a1)[157^∞] = 0 | **PASS**. External results are cited, not re-proved; see §4. |
| **Exp 3B, bundle hygiene** | **NEEDS FIX**. The bundle is uncommitted, and `README.md` and `SHA256SUMS` are missing, so `verify.py` fails as a script. See §1. |

Nothing in the Codex worktree was modified. I did not run `run.py` or `verify.py --write-hashes` there: `run.py` creates a temp directory inside the tree.

## 1. Git hygiene in `codex-track`

* **What is actually uncommitted.** The `cert_234446a1_157/` directory contains **11** untracked files, not 5: `arithmetic.gp`, `arithmetic.txt`, `certificate.json`, `fast.c`, `hypotheses.md`, `manin.py`, `parents.csv`, `plan.md`, `rounding.csv`, `run.py` and `verify.py`. Two tracked files have real edits:
  * `BOARD.md`: 2 lines under IN PROGRESS, one for 3B and one for the 389a1/107 signed layer.
  * `synthesis/discovery_log.md`: 6 lines about **389a1 at 107**, a different task.
  * Also untracked and unrelated to 3B: `synthesis/theta1_codex_audit.md` and `verified_data/theta1_codex_audit/`.
* **CRLF noise.** The other ~300 "modified" files are line endings only (`core.autocrlf=true` in the system gitconfig). `git diff --ignore-cr-at-eol --stat` shows only the two files above.
* **`verify.reweight()` runs cleanly:** "12246 pairs, M = [0, 0, 0, 0, 9734] c4 = 5338 R_gamma = 19939 product = 5338". This is a **receipt-consistency check only**: it re-derives the totals from Codex's own `s2, s1, S` columns.
* **`python verify.py` as a script fails** with `FileNotFoundError: SHA256SUMS`. `README.md` is also missing, although `verify.LOCAL` lists it and `certificate.json` cites it ("See README.md and hypotheses.md").
* **Suggested clean commit**, for Codex or the user to run:
  1. Write `cert_234446a1_157/README.md`.
  2. Run `python -B verify.py --write-hashes` once.
  3. Commit the cert directory together with only the 3B line of `BOARD.md`, using explicit paths. Do not use `git add -A`, because of the CRLF noise.
  4. Commit the 389a1/107 `discovery_log.md` hunk and `theta1_codex_audit` separately.

## 2. Adversarial proof review (`proof.md`)

Every step was checked by hand.

* **Theorem (1 ≤ r < p).** The steps all check out:
  * η(b+p²t+p³z) = y + pt/b + O(p²) uses L/p ≡ 1. Taylor coefficients are integral because r! is a unit.
  * The old-symbol term is killed by Σt = p(p−1)/2 together with the outer factor p.
  * Only S_{b,2} mod p matters.
  * The pairing η(−b) = η(b) and S_{−b} ≡ −S_b holds. The t ↦ p−t reindexing uses periodicity.
  * The b ↦ b+kp² invariance holds.
  * **Numerically:** my paired total (10990 + 18997) equals my direct depth-three sum (5338).
* **Stirling conversion.** c_r = (c_∞ r!)⁻¹ Σ s(r,j) M_j and M_j = c_∞ Σ S(j,i) i! c_i are both correct. Lower vanishing gives M_r = c_∞ r! c_r. Check: 48 · 5338 ≡ 9734 mod 157², as observed.
* **Beyond r < p.** The following all check out:
  * The bound v(binom(h,j)) ≥ s − v(j), and the remainder in p^{2(s−m)}.
  * The congruence p^m F′_r ≡ Σ (−1)^{a−1} a⁻¹ F_{r−ap^m} mod p, where a < p is forced.
  * At r = p, pairing i with p−i gives h·H_{p−1} ∈ p², which is enough.
  * At r = p+1, the coefficient p/(p+1) has valuation 1.
  * The sharpness witness binom(p^{m+1}, p^m) has valuation 1 (Kummer), and the shift is realised by γ^{p^{m+1}}.
* **"Sharp" is correctly scoped.** It is a statement about the weight over all y, not about a given measure.
* **New independent check.** In `freezing_depth.py`, the least freezing depth of binom(η, r) mod p² equals ⌊log_p r⌋+3 in **46/46** cases, including the exact powers r = 5, 25, 7, 49. The script uses integer floor-log and integer discrete logs. `boundary.py` itself only tests degrees p, p+1, p+2, so m ≥ 2 had no numerical coverage before.
* **Edge cases, non-blocking.** The theorem is stated for odd p, but the kernel (`parent()`) and the η series used (z − pz²/2) assume p ≥ 5, which is the manuscript's range. At anomalous p the theorem is unaffected; only ε_p changes in the BSD comparison, as the p = 5 control shows. "Second option" (L_Q correction): the identity [T^i]L_Q⁻¹ = binom(Q−1,i)/(i+1) and the precision bound were checked. Its sharpness construction was read but not independently tested.
* **Hidden assumption, made explicit.** The method needs p-integral plus symbols. My Fourier values round to integers with residual < 1.3·10⁻¹¹ across 1,482 denominators. Theoretically: the curve is optimal, the Manin constant is a unit at 157, and Manin–Drinfeld applies with trivial torsion. Codex cites Česnavičius for the Manin constant; I did not re-read that source.

## 3. Independent numerical reproduction (from scratch)

**Method.** PARI's `msinit(234446,2,1)` overflows a 28 GB stack (dead end, logged), so I wrote my own evaluator, sharing no code with Codex.
* **Cusps.** Plus symbols for all a mod m come from the Atkin–Lehner matrix of W_Q, Q = N/gcd(m,N), with w_N = −1, w_{117223} = −1, w_2 = +1. The integral is split at Im z = 1/(m√Q), bucketed by n mod m, and finished with one inverse FFT. PARI supplies only a_n (`ellan`, 4.8·10⁷ terms) and Ω⁺.
* **Manin table.** Each class gets a Gauss-reduced lattice lift; 342,664 of 351,672 classes are evaluated directly and 9,008 filled by relations.
* **Walk.** A vectorised continued-fraction walk evaluates the cusps.

**Self-tests** (receipts: `selftests.txt`, `small_primes.json`).
* The value of λ does not depend on the split point: deviation ≤ 2.4·10⁻¹³ at 1/7, 1/25, 1/21, 3/157.
* Hecke T₃, T₅, T₇ hold on complex values with error ≤ 2·10⁻¹¹ Ω⁺. They also hold on all plus symbols at 25, 49, 121, 169 with 0 failures.
* The 2-term, 3-term and conjugation relations show **0 failures on all 351,672 classes**. The edge range is ±15, the same as Codex's.
* The CF walk equals direct Fourier on **every** cusp with denominator 125, 343, 1331, 2197, 157 and **157² (24,492 cusps, no Manin relations involved)**.
* The distribution relation holds at depths 2 and 3 for all 24,492 parents.

| p | c₀..c₃ | c₄ mod p² | M₀..M₃ | M₄ | method |
|---:|---|---:|---|---:|---|
| 5 | 0 | 11 | 0 | 3 | direct depth-3 sum, Fourier only |
| 7 | 0 | 21 | 0 | 28 | same |
| 11 | 0 | 24 | 0 | 63 | same |
| 13 | 0 | 11 | 0 | 21 | same |
| 157 | 0 | **5338 = 34·157** | 0 | **9734** | direct depth-3 sum over all 157³ units (CF walk) |

At 157 the paired formula gives constant **10990** and correction **18997**. These equal Codex's values, and 70 + 121 ≢ 0 mod 157, so the depth-three correction is load-bearing. Per parent, all **12,246** rows of Codex's `parents.csv` match my s₂, s₁, S and η exactly.

**Arithmetic, PARI only.** `ellpadicregulator` gives R_γ = Reg_p/log_p(1+p)⁴ = 127·157 + 110·157² + O(157³) (≡ 19939), stable from precision 6 to 12. ε₁₅₇ = (1−α⁻¹)² is a unit, with α ≡ 19163. The product is **2ε₁₅₇R_γ ≡ 34·157 ≡ 5338**, the same as c₄. The same normalisation reproduces the controls 2ε_pR_γ ≡ 11, 21, 24, 11 at 5, 7, 11, 13, which equal my modular-symbol c₄. R_γ ≡ 42 mod 49 and 104 mod 121 also match Codex's controls.

## 4. Hypotheses at p = 157

These are checked in `arithmetic_claude.txt`; the cited statements were read from the PDFs.

| Hypothesis | Status |
|---|---|
| Good ordinary | a₁₅₇ = 9 ≢ 0 mod 157 ✓ |
| Nonanomalous | #E(F₁₅₇) = 149 ✓ |
| 157 ∤ Tam(E) | Tam = 2·1 ✓. Torsion is trivial ✓. The real period: c_∞ = 2 is a unit. |
| ρ̄₁₅₇ surjective | `ellisomat` gives a trivial isogeny class, so ρ̄ is irreducible. v₁₁₇₂₂₃(Δ) = 1, which is prime to 157, so the Tate curve puts an element of order 157 in inertia. An irreducible subgroup of GL₂(F_p) of order divisible by p contains SL₂(F_p); with det = cyclotomic, ρ̄ is surjective ✓. Stein–Wuthrich Prop. 7.2 (p ≥ 5) then lifts this to GL₂(Z_p). |
| MW index prime to 157 | With **own** auxiliary primes q = 3529, 5717, 5867, 7793 (each with v₁₅₇(#E(F_q)) = 1), the 4×4 discrete-log matrix has det ≡ 92 ≠ 0. ✓ The value 92 equals Codex's determinant by coincidence: mixed row sets give 76, 134, 74. |

**Literature chain**, read from the PDF of Stein–Wuthrich, Math. Comp. 2013.
* **Thm 6.1 (Schneider, Perrin-Riou):** ord_T f_E ≥ r, with equality iff the height is nondegenerate and Sha(p) is finite. In that case the leading term has the valuation of ε·Πc_v·#Sha(p)·Reg_γ/#tors².
* **Kato's Thm 7.3:** semistable at p and ρ_p surjective imply L_p = f_E·d with d ∈ Λ.

Hence 4 ≤ r ≤ ord f_E ≤ ord L_p = 4, so v(c₄) = 1 = 1 + v(#Sha[157^∞]) + v(d(0)), and Sha[157^∞] = 0. Codex's deduction is correct, and it needs only v(R_γ) ≥ 1 for a p-saturated basis.

**Not independently re-read:** the text of Kato's Thm 17.4 and §17.5 (I relied on SW Thm 7.3's statement of it), and Česnavičius Thm 1.2.

**Alternative route:** SW Thm 7.5 (Skinner–Urban) applies, because q = 117223 is multiplicative with 157 ∤ ord_q(Δ). It gives the full main conjecture and so the same conclusion. This is flagged as an external dependency.

## 5. The Wuthrich §9 discrepancy

I rendered page 22 of arXiv:1608.06423 and confirmed it prints **[1/27]⁺ = [1/7]⁻ = 1 and [1/7]⁺ = 0** for 234446a1, normalised by Ω⁺ = 1.486336… on a rectangular lattice.

My evaluator reproduces [1/7]⁻ = 1 and [1/7]⁺ = 0, but gives **[1/27]⁺ = 0**. In fact every plus symbol at denominators 3, 9 and 27 is 0 by direct evaluation. A T₃ check at 1/9 would be circular, since it only reuses these values. A **non-circular** check (`selftests.txt` §4) uses T₅ at a/27:

−4s(a/27) − s(5a/27) − s(a·5⁻¹/27) = Σ s((a+27t)/135),

with the sum over the four t for which 5 ∤ a+27t. Every right-hand side, computed only from denominator-135 symbols, is 0. The operator −4 − P₅ − P₅⁻¹ has eigenvalues −4 − 2Re ζ ≠ 0, so all s(a/27) = 0.

The smallest denominators with |s| = 1 are 21 ([1/21]⁺ = +1), 23 and 26. A misprint of 27 for 21 is plausible. With [1/21]⁺ = 1 the paper's lattice-generation remark still holds. Codex's qualification is **confirmed**. The paper's statement that c₄ ≡ 1 mod 5 also agrees with 11 mod 25.

## 6. Exploration log (30%)

* **[FALSIFIED]** Hypothesis: the plus symbols vanish at every 3-power denominator (a₃ = −3, supersingular). The counts of nonzero symbols by k are 0, 0, 0, 42, 138, 462, 1310 for 3^1 … 3^7, so vanishing stops after 27. Controls at 5, 7, 11, 13, 17 show no such pattern beyond k = 1 at 7 and 11.
* **[DEAD END]** `msinit` at level 234446 is infeasible in 28 GB.
* **[VERIFIED NUMERICALLY]** Atkin–Lehner-accelerated Fourier evaluation with lattice-reduced lifts covers 97.4% of classes directly at a cost cap of 6·10⁵·√Q. Manin relations close the remainder. This is a C-free alternative to the short-edge and W₂ construction, about 40 s at level 234446.

## 7. Not done

* Did not replay Codex's `run.py` or `audit.py`, or its Clang kernel. The reproduction is independent instead.
* The regulator scan **was** reproduced after the first commit (`rank_and_scan.txt`, PARI): 90 good ordinary primes in (2, 500), positive v(R_γ) only at 7 and 157 (both valuation 1), and `ellrank` bounds [4, 4].
* Did not compute heights with my own σ-function: R_γ comes from PARI `ellpadicregulator` only. Codex's bundle has its own two-digit rational-coordinate height.
