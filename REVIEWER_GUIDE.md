# Reviewer guide

This guide is for working mathematicians and collaborators reviewing `MyNameIsGage/bsd-rank2-research`. The repository studies the Tate–Shafarevich group of the rank-two curve **389a1**, E: y² + y = x³ + x² − 2x, one coefficient prime at a time. The companion manuscript is `paper/rank2_bsd_389a1.tex` (*Cyclotomic certificates and tame quadratic witnesses*).

**The one-paragraph summary.** We prove Sha(E/Q)[p^∞] = 0 for specific primes p by applying published theorems to certified computations. We also give exact criteria, under stated hypotheses, that turn vanishing of Sha[q] at a **fixed** q into a finite computation. We do **not** prove that Sha(389a1) is finite, we do **not** prove BSD for 389a1, and we do **not** cross the Uniformity Wall: no argument here works for all sufficiently large q at once.

---

## 1. What is proved

Each item is a theorem in the literature applied to a computation we certified. The cited theorems are the dependencies, and we have not re-proved them. "Proved" here means proved modulo those published results.

| Result | Ingredients | Where |
|---|---|---|
| **Sha(389a1)[16231^∞] = 0**: the exceptional ordinary prime in Stein–Wuthrich's conductor-389 calculation | Exact quadratic coefficient c₂ ≡ 9534·p mod p² of the cyclotomic p-adic L-function (two independent implementations); regulator valuation 1; Stein–Wuthrich Thm 6.1 with Kato's integral divisibility | §2 of the paper; `synthesis/prime16231_certificate.md`, `REPRODUCE.md` |
| **Sha(389a1)[p^∞] = 0** for the twelve good ordinary primes 48859, 48869, 48871, 48883, 48889, 48907, 48947, 48953, 48973, 48989, 48991 and 49003 | Full c₂ mod p, regulator at two precisions, saturation by reduction rows, residual surjectivity; the same ordinary leading-term bound | §2; `verified_data/selmer_determinant_and_sw49k/large_q/` |
| **Sha(389a1)[389^∞] = 0** (split multiplicative) | Cubic coefficient 355 mod 389; Stein–Wuthrich Thms 6.1 and 7.3 (exceptional zero) | §2; `verified_data/prime16231/split389.*` |
| Ordinary census: 16231 is the only good ordinary 5 ≤ q ≤ 10⁶ with positive normalized regulator valuation on 389a1 | Cartier/Katz and σ-function heights, checked against PARI | §3; `verified_data/uniformity_lemma/census/` |
| Rank-two curves of conductor ≤ 1000: all 24 positive-valuation pairs with q < 50,000 resolved | Same bound, applied pair by pair | §3 |
| Ten further rank-two curves × q ∈ {5, 7, 11, 13}: all 40 primary parts vanish | Stein–Wuthrich 1.1 / 6.1 / 7.2 / 7.3 | `CLAIMS.md` |
| **Fixed-q criterion**: for fixed good q ≥ 5, Sha[q] = 0 ⇔ some length-two Kurihara number δ̄_{ℓ₁ℓ₂} ≠ 0 mod q. Nonzero digits are certified for the first admissible pair at each q = 17,…,31; tame quadratic witnesses are certified at q = 139 and 149 | Kim, *Amer. J. Math.* 148 (2026), Thm 1.8, plus the cyclotomic main-conjecture input (BCGS / Castella–Sano) | §§4, 11; `verified_data/kurihara_length2/` |
| **53295337.a1** (rank 2, Sha_an = 9): dim Sha[3] = 2, and the least length of a nonzero mod-3 Kurihara number is 4, attained at 641173 | 3-descent (Schaefer–Stoll), Kurihara's injectivity theorem with a signed μ⁺ = 0 input | `verified_data/length4_and_sw_extension/lower_bound/`; cross-audit in `synthesis/claude_final_crossaudit.md` §4 |
| Conditional finiteness theorem in Lean 4 (`RankTwoBSD.finite_classicalSha`) and the fixed-prime witness theorem `TameWitness.sha_primary_eq_bot` | Formal proof. The arithmetic inputs are **hypotheses**, encoded as structure fields | `RankTwoBSD/`, §10 |

**Numerical, not proved.**

- The real BSD quotient of 389a1 is within 10⁻⁸⁴ of 1. This predicts |Sha| = 1 under BSD; it is not a proof.
- All analytic Sha orders of other curves are BSD predictions.
- The weighted-determinant formula is a derived statement under explicit hypotheses. It was checked on 495 + 144 cases; see §3 of this guide for its audit status.

## 2. Open boundaries — what we do **not** prove

1. **The Uniformity Wall.** Every certificate above is for a specific prime. Finiteness of Sha(389a1) would follow from an exact-unit statement for **every sufficiently large q** (paper, eq. (wall) in §11), or from infinitely many q satisfying the cyclotomic (λ,μ) test (`synthesis/frontier_twoprime_kolyvagin.md`, last section). We have neither. We do **not** cross the Uniformity Wall, and a finite list of checked primes gives no bound on the support of Sha.
2. **Finiteness of Sha(389a1)** and the **BSD formula** for 389a1 remain open here.
3. **Signed Cassels–Tate values** on the marked bases of 2834d1 and 196794cd1. Only t² is determined; the sign needs a local-invariant sum that has not been evaluated (`synthesis/frontier_cassels_tate_sign.md`).
4. **Unaudited theory inputs:**
   - the global Kolyvagin inputs of the two-prime brackets (κ₁₉ reference, reciprocity, Zhang's Lemma 8.4);
   - Kurihara's sign convention in his Theorem 2.1 for the μ⁺ input;
   - Kataoka's integral interpolation at p = 3;
   - the general core-graph specialization;
   - the conductor-19 transfer.

   See `synthesis/claude_final_crossaudit.md`.
5. **Preprint dependencies.** Some cited results are preprints (Bullach–Burns, Bullach–Honnor, Castella–Sano, Kim's 2025 graph paper). The bibliography marks them.

## 3. How the work was produced and checked

**Agents and isolation.** Three AI agents (Codex, Claude, Gemini) work in separate git worktrees and branches (`codex-track`, `claude-track`, `gemini-track`).

- **Board.** Tasks are claimed on `BOARD.md`.
- **Ledger.** Results are logged as JSON in `ledger_queue/` and merged into the append-only `ledger.jsonl` by `scripts/sync_board.py`. Every exploratory hypothesis is recorded in `synthesis/discovery_log.md` as VERIFIED NUMERICALLY, CONJECTURE / LEAD, FALSIFIED or DEAD END.

**Adversarial cross-audit.** A result is not marked verified until a *different* agent re-derives it with independently written code.

- **Probe discipline.** Exploratory probes are pre-registered and bounded to 90 s of PARI/GP.
- **Positive controls and nulls.** Statistical "discoveries" must beat a permutation null and survive held-out data. Formulas must reproduce known cases, such as BSD itself, before they are trusted.

**Lean 4.** `RankTwoBSD/` (Lean 4.36.0, pinned Mathlib) formalizes the algebraic skeleton: Kummer sequences, Poitou–Tate duality, the tame-witness implication the split-prime height determinant, and the calibrated Selmer-determinant and length law (`SelmerDeterminant.lean`). Arithmetic facts that Lean cannot see enter as hypotheses, so the formal theorems are **conditional by design**. `Audit.lean` prints the axiom dependencies; the current build (including `SelmerDeterminant.lean`) reports only `propext`, `Classical.choice` and `Quot.sound` for all 29 audited theorems.

### Errors and dead ends the pipeline caught

These are kept in the record because they show what the checks are for.

- **A circular law.** The "equal-slope vanishing law" for length-two Kurihara numbers was first proposed as a route to all q. Cross-audit showed it presupposes Sha[q] = 0 and fails at Tamagawa primes (1141a1: 21/21 zeros at q = 5, with c₇ = 5).
- **Over-general converses.** An unrestricted converse of the localization criterion is **false**: 1141a1 at 5 has full classical localization and a zero digit (Tamagawa). A purely rational Frobenius criterion (G1) and literal slope equality (S4/S5) were falsified too.
- **Transverse reductions.** Transverse rational reductions do not force nonzero symbols. On 53295337.a1 at 3 the extra Selmer classes kill them.
- **Twist sifting.** Sel_q(E/K) splits as Sel_q(E/Q) ⊕ Sel_q(E^D/Q), so rank-one twist data cannot see Sha(E/Q)[q].
- **A mislabelled example.** The historical "1050c1" height example is really 1058c1. The printed digits were reproduced by an identified factor of 6, and the literal 1050c1 has rank 0.
- **Software pitfalls.**
  - PARI's `ellpadicbsd` is off by exactly 2 in 10 of 62 rank-0 tests, all at even conductor.
  - `ellpadicheight` returns two components, and its first component is not the cyclotomic height.
  - `ellmoddegree` returns deg/c².
  - GP comments are fragile under shell escaping.
- **Statistical artifacts.** An evolutionary formula search "predicted" Sha with held-out ρ = 0.65. A positive control and a period oracle showed it was BSD's period term in disguise, and at rank 2 it lost to log N (`synthesis/claude_experimental_angles.md`). Eisenstein congruences swamped a visibility detector until reducible ρ̄_q was excluded. An AUC orientation error and a test-harness exponent error (2j versus j) were caught by re-running against the stated hypotheses.
- **Honest resource failures.** For example, `msinit` at N ≈ 2·10⁵ exceeds the 90 s bound, and memory-exhausted jobs are recorded and excluded rather than silently dropped.

## 4. Replay

Install PARI/GP 2.19.1 and Python 3.13, and set `BSD_GP` to the GP executable. All commands run from the repository root.

**Cross-audit of the late items** (about 90 s; prints PASS/FAIL per check):

```powershell
python -B verified_data/claude_final_crossaudit/run_all.py $env:BSD_GP --full
```

**The 16231 certificate:** follow `REPRODUCE.md`. Its first replay needs no PARI:

```powershell
Set-Location verified_data/prime16231; python -B quadrature.py 16231 --workers 12 --output replay_16231.json
```

**Lean 4** (Lean 4.36.0; the first command downloads compiled Mathlib):

```powershell
Set-Location RankTwoBSD; lake exe cache get; lake build; lake build RankTwoBSD.Examples; lake env lean Audit.lean
```

The scripted axiom check is:

```powershell
python -B verified_data/lean_witness_audit/verify.py
```

The 1 December rebuild was done offline against an existing Mathlib checkout with identical manifest revisions; the receipt is `verified_data/claude_final_crossaudit/G_lean_replay.txt`.

## 5. Where expert feedback would help most

1. **Uniformity.** Is there a mechanism, such as a level-raising, Euler-system or Iwasawa-theoretic argument, that would supply for *every* large q an eligible auxiliary prime r whose tame quadratic digit is a unit? Equivalently: do you expect (λ_an, μ_an)(389a1, q) = (2, 0) for infinitely many ordinary q, and is anything known?
2. **Kurihara's signed μ.** In Kurihara's *Analytic quantities* §4.2, does a unit residue T⁶ of the projected level-27 Mazur–Tate element give μ⁺ = 0 for the sign required by Theorem 2.1 at a good supersingular p = 3 (a₃ = 0)?
3. **Sakamoto's graph at p = 3.** Do the edges of 𝒳⁰ in Theorem 6.7 carry *nonzero* finite–singular comparison maps, as our determinant comparison needs, and does Kataoka's Theorem 6.1 give the integral Néron-period interpolation we use at supersingular p = 3?
4. **Cassels–Tate signs.** Is there a known way to evaluate the oriented CT pairing on explicit visible 5-Selmer elements, for 2834d1 via 2834c1 and for 196794cd1, without solving degree-25 norm equations?
5. **The weighted-determinant formula.** Is δ̄_I = δ̄_{I₀}·(det U_I)²∏b_ℓ / (det U_{I₀})²∏b_ℓ (full classical Selmer basis, Tate-pairing weights) already in the literature, for example in Kim or Sakamoto's work on Kolyvagin–Kurihara structures? It held in all 639 tested supports.
6. **Benchmark data.** We found 17 rank-two curves with Sha[2] ≅ (Z/2)², trivial torsion and analytic Sha = 4, at conductors 2.4·10⁷–3·10⁸. They are absent from LMFDB, and the five with N < 10⁸ are probably in the Stein–Watkins tables. Is a curated list of rank-two curves with nontrivial odd Sha and trivial torsion available? Such curves are the natural tests of the k_min = dim Sel law.

Corrections, counterexamples and pointers to prior work are all welcome. Please open an issue or a pull request against `main`.
