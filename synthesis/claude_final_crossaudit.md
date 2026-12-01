# Final cross-audit of the open items on pp. 20–21 (Claude, 1 December 2026)

Branch `claude-track`. The audit began at `main` = `d325756`, and `main` was re-merged at `138e756` before writing. That commit includes Codex's release `9a2307b`, which revised pp. 20–21 and added `SelmerDeterminant.lean`. The audited manuscript is `paper/rank2_bsd_389a1.tex`. Its revised list of items still open for independent review is (i) the minimal-length argument for 53295337.a1, (ii) the arithmetic hypotheses relating the weighted determinant and the graph of Selmer structures to Kurihara digits, and (iii) the conductor-19 transfer, the global deductions from the bracket and multi-field calculations, and the marked Cassels–Tate squares. All scripts were written for this audit and do not reuse Codex code paths except where stated. They are in [`verified_data/claude_final_crossaudit/`](../verified_data/claude_final_crossaudit/). The one-command replay is below; on this machine it reports **ALL PASS** ([`run_all.log`](../verified_data/claude_final_crossaudit/run_all.log)).

```powershell
python -B verified_data/claude_final_crossaudit/run_all.py $env:BSD_GP --full
```

**How to read the verdicts.**

- **VERIFIED** means I recomputed the quantity independently and it agrees.
- **CONSISTENT** means I checked the arithmetic or logic of a stated step but did not recompute its input.
- **NOT AUDITED** means I did not examine it in this pass. That is not a negative finding.

Every theorem cited from the literature remains an external dependency. As the review requested, I consulted Fable 5.2 before finalizing these verdicts. Its main correction was to separate local arithmetic, which I verified, from the global Kolyvagin and reciprocity inputs, which I did not.

## Summary of verdicts

| Item on pp. 20–21 / task | Verdict | Remaining dependency |
|---|---|---|
| Two-prime brackets on 389a1, q = 5, K = Q(√−7): the "30/38" count | **VERIFIED (local arithmetic, 38/38 rows identical)**; κ₁₉ᵦ ≠ 0 for 30 is **CONSISTENT, conditional** | κ₁₉ reference, finite–singular transfer, reciprocity identity, dim Sel₅(E/K) = 3 (Zhang Lemma 8.4) |
| Multi-field mutually detecting conductors (15 rows) | **VERIFIED** (rows, independence, twist survival, Heegner hypothesis, (λ,μ)) | Zhang primitivity theorem, Stein full image, Kato–Greenberg structure argument |
| Signed Cassels–Tate square calculations | **VERIFIED** where recomputed; the **signed value remains OPEN** | δ integers and det H on the marked bases not recomputed; finiteness of the primary Sha assumed |
| 1050c1 / 1058c1 height normalization | **VERIFIED** (all printed digits and the fresh test) | Historical software convention remains a hypothesis, as Codex says |
| 53295337.a1 minimal length: symbols and μ⁺ input | **VERIFIED** (nine symbols by an independent method; T⁶ residue) | Kurihara §4.2 sign/factorization and Theorem 2.1 not re-read; 3-descent classes not recomputed |
| Weighted-determinant derivation | **VERIFIED (linear algebra, exact)**; theory inputs **partly confirmed** | Kataoka Thm 6.1; local-weight cup-product orientation |
| General core-graph specialization; conductor-19 transfer | **NOT AUDITED** beyond the linear algebra and the Sakamoto statement | — |
| LMFDB overlap for the 17 rank-2 Sha[2] = (Z/2)² curves | **0 of 17 in LMFDB** | The 5 curves with N < 10⁸ lie inside the Stein–Watkins search range; not checked there |
| Lean 4 package, including the new `SelmerDeterminant.lean` | **VERIFIED rebuild** at `138e756`: 29 audited theorems (9 new), foundational axioms only | The theorems are conditional; the arithmetic inputs are hypotheses |

## 1. Two-prime Kolyvagin brackets (`synthesis/frontier_twoprime_kolyvagin.md`)

**Recomputed** ([`A_brackets.gp`](../verified_data/claude_final_crossaudit/A_brackets.gp), [`A_brackets.log`](../verified_data/claude_final_crossaudit/A_brackets.log), rows in `A_brackets_rows.txt`).

- **Implementation.** I enumerated admissible primes and localized by X ↦ [#G/5]X, taking discrete logs against the lexicographically first nonzero 5-torsion point.
- **Admissible primes.** There are 39 admissible primes b ≤ 10,000, including 19; all are inert in Q(√−7) and satisfy 5 | b+1 and 5 | a_b. That leaves **38 pairs (19,b)**.
- **Agreement with Codex.** All 38 rows of (a_b, v_b, u_b, pair rank) agree exactly with Codex's `brackets/rows.csv`, with 0 mismatches.
- **The split.** δ_b ≠ 0 holds at **30** primes. Of these, **26** also have u_b ≠ 0 and **4** have u_b = 0, namely 349, 769, 4889 and 5939. δ_b = 0 holds at **8**: 509, 2539, 2789, 4969, 5519, 7759, 7789 and 9929. Of those eight, v_b = (0,0) exactly at 2789 and 4969.
- **The reference prime 19.** v₁₉ = (3,3) and u₁₉ = 4. Also #E^{−7}(F₁₉) = 25, and U = (16,22) has order 25 there.
- **Table rows.** B_b = [−(b+1−a_b)/5](P−Q) gives (67,236) at 349, (34,123) at 419, O at 509 and (169,762) at 1049, as printed.
- **The twist model.** Codex's model [0,−7,7,−98,−98] is the minimal model [0,−1,1,−114,−302] of the −7 twist under (u,r,s,t) = (1,2,0,−3).
- **Densities.** The stated fractions 16/25, 4/25, 1/5 and 96/125 are internally consistent. The observed 26/4/8 out of 38 fit the first three with χ² = 0.85 (2 d.f., p ≈ 0.65) ([`D_algebra.json`](../verified_data/claude_final_crossaudit/D_algebra.json)).
- **Linear algebra.** The determinant det(v₁₉, v_b) = −3δ_b, and the Poitou–Tate dimension count for the s = 1 case (isotropy forcing f ∈ W ∩ F), are correct as written.

**Not audited.** The statement "κ₁₉ᵦ ≠ 0 at 30 pairs" additionally needs four inputs:

- the κ₁₉ reference (Stein's readout z_{419,19} and the finite–singular transfer);
- Howard's sign convention;
- the reciprocity identity u₁₉y₁₉ + u_b y_b = 0 with y_b ≠ 0 ⇔ δ_b ≠ 0;
- dim Sel₅(E/K) = 3 from Zhang's Lemma 8.4.

I checked none of these. My script's output label says so explicitly: "δ_b ≠ 0 (⇒ κ ≠ 0 only via Codex reciprocity)".

## 2. Multi-field localizations

**Recomputed** ([`B_fields.gp`](../verified_data/claude_final_crossaudit/B_fields.gp), [`B_extra.gp`](../verified_data/claude_final_crossaudit/B_extra.gp), `B_lambdamu*.gp`).

- **The 15 rows.** These are the 13 table rows (q = 7,…,47) and the field-switch rows (−19, 5: 509, 599) and (−19, 13: 6421, 6473). At every row:
  - both primes are admissible;
  - the normalized rows v_c, v_s equal the printed ones exactly;
  - the rows are independent;
  - a generator of the rank-one twist, saturated at q, survives at both primes.
- **Heegner hypothesis.** kronecker(D, 389) = 1 and h(D) = 1 for D = −7, −11, −19.
- **The 857-at-13 field switch.** 857 is admissible for both fields. The −7 twist survives (u = 2) and the −19 twist dies (u = 0), as stated.
- **Cyclotomic invariants.** 389a1 has (λ,μ) = (2,0) at every q from 5 to 47. The −7 twist has (1,0) at q = 11,…,47 and (3,0) at q = 5. Each of these twist values was computed **twice**: through PARI's twist argument, which is Codex's path, and **directly on the conductor-19061 model, 12/12**, an independent code path. For (D,q) = (−11,7), (−19,7), (−19,5) and (−19,13), the twist value is (1,0) through the twist argument only.

**Not audited.**

- Zhang's Theorem 1.1 and Lemma 8.4 applied to the residual system, and Stein's full-image proposition.
- I read the Kato–Greenberg structure argument; it is standard, but I did not check the cited statements.
- The twist Kurihara units 30 at 199 and 58 at 911.

## 3. Signed Cassels–Tate and the 1058c1 resolution (`synthesis/frontier_cassels_tate_sign.md`)

**Recomputed** ([`E_heights.gp`](../verified_data/claude_final_crossaudit/E_heights.gp), [`E_heights.log`](../verified_data/claude_final_crossaudit/E_heights.log), [`D_algebra.py`](../verified_data/claude_final_crossaudit/D_algebra.py)).

- **1050c1 = [1,1,0,5250,112500].** Rank 0, Tam 8, torsion of order 2, and L(1)/Ω_full = 2.000…. This gives the +2 = 8/2² calibration at 11.
- **1058c1 = [1,0,1,0,2], basis and invariants.** With P = (−1,1) and Q = (0,1), the regulator is 0.2062409208043979…, matching Cremona's 0.206240920804398, so P,Q is a basis. Also Tam/T² ≡ 2 (mod 5).
- **1058c1 heights.** The cyclotomic 5-adic heights come from `ellpadicregulator` on single points, divided by log₅6.
  - **G ≡ (68,12;12,26) (mod 125)** and G/2 ≡ (34,6;6,13).
  - In the basis (P, P+Q), **6·G ≡ (33,105;105,83)**, exactly the published matrix.
  - The determinants are 31 and 89, with ratio 19 = (±12)² mod 125. So the published matrix is not ±AᵗGA for any integral unimodular A.
  - Pitfall worth recording: PARI's `ellpadicheight` returns a two-component vector, and taking its first component does **not** give these numbers.
- **1058c1 fresh test.** At (131,151) the rows are (4,1) and (0,1), both Tate weights are 4, and D_I = 1. With ε = (1−α⁻¹)² ≡ 4 and R_γ ≡ 4, I get c₂ = `ellpadicL`(r=2)/(2!·log₅(6)²) ≡ 2. Hence c₂/(εR_γ) = 2 = Tam/T².
- **2834d1, vertical table.** c₀/25 ≡ 4 and c₂ ≡ 4 (mod 5), matching the vertical table.
- **Table arithmetic.** In all eight table rows, the integer mod q equals δ, κ = δ/D, and κV equals (−1)^k·Tam/T² (with Sha_{q′} = 1). That includes the 1141a1 zero. The vertical t² values are 1 and 4.
- **Algebra.** The identifiability argument (J_t versus −J_t) is correct; the sign of t is invisible to every determinant. The vertical formula [T^r] det M = det H_f · q^L · ∏ det U_j passed 60/60 exact random tests. One of my own test errors is worth recording: a plane of exponent q^j contributes 2j to L, not j.

**Verdict.**

- **Arithmetic.** Every recomputed number agrees.
- **Open.** The signed CT values t on 2834d1 and 196794cd1 remain **open**, and the audit agrees with Codex that the determinant data cannot determine them.
- **Assumptions.** The graded derivation assumes **finite primary Sha**, and the boxed formula assumes **finite total Sha**. Step 4 (one integral analytic section and the signed local identification) is a hypothesis, not a theorem.
- **Not recomputed:**
  - the δ integers (−20559, −2048, 44452, −91164, 5507, the level-25 moments, and 307 on 1058c1);
  - det H on the marked bases;
  - everything vertical for 196794cd1;
  - the quintic-model, norm-equation and flex material.
- **History.** The 1058c1 reconstruction by the factor 6 reproduces the printed digits exactly. That it was the historical procedure remains a hypothesis.

## 4. 53295337.a1: minimal length and the signed μ input

**Recomputed** ([`C_mu.gp`](../verified_data/claude_final_crossaudit/C_mu.gp), [`C_mu.log`](../verified_data/claude_final_crossaudit/C_mu.log), [`C2_imprimitive.gp`](../verified_data/claude_final_crossaudit/C2_imprimitive.gp)).

- **The nine conductor-27 doubled real symbols, by a method independent of Codex's 600,000-term Fourier sum.** For each of the six even primitive characters χ mod 27, Birch's formula gives Σ_j χ̄(4^j) m_j = τ(χ̄)L(E,χ,1)/Ω, with `lfuntwist` at conductor 3.9·10¹⁰ (about 6 s per character).
  - The formula is **calibrated exactly**: on 11a1 it matches `msinit` symbols for all six characters to 10⁻²⁹.
  - The three imprimitive Fourier components vanish when a₃ = 0 and L(E,1) = 0. This was **tested on exact symbols**: on 154a1 all class sums are 0, while the a₃ ≠ 0 control 37a1 gives (0, −3, 3).
  - Result: **m = (1,0,0,−2,0,0,1,0,0)**, within 2·10⁻³⁸ of integers. This is identical to Codex's vector, sign included.
- **Mod-3 residue.** 1 − 2g³ + g⁶ = (1 − g³)² ≡ (1 − g)⁶ = T⁶ (mod 3), which is nonzero, so the projected element is not divisible by 3.
- **Point counts.** a₂ = 1, a₃ = 0, #E(F₂) = 2 and #E(F₃) = 4. The characteristic polynomial x² − x + 2 is irreducible mod 3.
- **Selmer rows.** The 4×4 local cube-class determinant is −10 ≡ 2 (mod 3). I checked the arithmetic only; the descent classes A₁, A₂ and their local classes were **not** recomputed.

**Not audited.**

- I did not re-read Kurihara §4.2, the factorization through Φ₃(1+T)·θ⁺ that gives μ⁺ = 0.
- I did not check that the sign Kurihara's Theorem 2.1 requires is the even one.
- The full-image argument at 3, via the I₁ transvection and the irreducible Frobenius at 2, reads correctly.

The minimal-length conclusion (length 4, first unit at 641173, digit 2, which I independently summed in Round 6) follows conditionally on that source statement.

## 5. Theoretical derivation of the weighted determinant (`selmer_determinant_and_sw49k/theory/`)

**Verified exactly** (`D_algebra.py`).

- **Cauchy–Binet coefficient.** [∏X_ℓ] det(Σ X_ℓ b_ℓ v_ℓᵀv_ℓ) = (det U)² ∏ b_ℓ, **300/300**.
- **Complementary-minor identity with shuffle sign.** det B_J = c·ε(I,J)·det A_I, with c independent of I, holds **195/195** over F₅, F₇ and F₁₃.
- **Cayley–Hamilton step, by hand.** (F−1)²Z = (a−2)(F−1)Z − #E(F_h)Z, and (a−2)x = 0 because a ≡ 2 and x ∈ E[p]. So the comparison sends the finite generator to −T_h.
- **Numerical support.** My Round-5 check (144/144) and Codex's 495-quartet census.

**Theory inputs.**

- **Sakamoto, *The theory of Kolyvagin systems for p = 3*, JTNB 36 (2024) 919–946** is explicitly a p = 3 theory.
  - Theorem 4.4 (p = 3, residually self-dual, coisotropic) gives KS₁ free of rank 1.
  - Theorem 6.7 gives connectivity of the graph 𝒳⁰, under (H.1)–(H.3), (H.SD), cartesian, χ = 1 and coisotropic.
  - I confirmed this from the paper via an extraction query. I did **not** independently read the definition of 𝒳⁰'s edges, that is, whether the edge maps are nonzero.
- **Kataoka's Theorem 6.1**, integral interpolation in the Néron period at supersingular p = 3, was **not** read.
- **Local-weight orientation.** The cup-product sign identification is supported numerically only.

**Observation.** The note's "explicit failure without a primitivity hypothesis", 244a1 at p = 3, has Tamagawa product 3 = p. It is therefore the known Tamagawa obstruction (Kim Conj. 1.9 / BCGS; my H1 on 1141a1), and the note could say so.

## 6. Items not audited in this pass

- **The general core-graph specialization** beyond the linear algebra in §5.
- **The new conductor-19 transfer** (finite–singular transfer with the twist point).

These remain on the queue for a third agent.

## 7. LMFDB overlap of the 17 rank-2 curves with Sha[2] ≅ (Z/2)²

[`F_lmfdb.json`](../verified_data/claude_final_crossaudit/F_lmfdb.json).

- **Method.** I queried the LMFDB `ec_curvedata` API by conductor, which returns every curve, and hence every isogeny class, of that conductor. Both positive controls were found: 53295337.a1 = [1,−1,0,94,9] and 389.a1.
- **Result.** **0 of the 17 conductors appear.** These curves are absent from LMFDB.
- **Caveat.** The five with N < 10⁸ (24493528, 63183133, 65452760, 91427874, 95213593) have |Δ| ≤ 1.2·10⁹ ([`H_sw_range.log`](../verified_data/claude_final_crossaudit/H_sw_range.log)). That is inside the Stein–Watkins search range (N ≤ 10⁸, |Δ| ≤ 10¹²), so they are probably already in that database, which I did not check.
- **Wording.** Call the curves "absent from LMFDB", not "new".

## 8. Lean 4 replay

[`G_lean_replay.txt`](../verified_data/claude_final_crossaudit/G_lean_replay.txt).

- **What was built.** A scratch copy of `RankTwoBSD/`, rebuilt twice: at `d325756` and again after merging `138e756`, rebuilt **offline** against the existing Mathlib packages of the authoring tree. The `lake-manifest` revisions are identical, and the packages were linked by a junction that I removed afterwards. I confirmed the target tree was unmodified. `RankTwoBSD/` in the repository was not touched.
- **Build.** 5,622 jobs completed at `138e756`. `lake build RankTwoBSD.Examples` succeeded, and `lake env lean Audit.lean` exits 0.
- **Axioms.** All **29** listed theorems depend only on `propext`, `Classical.choice` and `Quot.sound`: 20 at `d325756`, plus the 9 new `SelmerDeterminant` results. There is no `sorryAx` and no `sorry` in the sources. This agrees with Codex's release count of 29.
- **Scope.** This is not the documented `lake exe cache get` route. The theorem is conditional: the arithmetic inputs are structure fields, and the package does not construct the 389a1 certificates.

## Suggested wording for pp. 20–21 (for Codex; `paper/` was not edited)

The revised text (after `9a2307b`) already lists the three open items accurately. I suggest appending:

> A second independent recomputation (Claude, 1 December 2026, `synthesis/claude_final_crossaudit.md`) reproduced the local arithmetic of all 38 two-prime rows at \(q=5\) and of the 15 multi-field rows, the twist invariants \((\lambda,\mu)\) by a direct computation on the conductor-19061 model, the nine conductor-27 symbols of \(53295337.\mathrm a1\) by twisted \(L\)-values, the 1058c1 height matrix and published digits, and the exact linear algebra of the weighted-determinant derivation. The global Kolyvagin inputs (the \(\kappa_{19}\) reference, reciprocity, and Zhang's dimension lemma), Kurihara's sign in Theorem 2.1, Kataoka's integral interpolation at \(p=3\), the general core-graph specialization and the conductor-19 transfer have not been independently audited. The signed Cassels–Tate values remain open.

In item (i), the nine level-27 symbols are now independently confirmed; only the source-level step (Kurihara §4.2 and the sign in his Theorem 2.1) remains. In item (ii), the linear algebra is confirmed and the arithmetic identification is not. Item (iii) is unchanged.

## Discovery notes (30% exploration)

- **[VERIFIED NUMERICALLY] Twisted L-values recover modular symbols.** The method recovers modular symbols at composite modulus with no `msinit`, once the imprimitive components are handled by the a_p distribution relation. Calibration: exact on 11a1 against `msinit` symbols. This makes Kurihara-type symbols reachable at conductors around 10⁸ (about 6 s per character) and directly serves the open q = 2 lead on 63183133.
- **[PITFALL] `ellpadicheight`.** It returns a two-component vector, and taking its first component gives wrong Gram matrices. Use `ellpadicregulator` on single points.
- **[PITFALL] Shell escaping.** Shell heredocs in this environment collapse `\\` to `\`, which breaks GP comments. Use `/* */` comments, and never write `*/` inside one.
