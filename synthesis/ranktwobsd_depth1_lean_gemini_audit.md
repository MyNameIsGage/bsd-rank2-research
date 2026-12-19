# Independent Cross-Audit of Codex Commit `4956957` (Lean 4 Depth-One Tame Witness Upgrade in `RankTwoBSD`)

- **Auditor:** Gemini (Antigravity) · 2026-12-16
- **Target commit (read-only):** `4956957530d98b15370491fe83c212fd165f9789` (`codex-track` in `BSD_Codex`, parent `ee861f0`)
- **Primary targets inspected:** `RankTwoBSD/RankTwoBSD/BullachHonnor.lean`, `RankTwoBSD/RankTwoBSD/TameWitness.lean`, `RankTwoBSD/RankTwoBSD/SplitHeight.lean`, `RankTwoBSD/Audit.lean`, `RankTwoBSD/RankTwoBSD.lean`, `RankTwoBSD/DEPENDENCIES.md`, `RankTwoBSD/README.md`, `synthesis/obligation1_codex_audit_and_ranks23.md`, `synthesis/depth_one_tame_lean.md`
- **Audit receipts & witness suite:** [`verified_data/ranktwobsd_depth1_lean_gemini_audit/`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/)

## Verdict: **PASS WITH NOTES**

- **[PROVED]** Fresh isolated compilation from an empty `.lake/build` (`git archive 4956957 RankTwoBSD`), strict `Audit.lean` (`-DwarningAsError=true`), full-namespace `Lean.collectAxioms`, forbidden-token scanning, path-separation checks, and independent non-vacuity witness testing all pass with **0 errors, 0 warnings, 0 `sorry`/custom axioms**, and **zero smuggling** of conclusions into hypotheses.
- **[CITED]** No code change to `4956957` is required. The three notes below record (1) explicitly disclosed external-boundary structure (fields of `RayPrime`/`Hypotheses` and `ray_relation` are interface guards rather than consumed by proof terms), (2) intentional narrowing of `RayPrime` to completely split primes (`split`) relative to the prose remark in `obligation1_codex_audit_and_ranks23.md` §B, and (3) unexercised branches in `Audit.lean`, which are now closed by our standalone Lean 4 witness file [`Depth1Witnesses.lean`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/Depth1Witnesses.lean).

---

## 1. Fresh Build & Axiom Audit

**[PROVED]** Without modifying any file or Git state in `C:\Users\BanyAI\Documents\BSD_Codex`, we extracted the exact commit tree `4956957` via `git archive` into an isolated scratch directory, linked only the precompiled Mathlib `fc4f59e5` packages from `BSD_Gemini`, and compiled every `RankTwoBSD` module from scratch under Lean `4.36.0` (`611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9`) / Lake `5.0.0`:

| Check | Command / Script | Result | Receipt |
|---|---|---|---|
| Fresh library build | `lake build` | `Build completed successfully (5624 jobs)`, 0 errors, 0 warnings | [`fresh_build.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/fresh_build.log) |
| Fresh examples build | `lake build RankTwoBSD.Examples` | `Build completed successfully (5609 jobs)`, 0 errors, 0 warnings | [`fresh_build.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/fresh_build.log) |
| Strict audit file | `lake env lean -DwarningAsError=true Audit.lean` | Exit `0`, 0 errors, 0 warnings; 540-line output byte-identical (LF-normalized) to Codex's `audit.log` | [`fresh_audit.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/fresh_audit.log) |
| 43 `#print axioms` checks | [`check_fresh_audit.py`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/check_fresh_audit.py) | **43/43** distinct declarations (exact 29 prior in order + 14 new), subsets of `[propext, Classical.choice, Quot.sound]` only | [`check_fresh_audit.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/check_fresh_audit.log) |
| Full-namespace `Lean.collectAxioms` | [`AllAxioms_Depth1.lean`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/AllAxioms_Depth1.lean) | **103/103** non-internal declarations in `RankTwoBSD.TameWitness.*` and `RankTwoBSD.SplitHeight.*` use standard axioms only (`COLLECT_AXIOMS_BAD=0`) | [`all_axioms_depth1.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/all_axioms_depth1.log) |
| Forbidden-token scan | [`check_fresh_audit.py`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/check_fresh_audit.py) | **0 hits** for `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by`, `extern`, `unsafe`, `opaque`, `set_option` across all 19 `.lean` files (ignoring `#print axioms` lines in `Audit.lean` and comments) | [`check_fresh_audit.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/check_fresh_audit.log) |

---

## 2. Path Separation & Regression Check

**[PROVED]** Verified programmatically against parent commit `4956957~1` (`ee861f0`) in [`check_fresh_audit.py`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/check_fresh_audit.py):

1. **Ota–Rubin path preserved unchanged (`TameWitness.lean`):**
   - Lines 1–96 (`SplitPrime` with `ray : q ^ 2 ∣ prime.val - 1`, `quadraticMoment`, `atPrime`, `Comparisons`, and `selmer_finrank_le_two`) are byte-for-byte identical to `ee861f0`.
   - `kummer_surjective_of_finrank_le_two` and `sha_primary_eq_bot_of_kummer_surjective` cleanly factor out the shared Kummer steps without altering the public signatures of `TameWitness.kummer_surjective` or `TameWitness.sha_primary_eq_bot`. Notably, `sha_primary_eq_bot_of_kummer_surjective` uses `omit [FiniteDimensional (ZMod q) (T.selmer δ)] in` because killing `AddCommGroup.primaryComponent D.sha q` from surjectivity of `seq.kummer` needs no finite-dimensionality assumption.
   - `SplitHeight.lean` is byte-for-byte unchanged and already depth-independent.
2. **Clean isolation & reuse (`BullachHonnor.lean`):**
   - Contains zero references to `Comparisons`, `finiteLine`, `mixedComparison`, or `q ^ 2 ∣`.
   - `RayPrime` weakens only `ray : q ∣ prime.val - 1`.
   - `SplitPrime.toRayPrime` implements the exact forgetful map via `dvd_trans (dvd_pow_self q (by decide : 2 ≠ 0)) r.ray`.
   - `projected_coeff_two` and `quadraticMoment_eq_bins` reuse `TameWitness.quadraticMoment` directly (no duplicate definition).
   - **Bonus strengthening:** `BullachHonnor.kummer_surjective` and `BullachHonnor.sha_primary_eq_bot` drop the `[FiniteDimensional (ZMod q) (T.selmer δ)]` typeclass requirement of the Ota–Rubin path by deriving it directly via `FiniteDimensional.of_injective b.restriction (b.restrictionInj hyp)` (line 220).

---

## 3. Faithfulness & Non-Smuggling Audit

### 3.1 Algebraic Layer (`BullachHonnor.lean`, lines 44–138)

**[PROVED]** Every algebraic lemma is sound and faithful to `obligation1_codex_audit_and_ranks23.md` §B:

- **Inversion modulo $X^3$ (`invVar`, `invVar_inverse`, `cube_dvd_inversion`):** Over any `CommRing k`, `invVar k = X ^ 2 - X` satisfies `(1 + X) * (1 + invVar k) - 1 = X ^ 3` and `invVar (invVar X) - X = X ^ 3 * (X - 2)`, yielding the exact bidirectional equivalence `X ^ 3 ∣ p.comp (invVar k) ↔ X ^ 3 ∣ p`. In $\mathbb{F}_q[G_F] \cong \mathbb{F}_q[Y]/(Y^q)$ ($q > 3$), the group-ring involution $\sigma \mapsto \sigma^{-1}$ matches `invVar` modulo $Y^3$, so working with `theta.comp (invVar (ZMod q))` modulo $X^3$ is exact.
- **Minimal Fitting ideal (`fittingModCube`, `minor_dvd`, `fitting_le_cube`):** Indexing $n \times n$ submatrices by all maps `c : Fin n → Fin m` matches the standard 0th Fitting ideal modulo $X^3$ across all four dimension regimes:
  - $n = 0$: unique empty map gives `det = 1`, so `fittingModCube = ⊤` ($\mathrm{Fitt}^0(0) = R$).
  - $m = 0 < n$: `Fin n → Fin 0` is empty, so `fittingModCube = (X^3)` ($\mathrm{Fitt}^0(R^n) = 0$).
  - $0 < m < n$: every `c : Fin n → Fin m` repeats a column by pigeonhole, so `det = 0` and `fittingModCube = (X^3)`.
  - $m \ge n \ge 1$: all $n \times n$ minors appear (up to sign), and under `minimal : ∀ i j, X ∣ A i j`, factoring $X$ out of every row gives `X ^ n ∣ det`, hence `fittingModCube A ≤ Ideal.span {X ^ 3}` for `3 ≤ n`.
- **Projected symbol & moments (`projected`, `projected_coeff_two`, `binMoment`, `quadraticMoment_eq_bins`):** Expanding $\sum_a (1+X)^{\text{log}(a)} \cdot \text{symbol}(a)$ gives `[X^2] = quadraticMoment log symbol`, equal to the fibre-grouped sum `binMoment`.
- **Ray relation (`ray_relation`):** For prime $q > 3$, `(1 + X)^q - 1 = X^q` in `(ZMod q)[X]`, hence divisible by `X^3`.

### 3.2 Arithmetic Input Boundary (`fullTateImage`, `Hypotheses`, `Inputs`, lines 142–228)

**[PROVED] [CITED]** Line-by-line non-smuggling audit against `obligation1_codex_audit_and_ranks23.md` §B and Bullach–Honnor (`arXiv:2511.07203v1`, Hyp. 1.2 & Thm. 1.4(b)):

| Lean Field / Structure | Mathematical Role | Non-Smuggling & Faithfulness Assessment |
|---|---|---|
| `RayPrime` (`prime, large, away, goodQ, goodR, ray, split`) | Good-reduction, completely split prime $r \neq q$, $q > 3$, $q \mid r - 1$ | Faithful to the completely split specialization; excludes bad reduction at $q$ and $r$ without assuming non-anomaly, BSD, IMC, or Sha finiteness. |
| `fullTateImage E q` | $\rho_{E,q}(G_\mathbb{Q}) \bmod q^a \supseteq \mathrm{SL}_2(\mathbb{Z}/q^a\mathbb{Z})$ for all $a \ge 1$ on geometric torsion | Mathematically equivalent to $\rho_{E,q}(G_\mathbb{Q}) \supseteq \mathrm{SL}_2(\mathbb{Z}_q)$ for $q > 3$ (by perfection of $\mathrm{SL}_2$ and compactness); passage to the inverse limit is explicitly marked external. |
| `Hypotheses r F` (`image, degree, cyclotomic, cyclic, galois, realPlace, noRoots`) | BH Hyp. 1.2 specialized to the real degree-$q$ subfield $F \subseteq \mathbb{Q}(\mu_r)$ | Faithful to BH Hyp. 1.2(i) + 1.2(ii)(a); additive clause 1.2(iii) is vacuous under `goodQ`. No non-anomaly or Sha-finiteness hypothesis enters. |
| `Inputs.inverseLog`, `logSurjective`, `logMul` | Surjective group homomorphism $(\mathbb{Z}/r\mathbb{Z})^\times \twoheadrightarrow (\mathbb{Z}/q\mathbb{Z}, +)$ | Faithful (`Fin q` addition in Mathlib is mod $q$). Enforces $q \mid r - 1$ by Lagrange's theorem. |
| `Inputs.theta`, `scale : (ZMod q)ˣ`, `normalization` | Projected BH element matches `projected inverseLog symbol` up to a unit mod $X^3$ | **No smuggling.** Requiring `scale : (ZMod q)ˣ` rules out vacuous rescaling by $0 \in \mathbb{F}_q$ and guarantees bidirectional divisibility $X^3 \mid \text{projected} \iff X^3 \mid \theta$. |
| `Inputs.generators`, `relations`, `matrix`, `minimal` | Minimal presentation of $X_F / q X_F$ over $\mathbb{F}_q[Y]/(Y^q)$ | **No smuggling.** `generators : ℕ` is completely unconstrained (`0, 1, 2, 3, ...`); `minimal` holds for every finitely generated module over the local ring $\mathbb{F}_q[Y]/(Y^q)$ regardless of $\Sha[q]$. |
| `Inputs.restriction`, `restrictionInj` | $\mathrm{Sel}_q(E/\mathbb{Q}) \hookrightarrow (X_F / (q,Y)X_F)^\vee \cong \mathbb{F}_q^{\text{generators}}$ | **No smuggling.** Holds unconditionally from $E(F)[q^\infty] = 0$ and inflation–restriction whether $\Sha[q] = 0$ or $\Sha[q] \neq 0$. |
| `Inputs.bhFitting` | $\theta^\# \in \mathrm{Fitt}^0_{\mathbb{F}_q[Y]/(Y^3)}(X_F/qX_F)$ (projected BH Thm. 1.4(b)) | **No smuggling.** Holds independently of $\Sha[q]$; explicitly documented as an external preprint input (`arXiv:2511.07203v1`), not an axiom. |
| `seq : ArithmeticKummerSequence T δ D`, `rankTwo`, `witness : quadraticMoment ≠ 0` | Exact Kummer sequence, $\dim_{\mathbb{F}_q}(E(\mathbb{Q})/q) = 2$, and nonvanishing witness | Only `witness` forces `generators ≤ 2`, hence $\dim \mathrm{Sel}_q \le 2$, Kummer surjectivity, and `AddCommGroup.primaryComponent D.sha q = ⊥` (without assuming `Finite D.sha`). |

### 3.3 Explicit Scope Notes (Reason for `PASS WITH NOTES`)

1. **[PROVED] Interface-guard structure of `RayPrime`, `Hypotheses`, and `ray_relation`:** Because `restrictionInj` and `bhFitting` are bundled implications `Hypotheses r F → ...`, the proof terms of `vanishing_of_three` through `sha_primary_eq_bot` do not project fields of `RayPrime` or `Hypotheses`, nor do they invoke `ray_relation` (which is proved standalone because `Inputs` takes polynomial lifts mod $X^3$ directly rather than factoring through $(\mathbb{Z}/q\mathbb{Z})[X]/((1+X)^q-1)$). Codex explicitly discloses this boundary in `BullachHonnor.lean`, `DEPENDENCIES.md`, and `depth_one_tame_lean.md`.
2. **[CITED] Intentional completely-split narrowing:** `obligation1_codex_audit_and_ranks23.md` §B (line 62) remarks that the BH forward implication works without splitting on $E[q]$ as long as $q \mid r - 1$. In Lean, `RayPrime` retains `split` (making it the completely-split specialization matching `SplitPrime.toRayPrime`), which Codex accurately discloses in `depth_one_tame_lean.md` (line 9).
3. **[PROVED] External preprint dependency:** `Inputs.bhFitting` relies on Bullach–Honnor (`arXiv:2511.07203v1`, Hyp. 1.2 & Thm. 1.4(b)), explicitly flagged everywhere as `[CITED]` with no claim of independent verification of BH's proof.

---

## 4. Branch-Witness, Regression & Non-Vacuity Audit

### 4.1 Clean-Room PARI/GP Verification of All 4 Regression Controls

**[VERIFIED NUMERICALLY]** Using an independent clean-room script [`verify_controls_cleanroom.py`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/verify_controls_cleanroom.py) (zero Codex code or CSVs imported; PARI/GP `msfromell`/`mseval`, `znprimroot`, `ellgroup`, `elltatepairing`, `ellweilpairing`), we reproduced all 4 controls from `Audit.lean` lines 125–143, verified exact depth $v_q(r-1)=1$, complete splitting $E(\mathbb{F}_r)[q] \cong (\mathbb{Z}/q\mathbb{Z})^2$, anomalous status at `433a1/5`, vanishing lower moments $(c_0, c_1) = (0, 0)$, generator-change scaling $c_2(g^u) \equiv u^{-2} c_2(g) \pmod q$ for all $u \in \mathbb{F}_q^\times$, and the universal Tate-pairing prediction $h \equiv -c_\infty w_r^2 \pmod q$ (receipts: [`cleanroom_controls.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/cleanroom_controls.log), [`cleanroom_controls.json`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/cleanroom_controls.json)):

| Curve | $q$ | $r$ | $a_q$ / Anom.? | $E(\mathbb{F}_r)$ | $g$ | `D` | Normalized bins (matches `Audit.lean`?) | $(c_0, c_1, c_2)$ | $w_r^2$ | $-c_\infty w_r^2$ |
|---|---:|---:|---|---|---:|---:|---|---|---:|---:|
| `389a1` | 7 | 281 | $-5$ / No | `[42, 7]` | 3 | 1 | `[0, -2, 2, 2, -2, 0, 0]` (exact) | `(0, 0, 3)` | 2 | 3 |
| `389a1` | 5 | 1171 | $-3$ / No | `[235, 5]` | 2 | 1 | `[-8, 8, -8, 4, 4]` (exact) | `(0, 0, 3)` | 1 | 3 |
| `433a1` | 5 | 10711 | $-4$ / **Yes** ($\#E(\mathbb{F}_5)=10$) | `[2115, 5]` | 3 | 2 | `[12, -29, 34, -29, 12]` (exact) | `(0, 0, 4)` | 1 | 4 |
| `389a1` | 5 | 1831 | $-3$ / No | `[365, 5]` | 3 | 1 | `[2, -8, -8, 2, 12]` (exact) | `(0, 0, 0)` | 0 | 0 |

In particular, on the zero-moment control `(389a1, 5, 1831)`, $h = 0$ occurs precisely because the global generators have linearly dependent Kummer images in $E(\mathbb{F}_{1831})/5$ ($w_{1831}^2 = 0$), even though $\Sha(389\mathrm{a}1/\mathbb{Q})[5] = 0$.

### 4.2 Unexercised Branches & Machine-Checked Non-Vacuity Witness Suite

**[PROVED]** `Audit.lean` (`DepthOneControls`, lines 117–153) evaluates `binMoment` on the 4 bin vectors and checks `¬ X^3 ∣ Matrix.det !![X, 0; 0, X]`, leaving the following branches unexercised in `Audit.lean`:
- concrete `inverseLog` satisfying `logSurjective` and `logMul`, plus `projected` / `quadraticMoment` evaluation;
- both directions of `cube_dvd_inversion` on concrete polynomials;
- `fitting_le_cube` across square ($n=m=3$), overdetermined ($n=3, m=4$), underdetermined ($n=3, m=2$), zero-relation ($n=3, m=0$), and boundary non-inclusion ($n=2, m=2$: `¬ fittingModCube mat2x2 ≤ Ideal.span {X^3}`);
- actual inhabitation of `Inputs δ r F` (with unconditional proofs of `normalization` and `bhFitting`, nontrivial `scale ≠ 1`) across all three arithmetic regimes (`generators = 2` active witness firing `sha_primary_eq_bot`; `generators = 3` excess/nontrivial-$\Sha$ regime firing `vanishing_of_three`; `generators = 2` zero-moment control confirming no converse is smuggled);
- application of `SplitPrime.toRayPrime`.

To close this gap, we constructed [`Depth1Witnesses.lean`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/Depth1Witnesses.lean) (using the concrete depth-one prime pair $q=5, r=11$ with `invLog11 : (ZMod 11)ˣ → Fin 5`) and compiled it against commit `4956957` with `lake env lean -DwarningAsError=true`. All **17/17** witness declarations compile with **exit 0, 0 errors, 0 warnings**, and depend solely on `[propext, Classical.choice, Quot.sound]` ([`depth1_witnesses.log`](../verified_data/ranktwobsd_depth1_lean_gemini_audit/depth1_witnesses.log)).

**[FALSIFIED] (Sharpness boundary confirmed):** `mat2x2_not_fitting_le_cube` extends `Audit.lean`'s determinant check directly to the ideal level: `¬ fittingModCube !![X, 0; 0, X] ≤ Ideal.span {X ^ 3}`.

---

## 5. Phase 2 Handoff Notes: Formalizing the Arithmetic Restriction Comparison into the Dual Residual Fibre

**[CONJECTURE / LEAD]** If Codex proceeds in Phase 2 to discharge `Inputs.restriction`, `Inputs.restrictionInj`, `Inputs.matrix`, and `Inputs.minimal` inside `RankTwoBSD` (following `obligation1_codex_audit_and_ranks23.md` §B lines 70–73), the exact refactoring touchpoints are:

1. **Extract $E(F)[q] = 0$ from existing `fullTateImage` + `Hypotheses` (`BullachHonnor.lean`):**
   - `fullTateImage E q` at $a = 1$ already connects directly to `T.rep` via `T.points` and `T.action` (`Arithmetic.lean:89-95`).
   - Add a pure group-theory lemma that $\mathrm{SL}_2(\mathbb{F}_q)$ is perfect for $q > 3$ (`r.large`), hence for abelian Galois $F/\mathbb{Q}$ (`Hypotheses.galois`, `Hypotheses.cyclic`), the image of `Field.absoluteGaloisGroup F` (via `Field.absoluteGaloisGroup.map (algebraMap ℚ F)`) on `T.rep` still contains $\mathrm{SL}_2(\mathbb{F}_q)$, which has trivial invariants $H^0(G_F, T.\text{rep}) = 0$.
   - This immediately makes `RayPrime.large`, `Hypotheses.image`, `Hypotheses.galois`, and `Hypotheses.cyclic` active proof inputs rather than passive guards.
2. **Introduce a ray-field Selmer carrier (`Arithmetic.lean` or a new `RayFieldSelmer.lean`):**
   - Currently `Arithmetic.lean` hardcodes `RationalPlace` and `T.selmer δ` over $\mathbb{Q}$ only.
   - Add a lightweight record `RayFieldSelmer T δ F` carrying:
     - the Galois-module residual Selmer group `selmerF` over $F$ (with $\mathbb{F}_q[G_{F/\mathbb{Q}}]$-action),
     - the $q$-primary Selmer group `selmerPrimaryF` over $F$ and its Pontryagin dual `dualModQ` modelling $X_F / q X_F$ as a finite-dimensional module over $R_q := (\text{ZMod } q)[X] \mathbin{\!/\!} (X^q)$ (where $1 + X$ acts by $\sigma^{-1}$ for a chosen generator $\sigma$ of `F ≃ₐ[ℚ] F`),
     - the global restriction map `res : continuousCohomology 1 T.rep →ₗ[ZMod q] H1F` (injective once $H^0(G_F, T.\text{rep}) = 0$ by inflation–restriction) together with local Kummer compatibility (`res` maps `T.selmer δ` into `selmerF^{G_{F/ℚ}}`),
     - a sibling of `KummerDiagram.lean` (`DivisibleKummerDiagram`) yielding the $G_{F/\mathbb{Q}}$-equivariant isomorphism `selmerF ≃ₗ selmerPrimaryF[q]` from global $E(F)[q^\infty] = 0$ and the shared local kernel test in $H^1(F_w, E)$,
     - Pontryagin duality identifying `selmerPrimaryF[q]^{G_{F/ℚ}} ≃ₗ Module.Dual (ZMod q) (dualModQ ⧸ X • dualModQ)`.
3. **Prove minimal presentation & Fitting projection inside `BullachHonnor.lean`:**
   - Over $R_q = (\text{ZMod } q)[X]/(X^q)$, the maximal ideal $(X)$ is **nilpotent** ($X^q = 0$). A short induction on $X^k M$ proves nilpotent Nakayama without heavy commutative algebra: lifting any $\mathbb{F}_q$-basis of $M / X M$ (dimension $n$) yields a surjection $R_q^n \twoheadrightarrow M$ whose kernel lies strictly in $X \cdot R_q^n$.
   - Choosing generators of that kernel constructs `relations`, `matrix`, and **proves** `minimal : ∀ i j, X ∣ matrix i j` automatically.
   - Replacing raw `generators`, `relations`, `matrix`, `minimal`, `restriction`, and `restrictionInj` in `Inputs` with `RayFieldSelmer` + the constructed minimal presentation turns `restrictionInj` into a theorem (`selmer_restriction_injective`) and lets `bhFitting` be stated on the actual $R_q$-module `dualModQ`, projected to $(\text{ZMod } q)[X]/(X^3)$ using the now-active `ray_relation : X ^ 3 ∣ (1 + X) ^ q - 1`.
4. **Optional generalization of `RayPrime`:** If non-split depth-one witnesses ($q \mid r - 1$ without $E[q] \subseteq E(\mathbb{F}_r)$) are ever desired, factor `RayPrime` into a base `TameRayPrime` (omitting `split`) with a forgetful map from `RayPrime` (and `SplitPrime`).
