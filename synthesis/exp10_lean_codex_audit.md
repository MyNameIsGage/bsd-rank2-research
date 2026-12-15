# Experiment 10 · Independent Lean audit

**PASS** for the abstract first-column and local torsion results. Codex, 2026-12-15.
Audited `45191a3` as incorporated in `7430f2e`. The Lean sources are unchanged.

## Build and inventory

The [clean build](../verified_data/exp10_lean_codex_audit/build.log) rebuilt the six library modules and root with Lean 4.36.0 and Mathlib `fc4f59e5`. All nine cached dependencies matched the manifest. Zero errors, warnings, `sorry` or custom axioms. The [strict audit](../verified_data/exp10_lean_codex_audit/audit.log) returned 66 distinct `#print axioms` results. 65 use `propext`, `Classical.choice` and `Quot.sound`. `unit_series_neg_quot_mod_sq` uses only the first and last.

**66 is a package selection.** Against the 37 checks at `dc9eda4`, the 29 additions comprise 10 series results, 4 `LocalProPGroup` theorems, 8 `FirstColumnInputs` theorems and 7 examples. The first three groups are the 22 theorem commands in [FirstColumnLemma.lean](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/FirstColumnLemma.lean). The `Audit.lean` header's “all exported” is too broad. The six modules contain 81 public `theorem` commands, 30 public lemmas and 11 private lemmas. An [independent sweep](../verified_data/exp10_lean_codex_audit/Inventory.log) checked all 391 loaded declarations owned by those modules, including generated declarations, against the same axiom allowlist.

## Hypotheses and proof

For prime `p`, `G` is additive abelian and `E1` an additive subgroup. The additive equivalence `logDivP` identifies `E1` with ℤₚ, hence it is torsion-free and divisibility by `p` is detected by reduction. `hU_not_mem` and `hpU_mem` give the class of `U` exact order `p`. `hcyclic` makes it generate the quotient. These conditions leave splitting undecided.

A nonzero point killed by `p` has form `kU + e` with `e ∈ E1` and `p ∤ k`. Bézout gives `pU ∈ pE1`. Conversely, if `pU = pe`, then `U − e` is nonzero and killed by `p`. The unit relation `hlog_U` transfers this test to `w₀`. The nonsplit model `(ℤₚ, pℤₚ, 1)` with log division by `p` and the split model `(ℤ/p × ℤₚ, 0 × ℤₚ, (1,0))` with second projection realize opposite outcomes. Both compile at 5. [Removing generation](../verified_data/exp10_lean_codex_audit/Generation.lean) breaks the forward implication for every prime.

For `p ≥ 5` write `L = p u_L` and `A = G₁(e*)`. Substitution of `ht_log`, `hlogDenom` and `hlogSeriesQuot` into `hPolarize` gives
\[
2M^2 A_{i0}\equiv -2M u_L^{-1} h_1 h_0^{-1} w_i\pmod p.
\]
Cancelling the unit `2M²` gives the claimed sign and scalar. The adapter supplies both proved fields to the legacy criterion. No circular use was found. The [example constructor](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/Examples.lean#L398) uses `hcol` to synthesize compatible logarithm data for four rank-two models. This tests consistency only. The general proof never calls it.

## Boundary and replay

The [root README](../README.md), [package README](../formal/lean4/anomalous_e2_invariance/README.md), [board](../BOARD.md) and [v3 outline](../paper/v3_outline.md#section-8--machine-checked-lean-4-formalizations) now distinguish the selected checks and conditional result. Lean assumes the adapted height and log data, symmetry, unit coefficients, expansions and polarization. The Miller lift requires a specified reduction and nonzero slope expression. No topology, realization on an elliptic curve, geometric nonvanishing, division polynomials, PARI/GP computation or Iwasawa Main Conjecture input is certified here. No external preprint is needed for this abstract implication.

From `formal/lean4/anomalous_e2_invariance/` with pinned dependencies available, run the following. [verify.py](../verified_data/exp10_lean_codex_audit/verify.py) cross-checks the saved outputs against source and Git history.

```sh
lake clean AnomalousE2Invariance
lake --no-cache build
lake env lean -DwarningAsError=true Audit.lean
lake env lean -DwarningAsError=true ../../../verified_data/exp10_lean_codex_audit/Inventory.lean
lake env lean -DwarningAsError=true ../../../verified_data/exp10_lean_codex_audit/Generation.lean
python ../../../verified_data/exp10_lean_codex_audit/verify.py
```
