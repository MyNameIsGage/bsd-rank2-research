module

public import ArbitraryRankReduction.StirlingConversion
public import ArbitraryRankReduction.DepthReduction
public import ArbitraryRankReduction.FreezingDepth

/-!
# Concrete Non-Vacuity Witnesses and Numerical Checks (`r = 4`, `p = 5, 7`)

Verifies non-vacuity of `ParentDepthData` at `p = 7, r = 4` (the first exceptional
ordinary prime on the rank-4 curve `234446a1`) and checks concrete Stirling conversions
and sharp freezing-depth witnesses at `p = 5, 7`.
-/

@[expose] public section

namespace ArbitraryRankReduction.Examples

instance fact_prime_five : Fact (Nat.Prime 5) := ⟨by decide⟩
instance fact_prime_seven : Fact (Nat.Prime 7) := ⟨by decide⟩

/-! ### Stirling Conversion Checks (`234446a1`, rank 4) -/

/-- Exact signed Stirling numbers for `r = 4`: `s(4,1)=-6, s(4,2)=11, s(4,3)=-6, s(4,4)=1`. -/
theorem stirling1_rank4 :
    stirling1 4 1 = -6 ∧ stirling1 4 2 = 11 ∧ stirling1 4 3 = -6 ∧ stirling1 4 4 = 1 := by
  decide

/-- On `234446a1` at `p = 7` (`c_∞ = 2`, `c_4 ≡ 21`, `M_4 ≡ 28 mod 49`),
the lower-vanishing identity `c_∞ * 4! * c_4 ≡ M_4 (mod 49)` holds. -/
theorem rank4_p7_moment_check : ((2 * 24 * 21 : ℕ) : ZMod 49) = 28 := by decide

/-- On `234446a1` at `p = 5` (`c_∞ = 2`, `c_4 ≡ 11`, `M_4 ≡ 3 mod 25`),
`c_∞ * 4! * c_4 ≡ M_4 (mod 25)` holds. -/
theorem rank4_p5_moment_check : ((2 * 24 * 11 : ℕ) : ZMod 25) = 3 := by decide

/-! ### Sharp Freezing-Depth Checks (`3 + ⌊log_p r⌋`) -/

/-- For `p = 7, r = 4`, `freezingDepth 7 4 = 3`: shifts by `7² = 49` freeze `C(y, 4) mod 49`,
while shift `7` fails at `y = 3` (`C(10, 4) = 210 ≡ 14 ≠ 0 = C(3, 4) mod 49`). -/
theorem freezing_p7_r4 :
    freezingDepth 7 4 = 3 ∧
      (∀ y : ℕ, (Nat.choose (y + 49) 4 : ZMod 49) = (Nat.choose y 4 : ZMod 49)) ∧
      (Nat.choose (3 + 7) 4 : ZMod 49) ≠ (Nat.choose 3 4 : ZMod 49) := by
  refine ⟨by decide, fun y => ?_, by decide⟩
  exact choose_add_congr_mod_p_sq (p := 7) (r := 4) (y := y) (h := 49) (by decide)

/-- Boundary transition at `p = 5, r = 5`: `freezingDepth 5 5 = 4`;
depth 3 (`h = 25`) fails at `y = 0` (`C(25, 5) ≡ 5 ≠ 0 mod 25`), while depth 4 (`h = 125`) freezes. -/
theorem freezing_p5_r5 :
    freezingDepth 5 5 = 4 ∧
      (∀ y : ℕ, (Nat.choose (y + 125) 5 : ZMod 25) = (Nat.choose y 5 : ZMod 25)) ∧
      (Nat.choose (0 + 25) 5 : ZMod 25) ≠ (Nat.choose 0 5 : ZMod 25) := by
  refine ⟨by decide, fun y => ?_, by decide⟩
  exact choose_add_congr_mod_p_sq (p := 5) (r := 5) (y := y) (h := 125) (by decide)

/-- Higher log layer `p = 5, r = 25`: `freezingDepth 5 25 = 5` (`m = 2`). -/
theorem freezing_p5_r25 : freezingDepth 5 25 = 5 := by decide

/-! ### Non-Vacuity Witness for `ParentDepthData 7` (`r = 4 < 7`) -/

/-- `2` is a unit in `ℤ_[7]` (`c_∞ = 2` on `234446a1`). -/
lemma isUnit_two_padic7 : IsUnit (2 : ℤ_[7]) := by
  have h := isUnit_factorial_padicInt (p := 7) (r := 2) (by decide)
  simpa [Nat.factorial] using h

/-- Concrete non-vacuity instance of `ParentDepthData 7` with `α = 1`, `a_p = 8`
(`1² - 8·1 + 7 = 0`), `c_∞ = 2`, `b = 1`, `s₁ = 0`, `s₂ = 1`, `s₃(0) = 8`, `s₃(t) = 0` (`t > 0`),
demonstrating `parent_binom_depth3_to_depth2_mod_p2` at `r = 4 < 7`. -/
noncomputable def witnessParent7 : ParentDepthData 7 where
  hp_odd := by decide
  α := 1
  cInf := isUnit_two_padic7.unit
  b := 1
  ap := 8
  hEuler := by norm_num
  s1 := 0
  s2 := 1
  s3 := fun t => if t.val = 0 then (8 : ℤ_[7]) else 0
  hHecke := by
    rw [Fin.sum_univ_eq_sum_range (fun n => if n = 0 then (8 : ℤ_[7]) else 0)]
    simp
  y := 0
  η := fun t => (7 : ℤ_[7]) * (t.val : ℤ_[7])
  err := fun _ => 0
  hη_lin := fun t => by simp

/-- Applying `parent_binom_depth3_to_depth2_mod_p2` at `r = 4 < 7` to `witnessParent7`:
since `y = 0`, `F_4(0) = 0` and `S_b = 0`, the entire depth-3 binomial sum vanishes mod `49`. -/
theorem witnessParent7_rank4_eval :
    let F := binomPoly 7 4 (by decide)
    PadicInt.toZModPow 2 (∑ t : Fin 7, F.eval (witnessParent7.η t) * witnessParent7.μ₃ t) = 0 := by
  intro F
  rw [witnessParent7.parent_binom_depth3_to_depth2_mod_p2 (r := 4) (by decide)]
  have hF0 : F.eval 0 = 0 := by
    simp [F, binomPoly]
  have hSb : witnessParent7.S_b = 0 := by
    unfold ParentDepthData.S_b witnessParent7
    apply Finset.sum_eq_zero
    intro t _
    by_cases ht : t.val = 0 <;> simp [ht]
  have hy : witnessParent7.y = 0 := rfl
  rw [hy, hF0, hSb]
  simp

end ArbitraryRankReduction.Examples
