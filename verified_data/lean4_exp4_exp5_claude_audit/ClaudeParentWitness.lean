import ArbitraryRankReduction

/-!
# Claude cross-audit: a non-degenerate `ParentDepthData` witness (Season 2 Exp 5)

The package witness `witnessParent7` has `y = 0`, `F₄(0) = 0` and `S_{b,2} = 0`, so its
evaluation theorem reads `0 = 0` and never exercises the derivative correction term.
Here the child symbol mass sits at `t = 1`, so `S_{b,2} = 8` and, for `f = X`,
the correction `p α⁻³ c_∞⁻¹ b⁻¹ f'(y) S_{b,2} = 56 ≡ 7 (mod 49)` is nonzero.
We prove (i) the depth-3 sum is `≡ 7 (mod 49)` by direct evaluation, independently of the
package theorem, and (ii) the package theorem's right-hand side agrees, while the naive
constant term `f(y) μ₂` alone is `0`; so the correction is necessary on this instance.

As in the package witness, `a_p = 8` with `α = 1` violates the Hasse bound at `p = 7`;
`ParentDepthData` does not encode Hasse, so this is an algebraic model, not a curve.

Compile from `formal/lean4/arbitrary_rank_reduction/` with
`lake env lean -DwarningAsError=true <path to this file>`.
-/

namespace ClaudeAudit

open Polynomial ArbitraryRankReduction

noncomputable section

instance fact_prime_seven : Fact (Nat.Prime 7) := ⟨by decide⟩

/-- `α = 1`, `a_p = 8`, `c_∞ = 1`, `b = 1`, `s₁ = 0`, `s₂ = 1`, `s₃(1) = 8`, other `s₃(t) = 0`,
`y = 0`, `η(t) = 7t` (exact for `b = 1` modulo `49`). -/
def parentNondeg : ParentDepthData 7 where
  hp_odd := by decide
  α := 1
  cInf := 1
  b := 1
  ap := 8
  hEuler := by norm_num
  s1 := 0
  s2 := 1
  s3 := fun t => if t.val = 1 then (8 : ℤ_[7]) else 0
  hHecke := by
    simp [Fin.sum_univ_succ]
  y := 0
  η := fun t => (7 : ℤ_[7]) * (t.val : ℤ_[7])
  err := fun _ => 0
  hη_lin := fun t => by simp

lemma toZModPow_two_natCast (n : ℕ) :
    PadicInt.toZModPow (p := 7) 2 (n : ℤ_[7]) = (n : ZMod (7 ^ 2)) := map_natCast _ n

/-- (i) Direct evaluation: `∑_t 7t (s₃(t) - 1) = 56 - 147 = -91 ≡ 7 (mod 49)`. -/
theorem parentNondeg_lhs :
    PadicInt.toZModPow 2
        (∑ t : Fin 7, (X : ℤ_[7][X]).eval (parentNondeg.η t) * parentNondeg.μ₃ t) = 7 := by
  have hsum : (∑ t : Fin 7, (X : ℤ_[7][X]).eval (parentNondeg.η t) * parentNondeg.μ₃ t) =
      ((98 : ℕ) : ℤ_[7]) - ((91 : ℕ) : ℤ_[7]) - ((98 : ℕ) : ℤ_[7]) := by
    simp [parentNondeg, ParentDepthData.μ₃, Fin.sum_univ_succ]
    norm_num
  rw [hsum, map_sub, map_sub, toZModPow_two_natCast, toZModPow_two_natCast]
  decide

/-- (ii) The package theorem's right-hand side is also `7 (mod 49)`, while the constant
term `f(y) μ₂` alone is `0 (mod 49)`: the derivative correction is genuinely needed. -/
theorem parentNondeg_rhs :
    PadicInt.toZModPow 2
        ((X : ℤ_[7][X]).eval parentNondeg.y * parentNondeg.μ₂ +
          (7 : ℤ_[7]) * ((parentNondeg.α⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) ^ 3 *
            ((parentNondeg.cInf⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) *
            ((parentNondeg.b⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) *
            (X : ℤ_[7][X]).derivative.eval parentNondeg.y * parentNondeg.S_b) = 7 ∧
      PadicInt.toZModPow 2 ((X : ℤ_[7][X]).eval parentNondeg.y * parentNondeg.μ₂) = 0 := by
  have hS : parentNondeg.S_b = ((8 : ℕ) : ℤ_[7]) := by
    simp [parentNondeg, ParentDepthData.S_b, Fin.sum_univ_succ]
  constructor
  · have hval : ((X : ℤ_[7][X]).eval parentNondeg.y * parentNondeg.μ₂ +
          (7 : ℤ_[7]) * ((parentNondeg.α⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) ^ 3 *
            ((parentNondeg.cInf⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) *
            ((parentNondeg.b⁻¹ : ℤ_[7]ˣ) : ℤ_[7]) *
            (X : ℤ_[7][X]).derivative.eval parentNondeg.y * parentNondeg.S_b) =
        ((56 : ℕ) : ℤ_[7]) := by
      rw [hS]; simp [parentNondeg]; norm_num
    rw [hval, toZModPow_two_natCast]; decide
  · simp [parentNondeg]

/-- Consistency: the package theorem, applied to `f = X`, agrees with the direct value. -/
theorem parentNondeg_package_agrees :
    PadicInt.toZModPow 2
        (∑ t : Fin 7, (X : ℤ_[7][X]).eval (parentNondeg.η t) * parentNondeg.μ₃ t) = 7 := by
  rw [parentNondeg.parent_depth3_to_depth2_mod_p2 X]
  exact parentNondeg_rhs.1

#print axioms parentNondeg_lhs
#print axioms parentNondeg_rhs
#print axioms parentNondeg_package_agrees

end

end ClaudeAudit
