import AnomalousE2Invariance

open AnomalousE2Invariance

/-- The formal subgroup is presented as the image of an injective additive map.
Its inverse on that image is the scaled log. Dropping generation permits
torsion even when the scaled log of pU is a unit. -/
theorem missingGeneration (p : ℕ) [Fact p.Prime] :
    ∃ (i : ℤ_[p] →+ ℤ_[p] × ZMod p) (U T : ℤ_[p] × ZMod p),
      Function.Injective i ∧ U ∉ Set.range i ∧ p • U = i 1 ∧
      PadicInt.toZMod (1 : ℤ_[p]) ≠ 0 ∧
      T ≠ 0 ∧ p • T = 0 ∧ ∀ k : ℤ, T - k • U ∉ Set.range i := by
  let i : ℤ_[p] →+ ℤ_[p] × ZMod p :=
    { toFun := fun a => ((p : ℤ_[p]) * a, 0)
      map_zero' := by simp
      map_add' := by intros; simp [mul_add] }
  refine ⟨i, (1, 0), (0, 1), ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro a b h
    exact mul_left_cancel₀ (padicInt_p_ne_zero (p := p)) (congrArg Prod.fst h)
  · rintro ⟨a, ha⟩
    have h : (p : ℤ_[p]) * a = 1 := congrArg Prod.fst ha
    have hh := congrArg (PadicInt.toZMod (p := p)) h
    simp [map_mul] at hh
  · apply Prod.ext <;> simp [i, nsmul_eq_mul]
  · simp
  · intro h
    exact one_ne_zero (show (1 : ZMod p) = 0 from congrArg Prod.snd h)
  · apply Prod.ext <;> simp [nsmul_eq_mul]
  · rintro k ⟨a, ha⟩
    have h := congrArg Prod.snd ha
    simp [i] at h

#print axioms missingGeneration
#check missingGeneration 5
local instance : Fact (Nat.Prime 7) := ⟨by decide⟩
#check missingGeneration 7
