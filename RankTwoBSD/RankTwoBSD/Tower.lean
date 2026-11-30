module

public import RankTwoBSD.Density
public import Mathlib.FieldTheory.Galois.Basic
public import Mathlib.Topology.Algebra.Ring.Real

/-!
# The degree of the translation extension and relative splitting frequency

The arithmetic inputs identify the Galois group of the upper extension by its
translation coordinates and give the two absolute Chebotarev limits. The tower
law and ordinary prime counts then determine the relative natural density.
-/

@[expose] public section

namespace RankTwoBSD

open Filter
open scoped Topology

/-- Cardinality of a finite Galois group expressed in two translation
coordinates for each member of a basis of size `d`. -/
theorem finrank_eq_translation_card {K M : Type*} [Field K] [Field M]
    [Algebra K M] [FiniteDimensional K M] [IsGalois K M] {q d : ℕ}
    (translations : (M ≃ₐ[K] M) ≃ (Fin d → Fin 2 → ZMod q)) :
    Module.finrank K M = q ^ (2 * d) := by
  rw [← IsGalois.card_aut_eq_finrank K M, Nat.card_congr translations]
  simp only [Nat.card_fun, Nat.card_zmod, Nat.card_fin, pow_mul]

/-- Finite-cutoff identity for nested sets, including cutoffs with no eligible
elements. All counts use the same cutoff and the same ambient set. -/
theorem relativeFrequency_ratio {ambient eligible topSplit : Set ℕ}
    (heligible : eligible ⊆ ambient) (htop : topSplit ⊆ eligible) (N : ℕ) :
    relativeFrequency ambient topSplit N / relativeFrequency ambient eligible N =
      relativeFrequency eligible topSplit N := by
  simp only [relativeFrequency, Set.inter_eq_right.mpr (htop.trans heligible),
    Set.inter_eq_right.mpr heligible, Set.inter_eq_right.mpr htop]
  by_cases hN : countBelow ambient N = 0
  · have hE : countBelow eligible N = 0 :=
      Nat.eq_zero_of_le_zero (hN ▸ countBelow_mono heligible N)
    simp [hN, hE]
  · exact div_div_div_cancel_right₀ (Nat.cast_ne_zero.mpr hN) _ _

section Tower

variable (F K M : Type*) [Field F] [Field K] [Field M] [Algebra F K]
    [Algebra K M] [Algebra F M] [IsScalarTower F K M]
    [FiniteDimensional F K]

/-- Divide the two absolute natural densities for nested complete-splitting
sets and use the field-tower law. In the rational-prime application `ambient`
is the set of rational primes and `F = ℚ`. -/
theorem relative_split_frequency_of_absolute {ambient eligible topSplit : Set ℕ}
    (heligible : eligible ⊆ ambient) (htop : topSplit ⊆ eligible)
    (baseLimit : Tendsto (relativeFrequency ambient eligible) atTop
      (𝓝 (1 / (Module.finrank F K : ℝ))))
    (topLimit : Tendsto (relativeFrequency ambient topSplit) atTop
      (𝓝 (1 / (Module.finrank F M : ℝ)))) :
    Tendsto (relativeFrequency eligible topSplit) atTop
      (𝓝 (1 / (Module.finrank K M : ℝ))) := by
  have hb : (Module.finrank F K : ℝ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (Module.finrank_pos (R := F) (M := K)).ne'
  have h := topLimit.div baseLimit (one_div_ne_zero hb)
  have hfun : relativeFrequency ambient topSplit / relativeFrequency ambient eligible =
      relativeFrequency eligible topSplit := by
    funext N
    exact relativeFrequency_ratio heligible htop N
  rw [hfun, div_div_div_cancel_left₀ _ _ one_ne_zero,
    ← Module.finrank_mul_finrank F K M, Nat.cast_mul, div_mul_cancel_left₀ hb, ← one_div] at h
  exact h

/-- Chebotarev at both levels of the tower and a translation-coordinate
bijection give the frequency used by the fixed-prime density criterion. -/
theorem translation_split_frequency [FiniteDimensional K M] [IsGalois K M] {q d : ℕ}
    (translations : (M ≃ₐ[K] M) ≃ (Fin d → Fin 2 → ZMod q))
    {ambient eligible topSplit : Set ℕ}
    (heligible : eligible ⊆ ambient) (htop : topSplit ⊆ eligible)
    (baseLimit : Tendsto (relativeFrequency ambient eligible) atTop
      (𝓝 (1 / (Module.finrank F K : ℝ))))
    (topLimit : Tendsto (relativeFrequency ambient topSplit) atTop
      (𝓝 (1 / (Module.finrank F M : ℝ)))) :
    Tendsto (relativeFrequency eligible topSplit) atTop (𝓝 (1 / (q : ℝ) ^ (2 * d))) := by
  simpa only [finrank_eq_translation_card translations, Nat.cast_pow] using
    relative_split_frequency_of_absolute F K M heligible htop baseLimit topLimit

end Tower
end RankTwoBSD
