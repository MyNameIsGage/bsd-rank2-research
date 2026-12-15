module

public import RankTwoBSD.FixedPrime

/-!
# The witness-density test is equivalent to a trivial auxiliary kernel

`auxiliaryKernel_subsingleton_of_density` (FixedPrime.lean) shows that a witness
set of relative lower density above `q⁻²` forces the auxiliary kernel to vanish.
This file proves the converse with the surjective primes as witnesses: if the
kernel vanishes, every eligible boundary is onto, so the density is one.
Together, under the same inputs, the strict `q⁻²` test holds exactly when the
auxiliary kernel (which `KummerSequence.kernelEquivSha` identifies with
`Sha[q]`) is zero. See synthesis/obligation1_uniformity.md, Theorem A.

Status, 15 December 2026: written in a session without access to the Lean
toolchain or the mathlib cache, so **not yet compiled**. This module is not
imported by `RankTwoBSD.lean`, so the default build is unaffected. Build it
with `lake build RankTwoBSD.EnoughIff`.
-/

@[expose] public section

namespace RankTwoBSD

open Filter
open scoped Topology

variable {q : ℕ} [Fact q.Prime]
variable {Sel Aux : Type*}
  [AddCommGroup Sel] [Module (ZMod q) Sel] [AddCommGroup Aux] [Module (ZMod q) Aux]
variable {H S L : ℕ → Type*}
  [∀ r, AddCommGroup (H r)] [∀ r, Module (ZMod q) (H r)]
  [∀ r, AddCommGroup (S r)] [∀ r, Module (ZMod q) (S r)]
  [∀ r, AddCommGroup (L r)] [∀ r, Module (ZMod q) (L r)]

/-- If the auxiliary kernel is trivial, every eligible boundary is onto. -/
theorem boundary_surjective_of_kernel_subsingleton
    (eval : Sel →ₗ[ZMod q] Aux)
    (boundary : ∀ r, H r →ₗ[ZMod q] S r)
    (loc : ∀ r, LinearMap.ker eval →ₗ[ZMod q] L r) (eligible : Set ℕ)
    (pt : ∀ r ∈ eligible, PoitouTateComparison (boundary r) (loc r))
    (hsub : Subsingleton (LinearMap.ker eval)) :
    ∀ r ∈ eligible, Function.Surjective (boundary r) := by
  intro r hr
  apply (boundary_surjective_iff_localization_zero (pt r hr)).2
  refine LinearMap.ext fun x => ?_
  rw [Subsingleton.elim x 0, map_zero, LinearMap.zero_apply]

/-- If some prime is eligible and every eligible prime is a witness, the
relative lower density of the witnesses is one. -/
theorem relativeLowerNaturalDensity_eq_one_of_subset {eligible witnesses : Set ℕ}
    (hne : eligible.Nonempty) (h : eligible ⊆ witnesses) :
    relativeLowerNaturalDensity eligible witnesses = 1 := by
  obtain ⟨r, hr⟩ := hne
  have hinter : eligible ∩ witnesses = eligible := Set.inter_eq_left.mpr h
  have hev : ∀ᶠ N in atTop, relativeFrequency eligible witnesses N = 1 := by
    filter_upwards [eventually_gt_atTop r] with N hN
    have hpos : 0 < countBelow eligible N := by
      classical
      unfold countBelow
      rw [Nat.count_eq_card_filter_range]
      exact Finset.card_pos.mpr ⟨r, Finset.mem_filter.mpr ⟨Finset.mem_range.mpr hN, hr⟩⟩
    simp only [relativeFrequency, hinter]
    exact div_self (Nat.cast_ne_zero.mpr hpos.ne')
  unfold relativeLowerNaturalDensity
  rw [Filter.liminf_congr hev, liminf_const]

/-- **Theorem A, formal core.** With the surjective primes as witnesses, the
strict `q⁻²` density test holds exactly when the auxiliary kernel is trivial.
The inputs are those of `auxiliaryKernel_subsingleton_of_density`, plus one
eligible prime. -/
theorem enough_iff_auxiliaryKernel_trivial
    (eval : Sel →ₗ[ZMod q] Aux) [FiniteDimensional (ZMod q) (LinearMap.ker eval)]
    (boundary : ∀ r, H r →ₗ[ZMod q] S r)
    (loc : ∀ r, LinearMap.ker eval →ₗ[ZMod q] L r)
    (eligible splitUp : Set ℕ) (hne : eligible.Nonempty)
    (pt : ∀ r ∈ eligible, PoitouTateComparison (boundary r) (loc r))
    (frobenius : ∀ r ∈ eligible, r ∈ splitUp ↔ loc r = 0)
    (density : Tendsto (relativeFrequency eligible splitUp) atTop
      (𝓝 (1 / (q : ℝ) ^ (2 * Module.finrank (ZMod q) (LinearMap.ker eval))))) :
    1 / (q : ℝ) ^ 2 <
        relativeLowerNaturalDensity eligible {r | Function.Surjective (boundary r)} ↔
      Subsingleton (LinearMap.ker eval) := by
  constructor
  · intro enough
    exact auxiliaryKernel_subsingleton_of_density eval boundary loc eligible
      {r | Function.Surjective (boundary r)} splitUp pt frobenius
      (fun r hr => hr.2) density enough
  · intro hsub
    have hall := boundary_surjective_of_kernel_subsingleton eval boundary loc eligible pt hsub
    rw [relativeLowerNaturalDensity_eq_one_of_subset hne (fun r hr => hall r hr)]
    have h2 : (2 : ℝ) ≤ q := by exact_mod_cast (Fact.out : q.Prime).two_le
    have hq : (1 : ℝ) < (q : ℝ) ^ 2 := by nlinarith
    rw [div_lt_one (lt_trans one_pos hq)]
    exact hq

end RankTwoBSD
