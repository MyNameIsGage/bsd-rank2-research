module

public import RankTwoBSD.Kummer
public import RankTwoBSD.PoitouTate
public import RankTwoBSD.Density
public import Mathlib.LinearAlgebra.FiniteDimensional.Basic
public import Mathlib.Algebra.Field.ZMod

/-! The local comparison, relative density bound, and Kummer splitting at one prime.
The sets are subsets of rational prime indices represented by natural numbers.
In applications, eligibility excludes all bad, ramified, and auxiliary primes. -/

@[expose] public section

namespace RankTwoBSD

open Filter
open scoped Topology

variable {q : ℕ} [Fact q.Prime]
variable {MW Sel Tors Aux : Type*}
  [AddCommGroup MW] [Module (ZMod q) MW] [AddCommGroup Sel] [Module (ZMod q) Sel]
  [AddCommGroup Tors] [Module (ZMod q) Tors] [AddCommGroup Aux] [Module (ZMod q) Aux]
variable {H S L : ℕ → Type*}
  [∀ r, AddCommGroup (H r)] [∀ r, Module (ZMod q) (H r)]
  [∀ r, AddCommGroup (S r)] [∀ r, Module (ZMod q) (S r)]
  [∀ r, AddCommGroup (L r)] [∀ r, Module (ZMod q) (L r)]

/-- Before a density hypothesis on witnesses is imposed, the full surjectivity
event and the splitting event have identical counts at every cutoff. -/
theorem surjectiveFrequency_eq_splitFrequency
    (eval : Sel →ₗ[ZMod q] Aux) (boundary : ∀ r, H r →ₗ[ZMod q] S r)
    (loc : ∀ r, LinearMap.ker eval →ₗ[ZMod q] L r) (eligible splitUp : Set ℕ)
    (pt : ∀ r ∈ eligible, PoitouTateComparison (boundary r) (loc r))
    (frobenius : ∀ r ∈ eligible, r ∈ splitUp ↔ loc r = 0) :
    relativeFrequency eligible {r | Function.Surjective (boundary r)} =
      relativeFrequency eligible splitUp := by
  have he : eligible ∩ {r | Function.Surjective (boundary r)} = eligible ∩ splitUp := by
    ext r
    constructor
    · intro h
      exact ⟨h.1, (frobenius r h.1).2
        ((boundary_surjective_iff_localization_zero (pt r h.1)).1 h.2)⟩
    · intro h
      exact ⟨h.1, (boundary_surjective_iff_localization_zero (pt r h.1)).2
        ((frobenius r h.1).1 h.2)⟩
  funext n
  simp only [relativeFrequency, he]

/-- Given the splitting-field frequency, the PT comparison places every successful
prime in its zero-Frobenius set. A strict density bound then kills the auxiliary kernel. -/
theorem auxiliaryKernel_subsingleton_of_density
    (eval : Sel →ₗ[ZMod q] Aux) [FiniteDimensional (ZMod q) (LinearMap.ker eval)]
    (boundary : ∀ r, H r →ₗ[ZMod q] S r)
    (loc : ∀ r, LinearMap.ker eval →ₗ[ZMod q] L r)
    (eligible witnesses splitUp : Set ℕ)
    (pt : ∀ r ∈ eligible, PoitouTateComparison (boundary r) (loc r))
    (frobenius : ∀ r ∈ eligible, r ∈ splitUp ↔ loc r = 0)
    (onto : ∀ r ∈ eligible ∩ witnesses, Function.Surjective (boundary r))
    (density : Tendsto (relativeFrequency eligible splitUp) atTop
      (𝓝 (1 / (q : ℝ) ^ (2 * Module.finrank (ZMod q) (LinearMap.ker eval)))))
    (enough : 1 / (q : ℝ) ^ 2 < relativeLowerNaturalDensity eligible witnesses) :
    Subsingleton (LinearMap.ker eval) := by
  have contained : eligible ∩ witnesses ⊆ splitUp := by
    intro r hr
    exact (frobenius r hr.1).2
      ((boundary_surjective_iff_localization_zero (pt r hr.1)).1 (onto r hr))
  exact Module.finrank_zero_iff.mp
    (dimension_zero_of_density_gt (Fact.out : q.Prime).two_le contained density enough)

/-- Transport vanishing of the auxiliary kernel to the actual residual Kummer quotient. -/
theorem residualSha_subsingleton (seq : KummerSequence (ZMod q) MW Sel Tors)
    (eval : Sel →ₗ[ZMod q] Aux) (onPoints : MW ≃ₗ[ZMod q] Aux)
    (commutes : eval.comp seq.kummer = onPoints.toLinearMap)
    (h : Subsingleton (LinearMap.ker eval)) : Subsingleton Tors := by
  let := h
  exact (seq.kernelEquivSha eval onPoints commutes).symm.injective.subsingleton

end RankTwoBSD
