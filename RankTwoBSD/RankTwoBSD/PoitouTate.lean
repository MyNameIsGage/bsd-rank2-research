module

public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.LinearAlgebra.Quotient.Basic
public import Mathlib.LinearAlgebra.Isomorphisms

/-!
# The local obstruction in Poitou–Tate comparison

For a relaxed Selmer source the boundary is restriction followed by passage
to the singular quotient. Classes in the auxiliary kernel `C` localize in
the finite condition. Arithmetic duality supplies the comparison equivalence
below; the theorems prove its linear-algebraic consequences at one place.
-/

@[expose] public section

namespace RankTwoBSD

variable {K H C V S L : Type*} [Field K]
variable [AddCommGroup H] [Module K H] [AddCommGroup C] [Module K C]
variable [AddCommGroup V] [Module K V] [AddCommGroup S] [Module K S]
variable [AddCommGroup L] [Module K L]

/-- Localization of relaxed classes modulo the finite local condition. -/
def singularBoundary (finiteLocal : Submodule K V) (restrictRelaxed : H →ₗ[K] V) :
    H →ₗ[K] V ⧸ finiteLocal :=
  finiteLocal.mkQ.comp restrictRelaxed

/-- Localization of classes known to satisfy the finite local condition. -/
def finiteLocalization (finiteLocal : Submodule K V) (restrictC : C →ₗ[K] V)
    (finiteAtPlace : ∀ c, restrictC c ∈ finiteLocal) : C →ₗ[K] finiteLocal :=
  restrictC.codRestrict finiteLocal finiteAtPlace

/-- The arithmetic input at a single place, with the dual on the cokernel side. -/
abbrev PoitouTateComparison (boundary : H →ₗ[K] S) (localization : C →ₗ[K] L) :=
  Module.Dual K (S ⧸ LinearMap.range boundary) ≃ₗ[K] LinearMap.range localization

variable {boundary : H →ₗ[K] S} {localization : C →ₗ[K] L}

/-- On the global side, quotienting by the localization kernel produces exactly
the dual of the boundary cokernel. -/
noncomputable def quotientLocalizationEquivDual
    (comparison : PoitouTateComparison boundary localization) :
    (C ⧸ localization.ker) ≃ₗ[K] Module.Dual K (S ⧸ boundary.range) :=
  localization.quotKerEquivRange.trans comparison.symm

/-- Pull back evaluation on the cokernel to the original global and local spaces. -/
def obstructionPairing (comparison : PoitouTateComparison boundary localization) :
    C →ₗ[K] Module.Dual K S :=
  boundary.range.mkQ.dualMap.comp (comparison.symm.toLinearMap.comp localization.rangeRestrict)

/-- A class pairs to zero with every singular value exactly when it localizes to zero. -/
theorem obstructionPairing_leftRadical
    (comparison : PoitouTateComparison boundary localization) (c : C) :
    (∀ s, obstructionPairing comparison c s = 0) ↔ localization c = 0 := by
  constructor
  · intro h
    have hfunctional : comparison.symm (localization.rangeRestrict c) = 0 := by
      apply LinearMap.ext
      intro x
      obtain ⟨s, rfl⟩ := boundary.range.mkQ_surjective x
      exact h s
    have hlocal : localization.rangeRestrict c = 0 :=
      comparison.symm.injective (hfunctional.trans (map_zero comparison.symm).symm)
    exact congrArg Subtype.val hlocal
  · intro h s
    have hlocal : localization.rangeRestrict c = 0 := Subtype.ext h
    change comparison.symm (localization.rangeRestrict c) (boundary.range.mkQ s) = 0
    simp only [hlocal, map_zero, LinearMap.zero_apply]

/-- A singular value pairs to zero with every class exactly when it is a boundary. -/
theorem obstructionPairing_rightRadical
    (comparison : PoitouTateComparison boundary localization) (s : S) :
    (∀ c, obstructionPairing comparison c s = 0) ↔ s ∈ LinearMap.range boundary := by
  constructor
  · intro h
    apply (Submodule.Quotient.mk_eq_zero boundary.range).mp
    apply (Module.forall_dual_apply_eq_zero_iff K _).mp
    intro φ
    obtain ⟨c, hc⟩ := localization.surjective_rangeRestrict (comparison φ)
    have hvalue := h c
    change comparison.symm (localization.rangeRestrict c) (boundary.range.mkQ s) = 0 at hvalue
    rw [hc, comparison.symm_apply_apply] at hvalue
    exact hvalue
  · intro hs c
    change comparison.symm (localization.rangeRestrict c) (boundary.range.mkQ s) = 0
    have hzero : boundary.range.mkQ s = 0 := (Submodule.Quotient.mk_eq_zero _).mpr hs
    rw [hzero, map_zero]

/-- At one place the boundary is onto exactly when the whole auxiliary kernel
has zero localization there. -/
theorem boundary_surjective_iff_localization_zero
    (comparison : PoitouTateComparison boundary localization) :
    Function.Surjective boundary ↔ localization = 0 := by
  constructor
  · intro onto
    apply LinearMap.ext
    intro c
    apply (obstructionPairing_leftRadical comparison c).mp
    intro s
    exact (obstructionPairing_rightRadical comparison s).mpr (onto s) c
  · intro h s
    apply (obstructionPairing_rightRadical comparison s).mp
    intro c
    exact (obstructionPairing_leftRadical comparison c).mpr (by simp [h]) s

/-- The dimension of the missed singular values equals that of the local image. -/
theorem finrank_cokernel_eq_finrank_localization_range
    (comparison : PoitouTateComparison boundary localization) :
    Module.finrank K (S ⧸ LinearMap.range boundary) =
      Module.finrank K (LinearMap.range localization) := by
  simpa only [Subspace.dual_finrank_eq] using comparison.finrank_eq

end RankTwoBSD
