module

public import RankTwoBSD.Kummer
public import RankTwoBSD.PoitouTate
public import RankTwoBSD.Finiteness
public import Mathlib.Algebra.Field.ZMod
public import Mathlib.AlgebraicGeometry.EllipticCurve.Weierstrass
public import Mathlib.LinearAlgebra.Dimension.Constructions
public import Mathlib.LinearAlgebra.Prod
public import Mathlib.Tactic.NormNum

/-!
# Two checks on the arithmetic interfaces

The first calculation uses the rational equation of 389a1. The second example
is an abstract finite-vector-space model for one local test.
-/

@[expose] public section

namespace RankTwoBSD.Examples

/-- The Weierstrass model `y² + y = x³ + x² − 2x` over the rationals. -/
def E389 : WeierstrassCurve ℚ := ⟨0, 1, 1, -2, 0⟩

theorem E389_discriminant : E389.Δ = 389 := by
  norm_num [WeierstrassCurve.Δ, WeierstrassCurve.b₂, WeierstrassCurve.b₄,
    WeierstrassCurve.b₆, WeierstrassCurve.b₈, E389]

instance E389_isElliptic : E389.IsElliptic := by
  constructor
  rw [E389_discriminant, isUnit_iff_ne_zero]
  norm_num

local instance (p : Nat.Primes) : Fact p.val.Prime := ⟨p.property⟩

/-- The benchmark curve, with all non-numerical arithmetic certificates visible. -/
theorem finite_389a1_of_certificates (D : Arithmetic.FullPointLocalization E389)
    (S : Finset ℕ) (onlyPrimes : ∀ p ∈ S, p.Prime)
    (torsion : ∀ x : D.sha, ∃ n : ℕ, 0 < n ∧ n • x = 0)
    (good : ∀ p : Nat.Primes, p.val ∉ S → Nonempty (PrimeTest D p.val))
    (exceptional : ∀ p : Nat.Primes, p.val ∈ S → Nonempty (ExceptionalTest D.sha p)) :
    Finite D.sha :=
  finite_classicalSha D S onlyPrimes torsion good exceptional

namespace SinglePlace

local instance : Fact (Nat.Prime 5) := ⟨by decide⟩

abbrev F := ZMod 5
abbrev Plane := F × F
abbrev Sel := Plane × F

/-- The model has two rational coordinates and one additional Selmer coordinate. -/
def seq : KummerSequence F Plane Sel F where
  kummer := LinearMap.inl F Plane F
  quotient := LinearMap.snd F Plane F
  kummer_injective := LinearMap.inl_injective
  range_eq_ker := LinearMap.range_inl F Plane F
  quotient_surjective := LinearMap.snd_surjective

abbrev eval : Sel →ₗ[F] Plane := LinearMap.fst F Plane F

theorem rationalRank : Module.finrank F Plane = 2 := by simp [Plane]

/-- In the model, projection onto the third coordinate identifies the auxiliary kernel. -/
noncomputable def kernelEquiv : eval.ker ≃ₗ[F] F :=
  seq.kernelEquivSha eval (LinearEquiv.refl F Plane) (LinearMap.ext fun _ => rfl)

theorem kernelRank : Module.finrank F eval.ker = 1 := by
  simpa using kernelEquiv.finrank_eq

/-- An element missed by localization at the test place. -/
def witness : eval.ker := ⟨(0, 1), rfl⟩

theorem witness_ne_zero : witness ≠ 0 := by
  intro h
  have hlast : (1 : F) = 0 := congrArg (fun x : eval.ker => (x : Sel).2) h
  exact one_ne_zero hlast

abbrev boundary : Plane →ₗ[F] Plane := LinearMap.id
abbrev localization : eval.ker →ₗ[F] Plane := 0

/-- The dual cokernel and localization image are both zero-dimensional. -/
noncomputable def comparison : PoitouTateComparison boundary localization := by
  unfold PoitouTateComparison boundary localization
  rw [LinearMap.range_id, LinearMap.range_zero]
  exact LinearEquiv.ofSubsingleton _ _

/-- The single-place comparison holds and the boundary is onto, yet a nonzero
global kernel element has zero localization at this place. -/
theorem singlePlaceCounterexample :
    Function.Surjective boundary ∧ localization witness = 0 ∧
      witness ≠ 0 ∧ ¬ Function.Injective localization := by
  refine ⟨(boundary_surjective_iff_localization_zero comparison).2 rfl, rfl,
    witness_ne_zero, ?_⟩
  intro hinj
  exact witness_ne_zero (hinj (show localization witness = localization 0 from rfl))

end SinglePlace

end RankTwoBSD.Examples
