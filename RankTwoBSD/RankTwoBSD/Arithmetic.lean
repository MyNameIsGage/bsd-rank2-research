module

public import RankTwoBSD.Kummer
public import Mathlib.Algebra.Field.ZMod
public import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point
public import Mathlib.Algebra.Module.Torsion.Basic
public import Mathlib.FieldTheory.AbsoluteGaloisGroup
public import Mathlib.LinearAlgebra.FreeModule.ModN
public import Mathlib.NumberTheory.Padics.PadicNumbers
public import Mathlib.RepresentationTheory.Homological.ContCohomology.Functoriality
public import Mathlib.Topology.Instances.Int
public import Mathlib.Topology.Instances.ZMod

/-!
# Arithmetic carriers for the residual Kummer sequence over ℚ

The places below include the real place and every rational prime. Both localizations
are maps of continuous cohomology. In the definition of classical Sha, localization
also changes coefficients to points over an algebraic closure of the completion.
The supplied representation models carry equivariant identifications with the actual
geometric points. The local connecting maps and the arithmetic exactness of the
Kummer sequence remain inputs.
-/

@[expose] public section

noncomputable section

open CategoryTheory

namespace RankTwoBSD.Arithmetic

/-- Rational points modulo the subgroup of multiples of `q`. -/
abbrev RationalPointQuotient (E : WeierstrassCurve ℚ) (q : ℕ) := ModN E.toAffine.Point q

/-- The actual subgroup of an abelian group killed by `q`. -/
abbrev PrimeTorsion (A : Type*) [AddCommGroup A] (q : ℕ) :=
  ↥(AddSubgroup.torsionBy A (q : ℤ))

instance (A : Type*) [AddCommGroup A] (q : ℕ) : Module (ZMod q) (PrimeTorsion A q) :=
  AddSubgroup.torsionBy.zmodModule

/-- The real place is `none` and the finite place at a prime `p` is `some p`. -/
abbrev RationalPlace := Option Nat.Primes

local instance (p : Nat.Primes) : Fact p.1.Prime := ⟨p.2⟩

/-- The usual completion at each rational place. -/
def Completion : RationalPlace → Type
  | none => ℝ
  | some p => ℚ_[p.1]

instance completionField : (v : RationalPlace) → Field (Completion v)
  | none => inferInstanceAs (Field ℝ)
  | some p => inferInstanceAs (Field ℚ_[p.1])

instance completionCharZero : (v : RationalPlace) → CharZero (Completion v)
  | none => inferInstanceAs (CharZero ℝ)
  | some p => inferInstanceAs (CharZero ℚ_[p.1])

local instance (K : Type) [Field K] : DecidableEq (AlgebraicClosure K) := Classical.decEq _
local instance (v : RationalPlace) : DecidableEq (Completion v) := Classical.decEq _

/-- The map induced on absolute Galois groups by ℚ → ℚᵥ. -/
abbrev decompositionMap (v : RationalPlace) :=
  Field.absoluteGaloisGroup.map (algebraMap ℚ (Completion v))

abbrev GeometricPoints (E : WeierstrassCurve ℚ) (K : Type) [Field K] [CharZero K] :=
  (E.toAffine.baseChange (AlgebraicClosure K)).Point

/-- The action on geometric points induced by applying a Galois automorphism
to the coordinates. -/
def galoisOnPoints (E : WeierstrassCurve ℚ) {K : Type} [Field K] [CharZero K]
    (σ : Field.absoluteGaloisGroup K) : GeometricPoints E K →+ GeometricPoints E K :=
  WeierstrassCurve.Affine.Point.map
    (W' := E.toAffine) (σ : AlgebraicClosure K ≃ₐ[K] AlgebraicClosure K).toAlgHom

/-- A discrete cohomology coefficient model identified with the full geometric
point group, including its Galois action. -/
structure PointCoefficients (E : WeierstrassCurve ℚ) (K : Type) [Field K] [CharZero K] where
  rep : TopRep.{0} ℤ (Field.absoluteGaloisGroup K)
  discrete : DiscreteTopology rep
  points : rep ≃+ GeometricPoints E K
  action (σ : Field.absoluteGaloisGroup K) (x : rep) :
    points (rep.ρ σ x) = galoisOnPoints E σ (points x)

/-- A discrete model of the residual Galois representation, with its action
identified on the actual geometric `q`-torsion points. -/
structure ResidualCoefficients (E : WeierstrassCurve ℚ) (q : ℕ) where
  rep : TopRep.{0} (ZMod q) (Field.absoluteGaloisGroup ℚ)
  discrete : DiscreteTopology rep
  points : rep ≃ₗ[ZMod q] PrimeTorsion (GeometricPoints E ℚ) q
  action (σ : Field.absoluteGaloisGroup ℚ) (x : rep) :
    (points (rep.ρ σ x) : GeometricPoints E ℚ) =
      galoisOnPoints E σ (points x : GeometricPoints E ℚ)

/-- Full global and local point modules, with change of coefficients realized by
the embedding of the two algebraic closures at each place. -/
structure FullPointLocalization (E : WeierstrassCurve ℚ) where
  globalPoints : PointCoefficients E ℚ
  localPoints (v : RationalPlace) : PointCoefficients E (Completion v)
  embedding (v : RationalPlace) : AlgebraicClosure ℚ →ₐ[ℚ] AlgebraicClosure (Completion v)
  coefficientMap (v : RationalPlace) :
    TopRep.res (decompositionMap v).toMonoidHom globalPoints.rep ⟶ (localPoints v).rep
  map_points (v : RationalPlace) (x : globalPoints.rep) :
    (localPoints v).points ((coefficientMap v).hom x) =
      WeierstrassCurve.Affine.Point.map (W' := E.toAffine) (embedding v) (globalPoints.points x)

namespace FullPointLocalization

variable {E : WeierstrassCurve ℚ} (D : FullPointLocalization E)

/-- Localization with the full change to local geometric point coefficients. -/
def localization (v : RationalPlace) :
    continuousCohomology 1 D.globalPoints.rep →ₗ[ℤ] continuousCohomology 1 (D.localPoints v).rep :=
  (ContinuousCohomology.map (decompositionMap v) (D.coefficientMap v) 1).hom.toLinearMap

/-- Classical Sha for the supplied full point models. -/
def sha : Submodule ℤ (continuousCohomology 1 D.globalPoints.rep) :=
  ⨅ v : RationalPlace, (D.localization v).ker

theorem mem_sha (x : continuousCohomology 1 D.globalPoints.rep) :
    x ∈ D.sha ↔ ∀ v, D.localization v x = 0 := by
  simp [sha, Submodule.mem_iInf, LinearMap.mem_ker]

end FullPointLocalization

namespace ResidualCoefficients

variable {E : WeierstrassCurve ℚ} {q : ℕ} (T : ResidualCoefficients E q)

abbrev LocalRep (v : RationalPlace) := TopRep.res (decompositionMap v).toMonoidHom T.rep

/-- Restriction in actual continuous cohomology for the geometric torsion module. -/
def localization (v : RationalPlace) :
    continuousCohomology 1 T.rep →ₗ[ZMod q] continuousCohomology 1 (T.LocalRep v) :=
  (ContinuousCohomology.map (decompositionMap v) (𝟙 (T.LocalRep v)) 1).hom.toLinearMap

/-- Input type for the local Kummer connecting maps at all rational places. -/
abbrev LocalKummerMaps := (v : RationalPlace) →
  ModN (E.toAffine.baseChange (Completion v)).Point q →ₗ[ZMod q] continuousCohomology 1 (T.LocalRep v)

/-- Residual classes satisfying the supplied local Kummer conditions everywhere. -/
def selmer (δ : T.LocalKummerMaps) : Submodule (ZMod q) (continuousCohomology 1 T.rep) :=
  ⨅ v : RationalPlace, (δ v).range.comap (T.localization v)

theorem mem_selmer (δ : T.LocalKummerMaps) (x : continuousCohomology 1 T.rep) :
    x ∈ T.selmer δ ↔ ∀ v, ∃ P, δ v P = T.localization v x := by
  simp [selmer, Submodule.mem_iInf, Submodule.mem_comap, LinearMap.mem_range]

end ResidualCoefficients

/-- Exactness of the arithmetic Kummer sequence is explicit data at this interface.
All three carriers are specified using point groups and continuous cohomology. -/
abbrev ArithmeticKummerSequence {E : WeierstrassCurve ℚ} [E.IsElliptic]
    {q : ℕ} [Fact q.Prime] (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps)
    (D : FullPointLocalization E) :=
  KummerSequence (ZMod q) (RationalPointQuotient E q) (T.selmer δ) (PrimeTorsion D.sha q)

end RankTwoBSD.Arithmetic
