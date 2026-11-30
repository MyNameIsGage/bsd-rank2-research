module

public import RankTwoBSD.Arithmetic
public import RankTwoBSD.KummerDiagram

/-!
# The Kummer diagram over all rational places

Global Kummer exactness on continuous cohomology, local Kummer exactness at the
middle term, and their compatibility with restriction imply the short exact
sequence with the residual Selmer group and classical Sha[q]. This construction
uses the actual localization on the full geometric point coefficients.
-/

@[expose] public section

noncomputable section

namespace RankTwoBSD.Arithmetic

/-- Restrict an additive homomorphism to the subgroups annihilated by `q`. -/
def mapPrimeTorsion {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (q : ℕ) (f : A →+ B) : PrimeTorsion A q →ₗ[ZMod q] PrimeTorsion B q :=
  AddMonoidHom.toZModLinearMap q {
    toFun := fun x ↦ ⟨f x.val, AddSubgroup.torsionBy.nsmul_iff.mpr <| by
      rw [← map_nsmul, AddSubgroup.torsionBy.nsmul_iff.mp x.property, map_zero]⟩
    map_zero' := Subtype.ext (map_zero f)
    map_add' := fun x y ↦ Subtype.ext (map_add f x.val y.val) }

@[simp] theorem mapPrimeTorsion_val {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (q : ℕ) (f : A →+ B) (x : PrimeTorsion A q) :
    (mapPrimeTorsion q f x).val = f x.val := rfl

namespace FullPointLocalization

variable {E : WeierstrassCurve ℚ} (D : FullPointLocalization E) (q : ℕ)

/-- Localization of q-torsion in the Weil–Châtelet group. -/
def torsionLocalization (v : RationalPlace) :
    PrimeTorsion (continuousCohomology 1 D.globalPoints.rep) q →ₗ[ZMod q]
      PrimeTorsion (continuousCohomology 1 (D.localPoints v).rep) q :=
  mapPrimeTorsion q (D.localization v).toAddMonoidHom

/-- Globally q-torsion Weil–Châtelet classes trivial at all rational places. -/
def locallyTrivialTorsion :
    Submodule (ZMod q) (PrimeTorsion (continuousCohomology 1 D.globalPoints.rep) q) :=
  ⨅ v : RationalPlace, (D.torsionLocalization q v).ker

theorem mem_locallyTrivialTorsion (x : PrimeTorsion (continuousCohomology 1 D.globalPoints.rep) q) :
    x ∈ D.locallyTrivialTorsion q ↔ x.val ∈ D.sha := by
  rw [D.mem_sha]
  simp only [locallyTrivialTorsion, Submodule.mem_iInf, LinearMap.mem_ker]
  exact forall_congr' fun v ↦ ⟨fun h ↦ congrArg Subtype.val h, fun h ↦ Subtype.ext h⟩

/-- Reinterpret a q-torsion element of classical Sha as a locally trivial
q-torsion element of the global Weil–Châtelet group. -/
def shaTorsionEquiv : PrimeTorsion D.sha q ≃ₗ[ZMod q] D.locallyTrivialTorsion q := by
  let f := (mapPrimeTorsion q D.sha.subtype.toAddMonoidHom).codRestrict (D.locallyTrivialTorsion q)
    fun (x : PrimeTorsion D.sha q) ↦ (D.mem_locallyTrivialTorsion q _).mpr x.val.property
  apply LinearEquiv.ofBijective f
  constructor
  · intro x y h
    exact Subtype.ext (Subtype.ext (congrArg (fun z : D.locallyTrivialTorsion q ↦ z.val.val) h))
  · intro y
    let s : D.sha := ⟨y.val.val, (D.mem_locallyTrivialTorsion q _).mp y.property⟩
    have hs : q • s = 0 := Subtype.ext (AddSubgroup.torsionBy.nsmul_iff.mp y.val.property)
    exact ⟨⟨s, AddSubgroup.torsionBy.nsmul_iff.mpr hs⟩, Subtype.ext (Subtype.ext rfl)⟩

@[simp] theorem shaTorsionEquiv_val (x : PrimeTorsion D.sha q) :
    (D.shaTorsionEquiv q x).val.val = x.val.val := rfl

end FullPointLocalization

variable {E : WeierstrassCurve ℚ} {q : ℕ} [Fact q.Prime]
variable (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps) (D : FullPointLocalization E)

/-- Arithmetic inputs to the Kummer diagram before imposing the Selmer conditions. -/
abbrev GlobalKummerSequence :=
  KummerSequence (ZMod q) (RationalPointQuotient E q) (continuousCohomology 1 T.rep)
    (PrimeTorsion (continuousCohomology 1 D.globalPoints.rep) q)

variable (g : GlobalKummerSequence T D)
variable (forget : (v : RationalPlace) → continuousCohomology 1 (T.LocalRep v) →ₗ[ZMod q]
  PrimeTorsion (continuousCohomology 1 (D.localPoints v).rep) q)
variable (exactLocal : ∀ v, (δ v).range = (forget v).ker)
variable (square : ∀ v x, forget v (T.localization v x) = D.torsionLocalization q v (g.quotient x))

/-- The abstract diagram specialized to the actual continuous cohomology groups. -/
def arithmeticDiagram :
    KummerDiagram g (fun v ↦ ↥(continuousCohomology 1 (T.LocalRep v)))
      (fun v ↦ PrimeTorsion (continuousCohomology 1 (D.localPoints v).rep) q) where
  locX := T.localization
  locY := D.torsionLocalization q
  forget := forget
  finiteLocal v := (δ v).range
  finite_eq_ker := exactLocal
  commutes := square

/-- Global Kummer exactness and the local exactness and compatibility hypotheses
yield the arithmetic Selmer sequence with codomain classical Sha[q]. -/
def arithmeticKummerSequenceOfDiagram [E.IsElliptic] : ArithmeticKummerSequence T δ D := by
  let s : KummerSequence (ZMod q) (RationalPointQuotient E q) (T.selmer δ)
      (D.locallyTrivialTorsion q) :=
    (arithmeticDiagram T δ D g forget exactLocal square).selmerSequence
  let e := (D.shaTorsionEquiv q).symm
  exact {
    kummer := s.kummer
    quotient := e.toLinearMap.comp s.quotient
    kummer_injective := s.kummer_injective
    range_eq_ker := s.range_eq_ker.trans (LinearMap.ker_comp_of_ker_eq_bot s.quotient e.ker).symm
    quotient_surjective := e.surjective.comp s.quotient_surjective }

@[simp] theorem arithmeticKummerSequenceOfDiagram_kummer_val [E.IsElliptic]
    (P : RationalPointQuotient E q) :
    ((arithmeticKummerSequenceOfDiagram T δ D g forget exactLocal square).kummer P).val =
      g.kummer P := rfl

@[simp] theorem arithmeticKummerSequenceOfDiagram_quotient_val [E.IsElliptic]
    (s : T.selmer δ) :
    ((arithmeticKummerSequenceOfDiagram T δ D g forget exactLocal square).quotient s).val.val =
      (g.quotient s.val).val := by
  let t : D.locallyTrivialTorsion q :=
    (arithmeticDiagram T δ D g forget exactLocal square).selmerSequence.quotient s
  exact congrArg (fun y : D.locallyTrivialTorsion q ↦ y.val.val)
    ((D.shaTorsionEquiv q).apply_symm_apply t)

end RankTwoBSD.Arithmetic
