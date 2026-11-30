module

public import Mathlib.Algebra.Field.ZMod
public import Mathlib.Algebra.Module.ZMod
public import Mathlib.GroupTheory.QuotientGroup.Basic
public import Mathlib.Data.Fin.VecNotation
public import Mathlib.LinearAlgebra.Dual.Lemmas
public import Mathlib.LinearAlgebra.LinearIndependent.Basic
public import Mathlib.RepresentationTheory.Basic
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.FinCases

/-!
# Cocycle restriction and joint translations

Over a field of characteristic different from two, comparison of a crossed
homomorphism at `zg` and `gz` gives an explicit coboundary when a central
element acts by negation. After restriction to a group acting trivially,
the coordinates are ordinary additive characters. Their independence gives
surjectivity of their joint map under the scalar-relation property for proper
stable subspaces. The source of the additive map may be noncommutative.
-/

@[expose] public section

namespace RankTwoBSD

/-- The central-minus-one argument, with the convention `δv(g) = ρ(g)v − v`. -/
theorem cocycle_coboundary_of_central_neg
    {K G W : Type*} [Field K] [Group G] [AddCommGroup W] [Module K W]
    (ρ : Representation K G W) (z : G) (hz : ∀ g, Commute z g)
    (zneg : ∀ w, ρ z w = -w) (htwo : (2 : K) ≠ 0)
    (f : G → W) (crossed : ∀ g h, f (g * h) = ρ g (f h) + f g) :
    ∃ v : W, ∀ g, ρ g v - v = f g := by
  refine ⟨-((2 : K)⁻¹ • f z), fun g => ?_⟩
  have h : -(f g) + f z = ρ g (f z) + f g := calc
    _ = f (z * g) := by rw [crossed, zneg]
    _ = f (g * z) := congrArg f (hz g).eq
    _ = _ := crossed g z
  have hdouble : (2 : K) • f g = f z - ρ g (f z) := calc
    _ = (ρ g (f z) + f g - ρ g (f z)) + f g := by rw [two_smul]; abel
    _ = _ := by rw [← h]; abel
  calc
    _ = (2 : K)⁻¹ • (f z - ρ g (f z)) := by rw [map_neg, map_smul, smul_sub]; abel
    _ = _ := by rw [← hdouble, inv_smul_smul₀ htwo]

/-- Odd-prime specialization of the central-minus-one argument. -/
theorem residual_cocycle_coboundary_of_central_neg
    {q : ℕ} [Fact q.Prime] (hq : 2 < q)
    {G W : Type*} [Group G] [AddCommGroup W] [Module (ZMod q) W]
    (ρ : Representation (ZMod q) G W) (z : G) (hz : ∀ g, Commute z g)
    (zneg : ∀ w, ρ z w = -w)
    (f : G → W) (crossed : ∀ g h, f (g * h) = ρ g (f h) + f g) :
    ∃ v : W, ∀ g, ρ g v - v = f g := by
  apply cocycle_coboundary_of_central_neg ρ z hz zneg _ f crossed
  exact fun h => (Nat.not_dvd_of_pos_of_lt (by decide) hq) ((ZMod.natCast_eq_zero_iff 2 q).mp h)

section JointMap

variable {q : ℕ} [Fact q.Prime] {G A W ι : Type*} [Group G] [AddGroup A]
variable [AddCommGroup W] [Module (ZMod q) W] [Fintype ι]

/-- For an isotypic power of an absolutely simple representation with scalar
endomorphisms, the required representation-theoretic input says every proper
stable subspace satisfies a nonzero scalar relation among the coordinates. -/
def ProperStableScalarRelation (ρ : Representation (ZMod q) G W) (ι : Type*) [Fintype ι] : Prop :=
  ∀ U : Submodule (ZMod q) (ι → W),
    (∀ g : G, ∀ w ∈ U, (fun i => ρ g (w i)) ∈ U) → U ≠ ⊤ →
    ∃ a : ι → ZMod q, a ≠ 0 ∧ ∀ w ∈ U, ∑ i, a i • w i = 0

/-- If the joint translations have stable image, a proper image would give
a nontrivial relation between the independent coordinate characters. -/
theorem jointTranslation_surjective
    (ρ : Representation (ZMod q) G W) (relations : ProperStableScalarRelation ρ ι)
    (joint : A →+ (ι → W))
    (stable : ∀ g : G, ∀ x : A, ∃ y : A, ∀ i, joint y i = ρ g (joint x i))
    (independent : LinearIndependent (ZMod q) (fun i x => joint x i)) :
    Function.Surjective joint := by
  let U := AddSubgroup.toZModSubmodule q joint.range
  have hstable : ∀ g : G, ∀ w ∈ U, (fun i => ρ g (w i)) ∈ U := by
    rintro g w ⟨x, rfl⟩
    obtain ⟨y, hy⟩ := stable g x
    exact ⟨y, funext hy⟩
  have htop : U = ⊤ := by
    by_contra hproper
    obtain ⟨a, ha, hrel⟩ := relations U hstable hproper
    apply ha
    apply funext
    apply Fintype.linearIndependent_iff.mp independent a
    funext x
    simpa [Finset.sum_apply] using hrel (joint x) ⟨x, rfl⟩
  intro w
  change w ∈ U
  rw [htop]
  exact Submodule.mem_top

/-- The first isomorphism theorem provides the translation coordinates for the
quotient by the common kernel, including when the joint source is infinite. -/
noncomputable def translationQuotientEquiv
    (ρ : Representation (ZMod q) G W) (relations : ProperStableScalarRelation ρ ι)
    (joint : A →+ (ι → W))
    (stable : ∀ g : G, ∀ x : A, ∃ y : A, ∀ i, joint y i = ρ g (joint x i))
    (independent : LinearIndependent (ZMod q) (fun i x => joint x i)) :
    A ⧸ joint.ker ≃+ (ι → W) :=
  QuotientAddGroup.quotientKerEquivOfSurjective joint
    (jointTranslation_surjective ρ relations joint stable independent)

end JointMap

/-- On the standard plane it suffices for the image of the representation to
contain a swap and an upper shear. Subtraction of the identity from the shear
extracts a coordinate. A single linear form annihilating the resulting proper
subspace then gives the same scalar relation in both coordinates. -/
theorem properStableScalarRelation_of_plane_generators
    {q : ℕ} [Fact q.Prime] {G ι : Type*} [Group G] [Fintype ι]
    (ρ : Representation (ZMod q) G (Fin 2 → ZMod q)) (swap shear : G)
    (hswap : ∀ v, ρ swap v = ![v 1, v 0])
    (hshear : ∀ v, ρ shear v = ![v 0 + v 1, v 1]) :
    ProperStableScalarRelation ρ ι := by
  classical
  intro U stable proper
  let left : (ι → ZMod q) →ₗ[ZMod q] (ι → Fin 2 → ZMod q) :=
    { toFun := fun x i => ![x i, 0]
      map_add' := by intro x y; funext i j; fin_cases j <;> simp
      map_smul' := by intro a x; funext i j; fin_cases j <;> simp }
  let R := U.comap left
  have swap_mem (w : ι → Fin 2 → ZMod q) (hw : w ∈ U) :
      (fun i => ![w i 1, w i 0]) ∈ U := by
    simpa only [hswap] using stable swap w hw
  have snd_mem (w : ι → Fin 2 → ZMod q) (hw : w ∈ U) :
      (fun i => w i 1) ∈ R := by
    have h := U.sub_mem (stable shear w hw) hw
    change left (fun i => w i 1) ∈ U
    convert h using 1
    funext i j
    fin_cases j <;> simp [left, hshear]
  have fst_mem (w : ι → Fin 2 → ZMod q) (hw : w ∈ U) :
      (fun i => w i 0) ∈ R := by
    simpa using snd_mem _ (swap_mem w hw)
  have hR : R ≠ ⊤ := by
    intro h
    apply proper
    apply top_unique
    intro w _
    have hall (x : ι → ZMod q) : left x ∈ U := by
      change x ∈ R
      rw [h]
      exact Submodule.mem_top
    have hw := U.add_mem (hall (fun i => w i 0)) (swap_mem _ (hall (fun i => w i 1)))
    convert hw using 1
    funext i j
    fin_cases j <;> simp [left]
  obtain ⟨φ, hφ, himage⟩ := Submodule.exists_dual_map_eq_bot_of_lt_top hR.lt_top inferInstance
  let a : ι → ZMod q := fun i => φ (Pi.single i 1)
  have repr (x : ι → ZMod q) : φ x = ∑ i, a i * x i := calc
    _ = φ (∑ i, x i • Pi.single i (1 : ZMod q)) := congrArg φ (pi_eq_sum_univ' x)
    _ = _ := by simp [a, mul_comm]
  have vanish (x : ι → ZMod q) (hx : x ∈ R) : φ x = 0 := by
    have h : φ x ∈ R.map φ := ⟨x, hx, rfl⟩
    simpa [himage] using h
  refine ⟨a, ?_, ?_⟩
  · intro ha
    apply hφ
    apply LinearMap.ext
    intro x
    simpa [ha] using repr x
  · intro w hw
    funext j
    have hj : (fun i => w i j) ∈ R := by
      fin_cases j
      · exact fst_mem w hw
      · exact snd_mem w hw
    have h := vanish _ hj
    rw [repr] at h
    simpa using h

end RankTwoBSD
