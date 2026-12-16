module

public import RankTwoBSD.TameWitness
public import Mathlib.Algebra.Polynomial.Div
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.RingTheory.Ideal.Span
public import Mathlib.Tactic.Ring

/-!
# One tame ray digit via Bullach–Honnor

We work with polynomial lifts of the projected symbol and a minimal relation matrix
modulo (q, Y³). Here X denotes Y. The arithmetic restriction and projected Fitting
inclusion are inputs. The maximal-minor bound and removal of # are proved below.
-/

@[expose] public section
noncomputable section

namespace RankTwoBSD.TameWitness

open Arithmetic Polynomial

variable {E : WeierstrassCurve ℚ} {q : ℕ} [Fact q.Prime]

/-- The weak ray condition includes exact depth one and all higher depths. -/
structure RayPrime (T : ResidualCoefficients E q) where
  prime : Nat.Primes
  large : 3 < q
  away : prime.val ≠ q
  goodQ : goodModelAt E q
  goodR : goodModelAt E prime.val
  ray : q ∣ prime.val - 1
  split (σ : Field.absoluteGaloisGroup (Completion (some prime))) (x : T.rep) :
    T.rep.ρ (decompositionMap (some prime) σ) x = x

/-- Forget the extra cyclotomic digit without weakening the Ota–Rubin API. -/
def SplitPrime.toRayPrime {T : ResidualCoefficients E q} (r : SplitPrime T) : RayPrime T :=
  ⟨r.prime, r.large, r.away, r.goodQ, r.goodR,
    dvd_trans (dvd_pow_self q (by decide : 2 ≠ 0)) r.ray, r.split⟩

namespace BullachHonnor

section Algebra
variable {k : Type*} [CommRing k]

/-- Inversion in the cubic quotient sends X to X² − X. -/
def invVar (k : Type*) [CommRing k] : k[X] := X ^ 2 - X

theorem invVar_inverse : X ^ 3 ∣ (1 + X) * (1 + invVar k) - 1 := by
  refine ⟨1, ?_⟩
  unfold invVar
  ring

private theorem cube_comp (p : k[X]) (h : X ^ 3 ∣ p) :
    X ^ 3 ∣ p.comp (invVar k) := by
  obtain ⟨u, rfl⟩ := h
  rw [mul_comp, pow_comp, X_comp]
  exact dvd_mul_of_dvd_left (pow_dvd_pow_of_dvd
    (show X ∣ invVar k from ⟨X - 1, by unfold invVar; ring⟩) 3) _

theorem cube_dvd_inversion (p : k[X]) :
    X ^ 3 ∣ p.comp (invVar k) ↔ X ^ 3 ∣ p := by
  refine ⟨fun h => ?_, cube_comp p⟩
  have twice := cube_comp _ h
  rw [comp_assoc] at twice
  have diff : X ^ 3 ∣ (invVar k).comp (invVar k) - X := by
    refine ⟨X - 2, ?_⟩
    simp only [invVar, sub_comp, pow_comp, X_comp]
    ring
  have congr : X ^ 3 ∣ p.comp ((invVar k).comp (invVar k)) - p := by
    have hh := dvd_trans diff (sub_dvd_eval_sub _ _ (p.map C))
    rw [eval_map, eval_map] at hh
    change X ^ 3 ∣ p.comp ((invVar k).comp (invVar k)) - p.comp X at hh
    rwa [comp_X] at hh
  exact (dvd_sub_right twice).mp congr

/-- Preimage of the reduced zeroth Fitting ideal in k[X]. The matrix has one row
per generator and one column per relation. Repeated columns are harmless. -/
def fittingModCube {n m : ℕ} (A : Matrix (Fin n) (Fin m) k[X]) : Ideal k[X] :=
  Ideal.span (insert (X ^ 3) (Set.range fun c : Fin n → Fin m => (A.submatrix id c).det))

theorem minor_dvd {n m : ℕ} (A : Matrix (Fin n) (Fin m) k[X])
    (minimal : ∀ i j, X ∣ A i j) (c : Fin n → Fin m) :
    X ^ n ∣ (A.submatrix id c).det := by
  choose B hB using show ∀ i j, ∃ b, A i j = X * b from minimal
  have eq : A.submatrix id c = (X : k[X]) • (Matrix.of B).submatrix id c := by
    apply Matrix.ext
    intro i j
    exact hB i (c j)
  rw [eq, Matrix.det_smul, Fintype.card_fin]
  exact dvd_mul_right _ _

theorem fitting_le_cube {n m : ℕ} (A : Matrix (Fin n) (Fin m) k[X])
    (minimal : ∀ i j, X ∣ A i j) (hn : 3 ≤ n) :
    fittingModCube A ≤ Ideal.span ({X ^ 3} : Set k[X]) := by
  apply Ideal.span_le.mpr
  intro z hz
  rw [SetLike.mem_coe, Ideal.mem_span_singleton]
  rcases hz with rfl | ⟨c, rfl⟩
  · exact dvd_refl _
  · exact dvd_trans (pow_dvd_pow X hn) (minor_dvd A minimal c)

end Algebra

/-- The exponents are the inverse discrete logarithms reduced to [0,q). -/
def projected {r : ℕ} [NeZero r] (log : (ZMod r)ˣ → Fin q)
    (symbol : (ZMod r)ˣ → ZMod q) : (ZMod q)[X] :=
  ∑ a, (1 + X) ^ (log a).val * C (symbol a)

theorem projected_coeff_two {r : ℕ} [NeZero r] (log : (ZMod r)ˣ → Fin q)
    (symbol : (ZMod r)ˣ → ZMod q) :
    (projected log symbol).coeff 2 = quadraticMoment log symbol := by
  unfold projected quadraticMoment
  rw [← lcoeff_apply, map_sum]
  simp only [lcoeff_apply, coeff_mul_C, coeff_one_add_X_pow]

/-- Sum the already normalized symbol values one logarithm fibre at a time. -/
def binMoment (bins : Fin q → ZMod q) : ZMod q :=
  ∑ j, (j.val.choose 2 : ZMod q) * bins j

theorem quadraticMoment_eq_bins {r : ℕ} [NeZero r] (log : (ZMod r)ˣ → Fin q)
    (symbol : (ZMod r)ˣ → ZMod q) :
    quadraticMoment log symbol =
      binMoment (fun j => ∑ a : (ZMod r)ˣ, if log a = j then symbol a else 0) := by
  unfold quadraticMoment binMoment
  simp_rw [Finset.mul_sum, mul_ite, mul_zero]
  rw [Finset.sum_comm (s := Finset.univ) (t := Finset.univ)]
  simp

local instance : DecidableEq (AlgebraicClosure ℚ) := Classical.decEq _

/-- The relation of the degree-q ray quotient does not kill any digit below three. -/
theorem ray_relation (large : 3 < q) :
    (X : (ZMod q)[X]) ^ 3 ∣ (1 + X) ^ q - 1 := by
  rw [add_pow_char, one_pow, add_sub_cancel_left]
  exact pow_dvd_pow X large.le

/-- Integral image hypothesis in finite-level coordinates. For every q^a-torsion
level all determinant-one matrices occur. This is an input about the actual
geometric torsion. Passage to the inverse limit is part of the external BH input. -/
def fullTateImage (E : WeierstrassCurve ℚ) (q : ℕ) : Prop :=
  ∀ a : ℕ, 0 < a →
    ∃ e : PrimeTorsion (GeometricPoints E ℚ) (q ^ a) ≃ₗ[ZMod (q ^ a)] (Fin 2 → ZMod (q ^ a)),
      ∀ M : Matrix (Fin 2) (Fin 2) (ZMod (q ^ a)), M.det = 1 →
        ∃ σ : Field.absoluteGaloisGroup ℚ, ∀ x,
          galoisOnPoints E σ (e.symm x) = (e.symm (M.mulVec x) : GeometricPoints E ℚ)

variable {T : ResidualCoefficients E q} {r : RayPrime T}
variable {F : IntermediateField ℚ (AlgebraicClosure ℚ)}

/-- BH 1.2 specialized to good q and the real degree-q field of prime conductor r.
The bound q > 3 and both good-model conditions are fields of RayPrime.
The no-roots branch of (ii) is used, and (iii) is vacuous at good reduction. -/
structure Hypotheses (r : RayPrime T) (F : IntermediateField ℚ (AlgebraicClosure ℚ)) : Prop where
  image : fullTateImage E q
  degree : Module.finrank ℚ F = q
  cyclotomic : F ≤ IntermediateField.adjoin ℚ
    {z : AlgebraicClosure ℚ | z ^ r.prime.val = 1}
  cyclic : IsCyclic (F ≃ₐ[ℚ] F)
  galois : IsGalois ℚ F
  realPlace : Nonempty (F →ₐ[ℚ] ℝ)
  noRoots : ∀ z : F, z ^ q = 1 → z = 1

local instance (p : Nat.Primes) : NeZero p.val := ⟨p.property.ne_zero⟩

/-- External data at the arithmetic boundary. The target of restriction is the
dual residual fibre in generator coordinates of a minimal presentation of X_F.
The matrix is lifted to polynomials before reducing modulo X³. The supplied
theta is a lift of the BH element in the same coordinate. -/
structure Inputs (δ : T.LocalKummerMaps) (r : RayPrime T)
    (F : IntermediateField ℚ (AlgebraicClosure ℚ)) where
  inverseLog : (ZMod r.prime.val)ˣ → Fin q
  logSurjective : Function.Surjective inverseLog
  logMul : ∀ a b, inverseLog (a * b) = inverseLog a + inverseLog b
  symbol : (ZMod r.prime.val)ˣ → ZMod q
  theta : (ZMod q)[X]
  scale : (ZMod q)ˣ
  normalization : X ^ 3 ∣ projected inverseLog symbol - C (scale : ZMod q) * theta
  generators : ℕ
  relations : ℕ
  matrix : Matrix (Fin generators) (Fin relations) (ZMod q)[X]
  minimal : ∀ i j, X ∣ matrix i j
  restriction : T.selmer δ →ₗ[ZMod q] (Fin generators → ZMod q)
  restrictionInj : Hypotheses r F → Function.Injective restriction
  /-- Projected Bullach–Honnor Theorem 1.4(b), arXiv:2511.07203v1.
  The arithmetic identification and base change are external, not axioms. -/
  bhFitting : Hypotheses r F → theta.comp (invVar (ZMod q)) ∈ fittingModCube matrix

variable {δ : T.LocalKummerMaps} (b : Inputs δ r F)

/-- Three or more minimal generators force every coefficient below degree three
to vanish, even when the Fitting inclusion is given only after inversion. -/
theorem vanishing_of_three (hyp : Hypotheses r F) (hn : 3 ≤ b.generators) :
    X ^ 3 ∣ projected b.inverseLog b.symbol := by
  have mem := fitting_le_cube b.matrix b.minimal hn (b.bhFitting hyp)
  have h := (cube_dvd_inversion b.theta).mp (Ideal.mem_span_singleton.mp mem)
  exact (dvd_sub_left (dvd_mul_of_dvd_right h (C (b.scale : ZMod q)))).mp b.normalization

theorem generators_le_two (hyp : Hypotheses r F)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) : b.generators ≤ 2 := by
  by_contra! excess
  apply witness
  rw [← projected_coeff_two]
  exact X_pow_dvd_iff.mp (vanishing_of_three b hyp excess) 2 (by decide)

theorem selmer_finrank_le_two (hyp : Hypotheses r F)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) :
    Module.finrank (ZMod q) (T.selmer δ) ≤ 2 := by
  have h := LinearMap.finrank_le_finrank_of_injective (b.restrictionInj hyp)
  rw [Module.finrank_fin_fun] at h
  exact h.trans (generators_le_two b hyp witness)

variable [E.IsElliptic] {D : FullPointLocalization E}

theorem kummer_surjective (hyp : Hypotheses r F) (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod q) (RationalPointQuotient E q) = 2)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) :
    Function.Surjective seq.kummer := by
  let _ := FiniteDimensional.of_injective b.restriction (b.restrictionInj hyp)
  exact kummer_surjective_of_finrank_le_two seq rankTwo (selmer_finrank_le_two b hyp witness)

theorem sha_primary_eq_bot (hyp : Hypotheses r F) (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod q) (RationalPointQuotient E q) = 2)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) :
    AddCommGroup.primaryComponent D.sha q = ⊥ :=
  sha_primary_eq_bot_of_kummer_surjective seq (kummer_surjective b hyp seq rankTwo witness)

end BullachHonnor
end RankTwoBSD.TameWitness