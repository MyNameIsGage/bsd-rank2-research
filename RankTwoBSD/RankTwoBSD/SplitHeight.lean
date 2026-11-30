module

public import Mathlib.Algebra.Field.ZMod
public import Mathlib.GroupTheory.OrderOfElement
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-! The mixed height uses the rational basis in its rows and an oriented strict
basis in its columns. The integral cancellation precedes residue reduction. -/

@[expose] public section
namespace RankTwoBSD.SplitHeight

abbrev Mat₂ (R : Type*) := Matrix (Fin 2) (Fin 2) R

/-- Columns of V are lifts of the Frobenius Kummer vectors. In the intended
Tate lattice, C is Fr − 1, U is the strict basis, and C S = V U determines
the integral lifts of the two strict division columns. -/
structure LatticePresentation {R : Type*} [CommRing R] (J : R) (V : Mat₂ R) where
  frobeniusMinusOne : Mat₂ R
  strictBasis : Mat₂ R
  division : Mat₂ R
  lift : frobeniusMinusOne * division = V * strictBasis
  index_eq : frobeniusMinusOne.det = strictBasis.det * J
  oriented_index_ne_zero : strictBasis.det ≠ 0

/-- The canceled factor d = det U can vanish in the residue field. -/
theorem LatticePresentation.index_mul_det {R : Type*} [CommRing R] [IsDomain R]
    {J : R} {V : Mat₂ R} (L : LatticePresentation J V) : J * L.division.det = V.det := by
  have h := congrArg Matrix.det L.lift
  rw [Matrix.det_mul, Matrix.det_mul, L.index_eq, mul_assoc, mul_comm V.det] at h
  exact mul_left_cancel₀ L.oriented_index_ne_zero h

/-- The logarithm of the Weil pairing in an oriented symplectic basis. -/
def kummerWedge {k : Type*} [CommRing k] (V : Mat₂ k) : k :=
  V 0 0 * V 1 1 - V 1 0 * V 0 1

theorem kummerWedge_eq_det {k : Type*} [CommRing k] (V : Mat₂ k) :
    kummerWedge V = V.det := by
  rw [kummerWedge, Matrix.det_fin_two, mul_comm (V 1 0)]

/-- The entries pair the columns of V with those of S in the same symplectic basis. -/
def mixedPairing {k : Type*} [CommRing k] (V S : Mat₂ k) : Mat₂ k :=
  V.transpose * !![0, 1; -1, 0] * S

/-- The common reciprocity sign multiplies both rows. -/
theorem mixedPairing_det {k : Type*} [CommRing k] {V S H : Mat₂ k}
    (height : H = mixedPairing V S ∨ H = -mixedPairing V S) :
    H.det = V.det * S.det := by
  have detPair : (mixedPairing V S).det = V.det * S.det := by
    simp [mixedPairing, Matrix.det_mul, Matrix.det_transpose, Matrix.det_fin_two_of]
  rcases height with h | h
  · rw [h, detPair]
  · simp [h, Matrix.det_neg, detPair]

/-- Reduction of the integral lattice identity and the entrywise height comparison.
No inverse of det U or det C in the residue ring occurs in the statement. -/
theorem LatticePresentation.height_det {R k : Type*} [CommRing R] [IsDomain R] [CommRing k]
    {J : R} {V : Mat₂ R} (L : LatticePresentation J V) (reduce : R →+* k) (H : Mat₂ k)
    (height : H = mixedPairing (reduce.mapMatrix V) (reduce.mapMatrix L.division) ∨
      H = -mixedPairing (reduce.mapMatrix V) (reduce.mapMatrix L.division)) :
    reduce J * H.det = kummerWedge (reduce.mapMatrix V) ^ 2 := by
  have h := congrArg reduce L.index_mul_det
  rw [map_mul, reduce.map_det, reduce.map_det] at h
  rw [mixedPairing_det height, kummerWedge_eq_det, pow_two, mul_left_comm, h]

/-- D models E(𝔽ᵣ), points is the image of rational points, and toPlane is the
surjective residual Kummer map. Every point in that image maps into the span
of the two indicated Kummer columns. -/
structure ReductionImage {q : ℕ} (D : Type*) [AddCommGroup D] [Finite D] (V : Mat₂ (ZMod q)) where
  points : AddSubgroup D
  toPlane : D →+ (Fin 2 → ZMod q)
  onto : Function.Surjective toPlane
  inSpan (x : D) (hx : x ∈ points) : ∃ v, V.mulVec v = toPlane x

/-- Multiplication by the subgroup index lands in the subgroup. If the index
were a unit mod q, the Kummer columns would therefore span the entire plane. -/
theorem ReductionImage.dvd_index_of_dependent {q : ℕ} [Fact q.Prime]
    {D : Type*} [AddCommGroup D] [Finite D] {V : Mat₂ (ZMod q)} (image : ReductionImage D V)
    (hw : kummerWedge V = 0) : q ∣ image.points.index := by
  apply (ZMod.natCast_eq_zero_iff _ _).mp
  by_contra hJ
  have onto : Function.Surjective V.mulVec := by
    intro y
    obtain ⟨x, hx⟩ := image.onto ((image.points.index : ZMod q)⁻¹ • y)
    obtain ⟨v, hv⟩ := image.inSpan _ (image.points.nsmul_index_mem x)
    exact ⟨v, by rw [hv, map_nsmul, hx, ← Nat.cast_smul_eq_nsmul (ZMod q),
      smul_smul, mul_inv_cancel₀ hJ, one_smul]⟩
  have unit := V.isUnit_iff_isUnit_det.mp (Matrix.mulVec_surjective_iff_isUnit.mp onto)
  exact unit.ne_zero ((kummerWedge_eq_det V).symm.trans hw)

/-- Both strata in the trivial torsion and component-group normalization of 389a1.
The index is [D : image of rational points]. The mixed height comparison is
required only for independent columns. -/
theorem splitPrime_height_det {R : Type*} [CommRing R] [IsDomain R] {q : ℕ} [Fact q.Prime]
    {D : Type*} [AddCommGroup D] [Finite D] (reduce : R →+* ZMod q)
    (V : Mat₂ R) (H : Mat₂ (ZMod q)) (image : ReductionImage D (reduce.mapMatrix V))
    (independentHeight : kummerWedge (reduce.mapMatrix V) ≠ 0 →
      ∃ L : LatticePresentation (image.points.index : R) V,
        H = mixedPairing (reduce.mapMatrix V) (reduce.mapMatrix L.division) ∨
        H = -mixedPairing (reduce.mapMatrix V) (reduce.mapMatrix L.division)) :
    (image.points.index : ZMod q) * H.det = kummerWedge (reduce.mapMatrix V) ^ 2 := by
  by_cases hw : kummerWedge (reduce.mapMatrix V) = 0
  · have hJ : (image.points.index : ZMod q) = 0 :=
      (ZMod.natCast_eq_zero_iff _ _).mpr (image.dvd_index_of_dependent hw)
    rw [hJ, hw, zero_mul, zero_pow (by decide : 2 ≠ 0)]
  · obtain ⟨L, height⟩ := independentHeight hw
    simpa only [map_natCast] using L.height_det reduce H height

end RankTwoBSD.SplitHeight
