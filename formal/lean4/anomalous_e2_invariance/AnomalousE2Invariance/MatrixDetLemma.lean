module

public import Mathlib.LinearAlgebra.Matrix.Adjugate
public import Mathlib.Algebra.Polynomial.Basic

/-!
# Matrix Determinant Lemma and Adjugate Congruence Identities

Pure commutative-ring linear algebra underlying Theorem 4.1 (Theorem C: Anomalous `E₂`-invariance)
of `paper/v2/sha_hecke_rows_v2.tex`.

All identities hold over an arbitrary commutative ring `R` and any finite index type `n`,
without requiring invertibility or division by 2:

* `det_add_vecMulVec` / `det_add_smul_vecMulVec` / `det_sub_smul_vecMulVec`:
  the Matrix Determinant Lemma
  `det (G + c • u vᵀ) = det G + c * (vᵀ * adj(G) * u)`.
* `quadForm_adjugate_add_smul_vecMulVec` / `quadForm_adjugate_sub_smul_vecMulVec`:
  invariance of `κ = vᵀ * adj(G) * u` under rank-one shifts `G ↦ G ± c • u vᵀ`.
* `quadForm_adjugate_congr`:
  congruence transformation
  `(Sᵀ v)ᵀ * adj(Sᵀ G S) * (Sᵀ u) = (det S)² * (vᵀ * adj(G) * u)`.
* `adjugate_inv_mul_mul_inv`:
  the explicit adjugate identity
  `adj(D⁻¹ G₁ D⁻¹) = (det D⁻¹)² • (D * adj(G₁) * D)` used in Theorem 4.1(3).
-/

@[expose] public section

namespace AnomalousE2Invariance

open Matrix Polynomial

section CommRing

variable {n : Type*} [Fintype n] [DecidableEq n] {R : Type*} [CommRing R]

/-- Replace the rows indexed by `s` in `G` by `G i + u i • v`. -/
private def partialRowRankOne (G : Matrix n n R) (u v : n → R) (s : Finset n) : Matrix n n R :=
  Matrix.of fun i j => if i ∈ s then G i j + u i * v j else G i j

omit [Fintype n] in
private lemma partialRowRankOne_empty (G : Matrix n n R) (u v : n → R) :
    partialRowRankOne G u v ∅ = G := by
  ext i j
  simp [partialRowRankOne]

private lemma partialRowRankOne_univ (G : Matrix n n R) (u v : n → R) :
    partialRowRankOne G u v Finset.univ = G + Matrix.vecMulVec u v := by
  ext i j
  simp [partialRowRankOne, Matrix.vecMulVec]

omit [Fintype n] in
private lemma partialRowRankOne_row_of_not_mem (G : Matrix n n R) (u v : n → R)
    {s : Finset n} {a : n} (ha : a ∉ s) :
    partialRowRankOne G u v s a = G a := by
  ext j
  simp [partialRowRankOne, ha]

omit [Fintype n] in
private lemma partialRowRankOne_insert (G : Matrix n n R) (u v : n → R)
    {s : Finset n} {a : n} (ha : a ∉ s) :
    partialRowRankOne G u v (insert a s) =
      (partialRowRankOne G u v s).updateRow a (G a + u a • v) := by
  ext i j
  by_cases hi : i = a
  · subst hi
    simp [partialRowRankOne, Matrix.updateRow_self]
  · simp [partialRowRankOne, hi]

private lemma det_updateRow_partialRowRankOne (G : Matrix n n R) (u v : n → R)
    (s : Finset n) {a : n} (ha : a ∉ s) :
    ((partialRowRankOne G u v s).updateRow a v).det = (G.updateRow a v).det := by
  induction s using Finset.induction_on with
  | empty =>
    rw [partialRowRankOne_empty]
  | @insert b t hbt ih =>
    have hab : a ≠ b := fun h => ha (h ▸ Finset.mem_insert_self b t)
    have hat : a ∉ t := fun h => ha (Finset.mem_insert_of_mem h)
    have hupd :
        (partialRowRankOne G u v (insert b t)).updateRow a v =
          ((partialRowRankOne G u v t).updateRow a v).updateRow b (G b + u b • v) := by
      ext i j
      by_cases hib : i = b
      · subst hib
        simp [Matrix.updateRow_self, Matrix.updateRow_ne hab.symm, partialRowRankOne]
      · by_cases hia : i = a
        · subst hia
          simp [Matrix.updateRow_self, Matrix.updateRow_ne hib]
        · simp [Matrix.updateRow_ne hia, partialRowRankOne, hib]
    rw [hupd, Matrix.det_updateRow_add, Matrix.det_updateRow_smul]
    have hzero : (((partialRowRankOne G u v t).updateRow a v).updateRow b v).det = 0 := by
      apply Matrix.det_zero_of_row_eq hab.symm
      rw [Matrix.updateRow_self, Matrix.updateRow_ne hab, Matrix.updateRow_self]
    have hkeep :
        ((partialRowRankOne G u v t).updateRow a v).updateRow b (G b) =
          (partialRowRankOne G u v t).updateRow a v := by
      ext i j
      by_cases hib : i = b
      · subst hib
        rw [Matrix.updateRow_self, Matrix.updateRow_ne hab.symm]
        exact congrFun (partialRowRankOne_row_of_not_mem G u v hbt).symm j
      · rw [Matrix.updateRow_ne hib]
    rw [hzero, mul_zero, add_zero, hkeep]
    exact ih hat

private lemma det_partialRowRankOne (G : Matrix n n R) (u v : n → R) (s : Finset n) :
    (partialRowRankOne G u v s).det = G.det + ∑ i ∈ s, u i * (G.updateRow i v).det := by
  induction s using Finset.induction_on with
  | empty =>
    simp [partialRowRankOne_empty]
  | @insert a t hat ih =>
    rw [partialRowRankOne_insert G u v hat, Matrix.det_updateRow_add, Matrix.det_updateRow_smul]
    have hkeep : (partialRowRankOne G u v t).updateRow a (G a) = partialRowRankOne G u v t := by
      rw [← partialRowRankOne_row_of_not_mem G u v hat, Matrix.updateRow_eq_self]
    rw [hkeep, det_updateRow_partialRowRankOne G u v t hat, ih, Finset.sum_insert hat]
    ring

lemma det_updateRow_eq_adjugate_transpose_mulVec (G : Matrix n n R) (v : n → R) (i : n) :
    (G.updateRow i v).det = (G.adjugateᵀ *ᵥ v) i := by
  rw [← Matrix.cramer_transpose_apply, Matrix.cramer_eq_adjugate_mulVec, Matrix.adjugate_transpose]

/-- **Matrix Determinant Lemma** over an arbitrary commutative ring:
`det (G + u vᵀ) = det G + vᵀ adj(G) u`. -/
theorem det_add_vecMulVec (G : Matrix n n R) (u v : n → R) :
    (G + Matrix.vecMulVec u v).det = G.det + dotProduct v (G.adjugate *ᵥ u) := by
  rw [← partialRowRankOne_univ, det_partialRowRankOne]
  congr 1
  calc
    ∑ i : n, u i * (G.updateRow i v).det
        = ∑ i : n, u i * (G.adjugateᵀ *ᵥ v) i := by
          simp_rw [det_updateRow_eq_adjugate_transpose_mulVec]
    _ = dotProduct u (G.adjugateᵀ *ᵥ v) := rfl
    _ = dotProduct (u ᵥ* G.adjugateᵀ) v := by
          rw [Matrix.dotProduct_mulVec]
    _ = dotProduct v (G.adjugate *ᵥ u) := by
          rw [Matrix.vecMul_transpose, dotProduct_comm]

/-- Scaled Matrix Determinant Lemma:
`det (G + c • u vᵀ) = det G + c * (vᵀ adj(G) u)`. -/
theorem det_add_smul_vecMulVec (G : Matrix n n R) (c : R) (u v : n → R) :
    (G + c • Matrix.vecMulVec u v).det = G.det + c * dotProduct v (G.adjugate *ᵥ u) := by
  have hsmul : c • Matrix.vecMulVec u v = Matrix.vecMulVec (c • u) v := by
    ext i j
    simp [Matrix.vecMulVec, mul_assoc]
  rw [hsmul, det_add_vecMulVec, Matrix.mulVec_smul, dotProduct_smul, smul_eq_mul]

/-- Subtracted scaled Matrix Determinant Lemma (the sign convention of Theorem 4.1(1)):
`det (G - c • u vᵀ) = det G - c * (vᵀ adj(G) u)`. -/
theorem det_sub_smul_vecMulVec (G : Matrix n n R) (c : R) (u v : n → R) :
    (G - c • Matrix.vecMulVec u v).det = G.det - c * dotProduct v (G.adjugate *ᵥ u) := by
  rw [sub_eq_add_neg, ← neg_smul, det_add_smul_vecMulVec]
  ring

omit [Fintype n] [DecidableEq n] in
private lemma map_vecMulVec {S : Type*} [CommRing S] (f : R →+* S) (u v : n → R) :
    (Matrix.vecMulVec u v).map f = Matrix.vecMulVec (f ∘ u) (f ∘ v) := by
  ext i j
  simp [Matrix.vecMulVec]

private lemma map_dotProduct_adjugate_mulVec {S : Type*} [CommRing S] (f : R →+* S)
    (G : Matrix n n R) (u v : n → R) :
    dotProduct (f ∘ v) ((G.map f).adjugate *ᵥ (f ∘ u)) =
      f (dotProduct v (G.adjugate *ᵥ u)) := by
  have hadj : (G.map f).adjugate = G.adjugate.map f := by
    simpa [RingHom.mapMatrix_apply] using (f.map_adjugate G).symm
  rw [hadj]
  simp only [dotProduct, Matrix.mulVec, Function.comp_apply, Matrix.map_apply, map_sum, map_mul]

/-- **Rank-one shift invariance of `κ`:**
`vᵀ adj(G + c • u vᵀ) u = vᵀ adj(G) u` over any commutative ring `R`. -/
theorem quadForm_adjugate_add_smul_vecMulVec (G : Matrix n n R) (c : R) (u v : n → R) :
    dotProduct v ((G + c • Matrix.vecMulVec u v).adjugate *ᵥ u) =
      dotProduct v (G.adjugate *ᵥ u) := by
  let Gp : Matrix n n R[X] := G.map Polynomial.C
  let up : n → R[X] := Polynomial.C ∘ u
  let vp : n → R[X] := Polynomial.C ∘ v
  have hmat :
      (G + c • Matrix.vecMulVec u v).map Polynomial.C +
          (Polynomial.X : R[X]) • Matrix.vecMulVec up vp =
        Gp + (Polynomial.C c + (Polynomial.X : R[X])) • Matrix.vecMulVec up vp := by
    refine Matrix.ext fun i j => ?_
    simp only [Matrix.add_apply, Matrix.map_apply, Matrix.smul_apply, Matrix.vecMulVec_apply,
      smul_eq_mul, Function.comp_apply, map_add, map_mul, Gp, up, vp]
    ring
  have hdet := congrArg Matrix.det hmat
  rw [det_add_smul_vecMulVec, det_add_smul_vecMulVec] at hdet
  have h1 : dotProduct vp (((G + c • Matrix.vecMulVec u v).map Polynomial.C).adjugate *ᵥ up) =
      Polynomial.C (dotProduct v ((G + c • Matrix.vecMulVec u v).adjugate *ᵥ u)) :=
    map_dotProduct_adjugate_mulVec Polynomial.C _ u v
  have h2 : dotProduct vp (Gp.adjugate *ᵥ up) =
      Polynomial.C (dotProduct v (G.adjugate *ᵥ u)) :=
    map_dotProduct_adjugate_mulVec Polynomial.C G u v
  have hd1 : ((G + c • Matrix.vecMulVec u v).map Polynomial.C).det =
      Polynomial.C (G + c • Matrix.vecMulVec u v).det := by
    simpa [RingHom.mapMatrix_apply] using (Polynomial.C.map_det (G + c • Matrix.vecMulVec u v)).symm
  have hd2 : Gp.det = Polynomial.C G.det := by
    simpa [Gp, RingHom.mapMatrix_apply] using (Polynomial.C.map_det G).symm
  rw [h1, h2, hd1, hd2] at hdet
  have hcoeff := congrArg (fun P : R[X] => P.coeff 1) hdet
  simpa [add_mul, Polynomial.coeff_C, Polynomial.coeff_X_mul] using hcoeff

/-- Subtracted form of rank-one shift invariance of `κ`:
`vᵀ adj(G - c • u vᵀ) u = vᵀ adj(G) u`. -/
theorem quadForm_adjugate_sub_smul_vecMulVec (G : Matrix n n R) (c : R) (u v : n → R) :
    dotProduct v ((G - c • Matrix.vecMulVec u v).adjugate *ᵥ u) =
      dotProduct v (G.adjugate *ᵥ u) := by
  rw [sub_eq_add_neg, ← neg_smul, quadForm_adjugate_add_smul_vecMulVec]

omit [DecidableEq n] in
lemma transpose_mul_vecMulVec_mul (S : Matrix n n R) (u v : n → R) :
    Sᵀ * Matrix.vecMulVec u v * S = Matrix.vecMulVec (Sᵀ *ᵥ u) (Sᵀ *ᵥ v) := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.vecMulVec, Matrix.mulVec,
    dotProduct, Matrix.of_apply]
  calc
    ∑ x : n, (∑ k : n, S k i * (u k * v x)) * S x j
        = ∑ x : n, (∑ k : n, S k i * u k) * (v x * S x j) := by
          refine Finset.sum_congr rfl fun x _ => ?_
          rw [Finset.sum_mul, Finset.sum_mul]
          refine Finset.sum_congr rfl fun k _ => by ring
    _ = (∑ k : n, S k i * u k) * ∑ x : n, S x j * v x := by
          rw [← Finset.mul_sum]
          congr 1
          refine Finset.sum_congr rfl fun x _ => by ring

/-- **Congruence transformation of `κ = vᵀ adj(G) u`:**
For any square matrix `S` (not necessarily invertible) over a commutative ring `R`,
`(Sᵀ v)ᵀ adj(Sᵀ G S) (Sᵀ u) = (det S)² * (vᵀ adj(G) u)`. -/
theorem quadForm_adjugate_congr (G S : Matrix n n R) (u v : n → R) :
    dotProduct (Sᵀ *ᵥ v) ((Sᵀ * G * S).adjugate *ᵥ (Sᵀ *ᵥ u)) =
      S.det ^ 2 * dotProduct v (G.adjugate *ᵥ u) := by
  let Gp : Matrix n n R[X] := G.map Polynomial.C
  let Sp : Matrix n n R[X] := S.map Polynomial.C
  let up : n → R[X] := Polynomial.C ∘ u
  let vp : n → R[X] := Polynomial.C ∘ v
  have hmat :
      Spᵀ * (Gp + (Polynomial.X : R[X]) • Matrix.vecMulVec up vp) * Sp =
        (Sᵀ * G * S).map Polynomial.C +
          (Polynomial.X : R[X]) •
            Matrix.vecMulVec (Polynomial.C ∘ (Sᵀ *ᵥ u)) (Polynomial.C ∘ (Sᵀ *ᵥ v)) := by
    have hmul :
        Spᵀ * (Gp + (Polynomial.X : R[X]) • Matrix.vecMulVec up vp) * Sp =
          Spᵀ * Gp * Sp + (Polynomial.X : R[X]) • (Spᵀ * Matrix.vecMulVec up vp * Sp) := by
      simp [Matrix.mul_add, Matrix.add_mul]
    rw [hmul, transpose_mul_vecMulVec_mul]
    congr 1
    · ext i j
      simp [Gp, Sp, Matrix.mul_apply, map_sum, map_mul]
    · congr 1
      ext i j
      simp [Sp, up, vp, Matrix.vecMulVec, Matrix.mulVec, dotProduct, map_sum, map_mul]
  have hdet := congrArg Matrix.det hmat
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose,
      det_add_smul_vecMulVec, det_add_smul_vecMulVec] at hdet
  have hSp : Sp.det = Polynomial.C S.det := by
    simpa [Sp, RingHom.mapMatrix_apply] using (Polynomial.C.map_det S).symm
  have hGp : Gp.det = Polynomial.C G.det := by
    simpa [Gp, RingHom.mapMatrix_apply] using (Polynomial.C.map_det G).symm
  have hSGS : ((Sᵀ * G * S).map Polynomial.C).det = Polynomial.C (Sᵀ * G * S).det := by
    simpa [RingHom.mapMatrix_apply] using (Polynomial.C.map_det (Sᵀ * G * S)).symm
  have hk1 : dotProduct vp (Gp.adjugate *ᵥ up) = Polynomial.C (dotProduct v (G.adjugate *ᵥ u)) :=
    map_dotProduct_adjugate_mulVec Polynomial.C G u v
  have hk2 :
      dotProduct (Polynomial.C ∘ (Sᵀ *ᵥ v))
        (((Sᵀ * G * S).map Polynomial.C).adjugate *ᵥ (Polynomial.C ∘ (Sᵀ *ᵥ u))) =
      Polynomial.C (dotProduct (Sᵀ *ᵥ v) ((Sᵀ * G * S).adjugate *ᵥ (Sᵀ *ᵥ u))) :=
    map_dotProduct_adjugate_mulVec Polynomial.C (Sᵀ * G * S) (Sᵀ *ᵥ u) (Sᵀ *ᵥ v)
  rw [hSp, hGp, hSGS, hk1, hk2] at hdet
  have hcoeff := congrArg (fun P : R[X] => P.coeff 1) hdet
  have hstep :
      (Polynomial.C S.det * (Polynomial.C G.det + X * Polynomial.C (dotProduct v (G.adjugate *ᵥ u))) *
          Polynomial.C S.det).coeff 1 =
        S.det ^ 2 * dotProduct v (G.adjugate *ᵥ u) := by
    have : Polynomial.C S.det *
            (Polynomial.C G.det + X * Polynomial.C (dotProduct v (G.adjugate *ᵥ u))) *
            Polynomial.C S.det =
          Polynomial.C (S.det ^ 2 * G.det) +
            X * Polynomial.C (S.det ^ 2 * dotProduct v (G.adjugate *ᵥ u)) := by
      simp only [map_mul, map_pow]
      ring
    rw [this, Polynomial.coeff_add, Polynomial.coeff_C, Polynomial.coeff_X_mul, Polynomial.coeff_C]
    simp
  rw [hstep] at hcoeff
  simpa [Polynomial.coeff_C, Polynomial.coeff_X_mul] using hcoeff.symm

/-- Explicit adjugate of a two-sided inverse-scaled matrix:
if `D_inv * D = 1`, then
`adj(D_inv * G₁ * D_inv) = (det D_inv)² • (D * adj(G₁) * D)`. -/
theorem adjugate_inv_mul_mul_inv (G₁ D D_inv : Matrix n n R)
    (hDD' : D_inv * D = 1) :
    (D_inv * G₁ * D_inv).adjugate = D_inv.det ^ 2 • (D * G₁.adjugate * D) := by
  have hadj_Dinv : D_inv.adjugate = D_inv.det • D := by
    calc
      D_inv.adjugate = D_inv.adjugate * (D_inv * D) := by rw [hDD', Matrix.mul_one]
      _ = (D_inv.adjugate * D_inv) * D := by rw [Matrix.mul_assoc]
      _ = (D_inv.det • (1 : Matrix n n R)) * D := by rw [Matrix.adjugate_mul]
      _ = D_inv.det • D := by rw [Matrix.smul_mul, Matrix.one_mul]
  rw [Matrix.adjugate_mul_distrib, Matrix.adjugate_mul_distrib, hadj_Dinv]
  simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, sq, Matrix.mul_assoc]

end CommRing

end AnomalousE2Invariance
