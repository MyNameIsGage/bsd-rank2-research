module

public import AnomalousE2Invariance.Theorem41
public import AnomalousE2Invariance.KappaCriterion

/-!
# Concrete Non-Vacuity Witnesses (`p = 5`, `r = 2`, `ι = 1`)

Constructs explicit `AnomalousE2Data 5 2` instances with `ι = 1`, verifying that the
hypotheses of `AnomalousE2Data` are mutually consistent and demonstrating:

1. Sharpness of Theorem 4.1(2)–(3) (`v₅(R(e)) = -2`, `v₅(κ) = 0`), where `p² R(e) mod 5`
   is invariant across all `e ∈ ℤ_[5]`.
2. The boundary Hasse check at `p = 5, m = 10` (`m = 2p`, covering `433a1`, `446d1`, `563a1`,
   `5077a1`).
-/

@[expose] public section

namespace AnomalousE2Invariance.Examples

noncomputable section

open Matrix

/-- `5` is prime. -/
instance fact_prime_five : Fact (Nat.Prime 5) := ⟨by decide⟩

/-- The Hasse bound `(m - (p + 1))² ≤ 4p` at the boundary anomalous case `p = 5, m = 10`
forces any `5`-power divisor `5^ι ∣ 10` to satisfy `ι ∈ {0, 1}`. -/
theorem boundary_p5_m10_index {iota : ℕ} (hdvd : 5 ^ iota ∣ 10) : iota = 0 ∨ iota = 1 :=
  hasse_p_power_index_le_one (p := 5) (m := 10) (by decide) (by decide) (by decide) hdvd

/-- Explicit rank-2 anomalous model at `p = 5, ι = 1, L = 5, S = 1, w = (1, 0), G₁(0) = I₂`,
proving that `AnomalousE2Data 5 2` is non-vacuously inhabited and attains `v₅(κ) = 0`. -/
def modelRank2Anomalous : AnomalousE2Data 5 2 where
  hp5 := by decide
  iota := 1
  hiota := Or.inr rfl
  L := (5 : ℚ_[5])
  hL := ⟨1, by simp⟩
  zP := fun i => if i = 0 then (1 : ℚ_[5]) else 0
  G := fun e =>
    adaptedDiagInv 5 2 1 * (1 : Matrix (Fin 2) (Fin 2) ℚ_[5]) * adaptedDiagInv 5 2 1 -
      ((e : ℚ_[5]) / (12 * (5 : ℚ_[5]))) •
        Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0)
          (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0)
  hShift := fun e δ => by
    ext i j
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.vecMulVec_apply, smul_eq_mul,
      PadicInt.coe_add]
    ring
  S := 1
  hS_unit := by simp
  G1 := fun e =>
    let u12 : ℤ_[5]ˣ := (isUnit_twelve_padicInt (p := 5) (by decide)).unit
    1 - (e * (5 : ℤ_[5]) * ((u12⁻¹ : ℤ_[5]ˣ) : ℤ_[5])) •
      Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℤ_[5]) else 0)
        (fun i : Fin 2 => if i = 0 then (1 : ℤ_[5]) else 0)
  hG_adapted := fun e => by
    dsimp only
    have hS1 : ((1 : Matrix (Fin 2) (Fin 2) ℤ_[5]).map PadicInt.Coe.ringHom) = 1 := by
      ext i j
      by_cases hij : i = j <;> simp [Matrix.one_apply, hij]
    have hu12_spec : (((isUnit_twelve_padicInt (p := 5) (by decide)).unit : ℤ_[5]) : ℚ_[5]) = 12 := by
      rw [(isUnit_twelve_padicInt (p := 5) (by decide)).unit_spec]
      rfl
    have hu12_inv :
        (12 : ℚ_[5]) *
          ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5]) = 1 := by
      rw [← hu12_spec, ← PadicInt.coe_mul]
      exact congrArg (fun z : ℤ_[5] => (z : ℚ_[5]))
        (isUnit_twelve_padicInt (p := 5) (by decide)).unit.mul_inv
    have h5ne : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
    have h12ne : (12 : ℚ_[5]) ≠ 0 := by
      intro h0
      rw [h0, zero_mul] at hu12_inv
      exact zero_ne_one hu12_inv
    have hscalar :
        (5 : ℚ_[5])⁻¹ *
            ((e : ℚ_[5]) * (5 : ℚ_[5]) *
              ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5])) *
            (5 : ℚ_[5])⁻¹ =
          (e : ℚ_[5]) / (12 * (5 : ℚ_[5])) := by
      rw [eq_div_iff (mul_ne_zero h12ne h5ne)]
      calc
        (5 : ℚ_[5])⁻¹ *
            ((e : ℚ_[5]) * (5 : ℚ_[5]) *
              ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5])) *
            (5 : ℚ_[5])⁻¹ * (12 * (5 : ℚ_[5]))
            = (e : ℚ_[5]) * ((5 : ℚ_[5])⁻¹ * (5 : ℚ_[5])) * ((5 : ℚ_[5])⁻¹ * (5 : ℚ_[5])) *
                ((12 : ℚ_[5]) *
                  ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5])) := by
              ring
        _ = (e : ℚ_[5]) := by
              rw [inv_mul_cancel₀ h5ne, hu12_inv]
              ring
    have hcoe5 : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    have hmapG1 :
        (1 - (e * (5 : ℤ_[5]) *
            ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]))) •
          Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℤ_[5]) else 0)
            (fun i : Fin 2 => if i = 0 then (1 : ℤ_[5]) else 0)).map PadicInt.Coe.ringHom =
        (1 : Matrix (Fin 2) (Fin 2) ℚ_[5]) -
          ((e : ℚ_[5]) * (5 : ℚ_[5]) *
            ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5])) •
          Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0)
            (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0) := by
      ext i j
      fin_cases i <;> fin_cases j <;> simp [Matrix.vecMulVec_apply, hcoe5]
    have hDinv_v0 :
        adaptedDiagInv 5 2 1 *
            Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0)
              (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0) *
            adaptedDiagInv 5 2 1 =
          ((5 : ℚ_[5])⁻¹ * (5 : ℚ_[5])⁻¹) •
            Matrix.vecMulVec (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0)
              (fun i : Fin 2 => if i = 0 then (1 : ℚ_[5]) else 0) := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [adaptedDiagInv, Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.vecMulVec_apply]
    rw [hS1, Matrix.transpose_one, Matrix.one_mul, Matrix.mul_one, Matrix.mul_one,
      hmapG1, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, Matrix.mul_smul, Matrix.smul_mul,
      hDinv_v0, smul_smul]
    congr 1
    congr 1
    rw [← hscalar]
    ring
  zf := fun i => if i = 0 then (1 : ℚ_[5]) else 0
  hzP_adapted := by
    ext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct]
  w := fun i => if i = 0 then (1 : ℤ_[5]) else 0
  hLog_L1 := by
    ext i
    fin_cases i <;> simp [adaptedDiag, Matrix.mulVec, dotProduct]

/-- In `modelRank2Anomalous`, the `5^(-2)` leading digit of `R(e)` is `1 ∈ ZMod 5` for every
`e ∈ ℤ_[5]`, verifying Theorem 4.1's leading-digit invariance on a concrete instance. -/
theorem modelRank2Anomalous_leading_digit (e : ℤ_[5]) :
    PadicInt.toZMod (modelRank2Anomalous.scaledReg e) = 1 := by
  rw [modelRank2Anomalous.anomalous_leading_digit_invariant rfl 0 e]
  simp [AnomalousE2Data.scaledReg, modelRank2Anomalous]

/-- Concrete `AnomalousKappaData 5 2` witness on `modelRank2Anomalous` at `e* = 0`,
`c = 1 ∈ (ZMod 5)ˣ`, nonsplit (`hasLocalPTorsion := False`), verifying non-vacuity
of `AnomalousKappaData` and checking `v₅(κ) = 0`. -/
def modelRank2Kappa : AnomalousKappaData 5 2 where
  data := modelRank2Anomalous
  hiota := rfl
  eStar := 0
  hG1_symm := by
    simp [modelRank2Anomalous, Matrix.IsSymm]
  c := 1
  hFirstCol := by
    ext i
    fin_cases i <;> simp [modelRank2Anomalous, Matrix.mulVec, dotProduct]
  hasLocalPTorsion := False
  hSplit_iff := by
    simp [modelRank2Anomalous]

/-- In `modelRank2Kappa` (nonsplit, `v₅(R(0)) = -2`), `κ(0)` is a `5`-adic unit
(so `¬ (1 ≤ v₅(κ(0)))`), confirming sharpness of `anomalous_kappa_criterion`. -/
theorem modelRank2Kappa_not_dvd_five :
    ¬ (((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (modelRank2Kappa.data.kappa 0)) := by
  rw [modelRank2Kappa.anomalous_kappa_criterion 0]
  rintro (hR | hF)
  · rw [modelRank2Kappa.addValuation_reg_ge_neg_one_iff 0] at hR
    have h1 := modelRank2Anomalous_leading_digit 0
    change PadicInt.toZMod (modelRank2Anomalous.scaledReg 0) = 0 at hR
    rw [h1] at hR
    exact absurd hR (by decide)
  · exact hF

end

end AnomalousE2Invariance.Examples
