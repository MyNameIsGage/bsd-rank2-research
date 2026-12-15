module

public import AnomalousE2Invariance.Theorem41
public import AnomalousE2Invariance.KappaCriterion
public import AnomalousE2Invariance.FirstColumnLemma

/-!
# Concrete Non-Vacuity Witnesses (`p = 5`, `r = 2`, `ι = 1`)

Constructs explicit `AnomalousE2Data 5 2`, `AnomalousKappaData 5 2`, `LocalProPGroup 5`,
and self-contained `FirstColumnInputs 5 2` instances with `ι = 1`, verifying that the
hypotheses are mutually consistent across all four branches of Theorem C:

1. Sharpness of Theorem 4.1(2)–(3) (`v₅(R(e)) = -2`, `v₅(κ) = 0`), where `p² R(e) mod 5`
   is invariant across all `e ∈ ℤ_[5]`.
2. The boundary Hasse check at `p = 5, m = 10` (`m = 2p`, covering `433a1`, `446d1`, `563a1`,
   `5077a1`).
3. Concrete `LocalProPGroup 5` realizations: `nonsplitProP5` (`G = ℤ_[5]`, no `5`-torsion)
   and `splitProP5` (`G = ZMod 5 × ℤ_[5]`, explicit nonzero `5`-torsion point `(1, 0)`).
4. Four self-contained `FirstColumnInputs 5 2` witnesses (no assumed `hFirstCol` or
   `hSplit_iff`) covering all four Theorem C regimes:
   * Neither (`v₅(R) = -2`, nonsplit, `v₅(κ) = 0`),
   * Pure regulator (`v₅(R) = -1`, nonsplit, exact `v₅(κ) = 1`),
   * Pure local torsion (`v₅(R) = -2`, split, `v₅(κ) ≥ 1`),
   * Both mechanisms (`v₅(R) = -1`, split, `v₅(κ) ≥ 2`).
5. Concrete characteristic-`5` Miller-product log-derivative lift check.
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

/-! ## Concrete `LocalProPGroup 5` Realizations -/

/-- The formal subgroup `E₁ = 5 ℤ_[5] ≤ ℤ_[5]`. -/
def fiveZpSubgroup : AddSubgroup ℤ_[5] :=
  (Ideal.span {(5 : ℤ_[5])}).toAddSubgroup

/-- Additive equivalence `ℤ_[5] ≃+ (5 ℤ_[5])` given by multiplication by `5`. -/
def mulFiveEquiv : ℤ_[5] ≃+ fiveZpSubgroup :=
  AddEquiv.ofBijective
    ({ toFun := fun a => ⟨(5 : ℤ_[5]) * a, Ideal.mem_span_singleton.mpr ⟨a, rfl⟩⟩
       map_zero' := Subtype.ext (mul_zero _)
       map_add' := fun a b => Subtype.ext (mul_add _ _ _) } : ℤ_[5] →+ fiveZpSubgroup)
    ⟨fun a b h => by
       have hval : (5 : ℤ_[5]) * a = (5 : ℤ_[5]) * b := congrArg Subtype.val h
       exact mul_left_cancel₀ (padicInt_p_ne_zero (p := 5)) hval,
     fun ⟨x, hx⟩ => by
       obtain ⟨a, ha⟩ := Ideal.mem_span_singleton.mp hx
       exact ⟨a, Subtype.ext ha.symm⟩⟩

/-- Nonsplit local pro-`5` group `𝒫 = ℤ_[5]`, formal subgroup `E₁ = 5 ℤ_[5]`, pivot `U = 1`. -/
def nonsplitProP5 : LocalProPGroup 5 where
  G := ℤ_[5]
  E1 := fiveZpSubgroup
  logDivP := mulFiveEquiv.symm
  U := (1 : ℤ_[5])
  hU_not_mem := by
    intro hmem
    obtain ⟨a, ha⟩ := Ideal.mem_span_singleton.mp hmem
    have hmod := congrArg (PadicInt.toZMod (p := 5)) ha
    have h5 : PadicInt.toZMod (5 : ℤ_[5]) = 0 := by
      change PadicInt.toZMod ((5 : ℕ) : ℤ_[5]) = 0
      rw [map_natCast, ZMod.natCast_self]
    rw [map_one, map_mul, h5, zero_mul] at hmod
    exact absurd hmod (by decide)
  hpU_mem := Ideal.mem_span_singleton.mpr ⟨1, by simp [nsmul_eq_mul]⟩
  hcyclic := fun g => by
    refine ⟨((PadicInt.toZMod g).val : ℤ), ?_⟩
    have hker : g - (((PadicInt.toZMod g).val : ℤ) • (1 : ℤ_[5])) ∈
        RingHom.ker (PadicInt.toZMod (p := 5)) := by
      change PadicInt.toZMod (g - (((PadicInt.toZMod g).val : ℤ) • (1 : ℤ_[5]))) = 0
      rw [map_sub, zsmul_eq_mul, mul_one, map_intCast, Int.cast_natCast, ZMod.natCast_zmod_val,
        sub_self]
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p] at hker
    exact hker

lemma nonsplitProP5_logDivP_pU :
    nonsplitProP5.logDivP ⟨5 • nonsplitProP5.U, nonsplitProP5.hpU_mem⟩ = 1 := by
  have heq :
      (⟨5 • nonsplitProP5.U, nonsplitProP5.hpU_mem⟩ : fiveZpSubgroup) = mulFiveEquiv 1 := by
    apply Subtype.ext
    have h5 : (5 : ℕ) • (1 : ℤ_[5]) = (5 : ℤ_[5]) * 1 := by simp [nsmul_eq_mul]
    exact h5
  exact (congrArg mulFiveEquiv.symm heq).trans (mulFiveEquiv.symm_apply_apply 1)

/-- `nonsplitProP5` has no nonzero `5`-torsion. -/
theorem nonsplitProP5_no_torsion : ¬ HasLocalPTorsion nonsplitProP5.G 5 := by
  rw [nonsplitProP5.hasLocalPTorsion_iff_toZMod_logDivP_eq_zero, nonsplitProP5_logDivP_pU, map_one]
  decide

/-- The formal subgroup `{0} × ℤ_[5] ≤ ZMod 5 × ℤ_[5]`. -/
def splitFormalSubgroup5 : AddSubgroup (ZMod 5 × ℤ_[5]) where
  carrier := {x | x.1 = 0}
  zero_mem' := rfl
  add_mem' := fun hx hy => by change _ + _ = 0; rw [hx, hy, add_zero]
  neg_mem' := fun hx => by change -_ = 0; rw [hx, neg_zero]

/-- Split local pro-`5` group `𝒫 = ZMod 5 × ℤ_[5]`, formal subgroup `E₁ = {0} × ℤ_[5]`,
pivot `U = (1, 0)`. -/
def splitProP5 : LocalProPGroup 5 where
  G := ZMod 5 × ℤ_[5]
  E1 := splitFormalSubgroup5
  logDivP :=
    { toFun := fun x => x.1.2
      invFun := fun a => ⟨(0, a), rfl⟩
      left_inv := fun x => by
        rcases x with ⟨⟨x1, x2⟩, hx⟩
        apply Subtype.ext
        exact Prod.ext hx.symm rfl
      right_inv := fun _ => rfl
      map_add' := fun _ _ => rfl }
  U := ((1 : ZMod 5), (0 : ℤ_[5]))
  hU_not_mem := by
    intro hmem
    change (1 : ZMod 5) = 0 at hmem
    exact absurd hmem (by decide)
  hpU_mem := by
    change (5 • (1 : ZMod 5)) = 0
    decide
  hcyclic := fun g => by
    refine ⟨(g.1.val : ℤ), ?_⟩
    change g.1 - (g.1.val : ℤ) • (1 : ZMod 5) = 0
    rw [zsmul_eq_mul, mul_one, Int.cast_natCast, ZMod.natCast_zmod_val, sub_self]

lemma splitProP5_logDivP_pU :
    splitProP5.logDivP ⟨5 • splitProP5.U, splitProP5.hpU_mem⟩ = 0 := by
  change (5 • (0 : ℤ_[5])) = 0
  simp

/-- `splitProP5` has an explicit nonzero `5`-torsion point `T = (1, 0)`. -/
theorem splitProP5_has_torsion : HasLocalPTorsion splitProP5.G 5 := by
  rw [splitProP5.hasLocalPTorsion_iff_toZMod_logDivP_eq_zero, splitProP5_logDivP_pU, map_zero]

/-! ## Unified Constructor for Self-Contained `FirstColumnInputs 5 2` Witnesses -/

/-- General rank-2 anomalous model at `p = 5, ι = 1, L = 5, S = 1` with arbitrary `G₁(0) = G0`
and integral adapted log vector `w : Fin 2 → ℤ_[5]`. -/
def mkAnomalousData5 (G0 : Matrix (Fin 2) (Fin 2) ℤ_[5]) (w : Fin 2 → ℤ_[5]) :
    AnomalousE2Data 5 2 where
  hp5 := by decide
  iota := 1
  hiota := Or.inr rfl
  L := (5 : ℚ_[5])
  hL := ⟨1, by simp⟩
  zP := fun i => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5])
  G := fun e =>
    adaptedDiagInv 5 2 1 * (G0.map PadicInt.Coe.ringHom) * adaptedDiagInv 5 2 1 -
      ((e : ℚ_[5]) / (12 * (5 : ℚ_[5]))) •
        Matrix.vecMulVec
          (fun i : Fin 2 => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5]))
          (fun i : Fin 2 => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5]))
  hShift := fun e δ => by
    ext i j
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.vecMulVec_apply, smul_eq_mul,
      PadicInt.coe_add]
    ring
  S := 1
  hS_unit := by simp
  G1 := fun e =>
    let u12 : ℤ_[5]ˣ := (isUnit_twelve_padicInt (p := 5) (by decide)).unit
    G0 - (e * (5 : ℤ_[5]) * ((u12⁻¹ : ℤ_[5]ˣ) : ℤ_[5])) • Matrix.vecMulVec w w
  hG_adapted := fun e => by
    dsimp only
    have hS1 : ((1 : Matrix (Fin 2) (Fin 2) ℤ_[5]).map PadicInt.Coe.ringHom) = 1 := by
      ext i j
      by_cases hij : i = j <;> simp [Matrix.one_apply, hij]
    have hu12_spec :
        (((isUnit_twelve_padicInt (p := 5) (by decide)).unit : ℤ_[5]) : ℚ_[5]) = 12 := by
      rw [(isUnit_twelve_padicInt (p := 5) (by decide)).unit_spec]
      rfl
    have hu12_inv :
        (12 : ℚ_[5]) *
          ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5]) =
          1 := by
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
                  ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) :
                    ℚ_[5])) := by
              ring
        _ = (e : ℚ_[5]) := by
              rw [inv_mul_cancel₀ h5ne, hu12_inv]
              ring
    have hcoe5 : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    have hmapG1 :
        (G0 - (e * (5 : ℤ_[5]) *
            (((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5])) •
          Matrix.vecMulVec w w).map PadicInt.Coe.ringHom =
        G0.map PadicInt.Coe.ringHom -
          ((e : ℚ_[5]) * (5 : ℚ_[5]) *
            ((((isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹ : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5])) •
          Matrix.vecMulVec (fun i : Fin 2 => (w i : ℚ_[5])) (fun i : Fin 2 => (w i : ℚ_[5])) := by
      ext i j
      fin_cases i <;> fin_cases j <;> simp [Matrix.vecMulVec_apply, hcoe5]
    have hDinv_w :
        adaptedDiagInv 5 2 1 *
            Matrix.vecMulVec (fun i : Fin 2 => (w i : ℚ_[5])) (fun i : Fin 2 => (w i : ℚ_[5])) *
            adaptedDiagInv 5 2 1 =
          ((5 : ℚ_[5])⁻¹ * (5 : ℚ_[5])⁻¹) •
            Matrix.vecMulVec
              (fun i : Fin 2 => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5]))
              (fun i : Fin 2 => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5])) := by
      ext i j
      fin_cases i <;> fin_cases j <;>
        simp [adaptedDiagInv, Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.vecMulVec_apply]
      all_goals field_simp [h5ne]
    rw [hS1, Matrix.transpose_one, Matrix.one_mul, Matrix.mul_one,
      hmapG1, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul,
      hDinv_w, smul_smul]
    congr 1
    congr 1
    rw [← hscalar]
    ring
  zf := fun i => if i = 0 then (w 0 : ℚ_[5]) else (5 : ℚ_[5]) * (w 1 : ℚ_[5])
  hzP_adapted := by
    ext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct]
  w := w
  hLog_L1 := by
    ext i
    fin_cases i <;> simp [adaptedDiag, Matrix.mulVec, dotProduct]

/-- Helper constructing a self-contained `FirstColumnInputs 5 2` witness at `e* = 0, M = 1,
h₀ = 1, h₁ = -1` whenever `G0` is symmetric, `G0_{i,0} = w_i + 5 * k_i`, and `w 0 = logDivP (5•U)`. -/
def mkFirstColumnInputs5 (G0 : Matrix (Fin 2) (Fin 2) ℤ_[5]) (hG0_symm : G0.IsSymm)
    (w k : Fin 2 → ℤ_[5]) (hcol : ∀ i : Fin 2, G0 i 0 = w i + (5 : ℤ_[5]) * k i)
    (loc : LocalProPGroup 5)
    (hlog : w 0 = loc.logDivP ⟨5 • loc.U, loc.hpU_mem⟩) :
    FirstColumnInputs 5 2 where
  data := mkAnomalousData5 G0 w
  hiota := rfl
  eStar := 0
  hG1_symm := by simpa [mkAnomalousData5] using hG0_symm
  M := 1
  loc := loc
  hlog_U := by simpa [mkAnomalousData5] using hlog
  h0 := 1
  h1 := -1
  tParam := fun i => (5 : ℤ_[5]) * w i
  ht_log := fun i => ⟨0, by simp [mkAnomalousData5]⟩
  logDenom := fun _ => 0
  hlogDenom := fun _ => ⟨0, by simp⟩
  logSeriesQuot := fun i =>
    (10 : ℚ_[5]) * (w i : ℚ_[5]) + (5 : ℚ_[5]) ^ 2 * ((2 * k i : ℤ_[5]) : ℚ_[5])
  hlogSeriesQuot := fun i => ⟨2 * k i, by
    have hcoe5 : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    have hm1 : (((-1 : ℤ_[5]ˣ) : ℤ_[5]) : ℚ_[5]) = -1 := by
      simp [Units.val_neg]
    simp only [PadicInt.coe_mul, hcoe5, hm1, inv_one, Units.val_one, PadicInt.coe_one]
    ring⟩
  hPolarize := fun i => by
    have h5ne : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
    have h2coe : ((2 : ℤ_[5]) : ℚ_[5]) = 2 := rfl
    have h5coe : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    have hi : G0 i 0 = w i + (5 : ℤ_[5]) * k i := hcol i
    change 2 * (1 : ℚ_[5]) ^ 2 * ((G0 - (0 * (5 : ℤ_[5]) * _) • Matrix.vecMulVec w w) i 0 : ℚ_[5]) =
      ((5 : ℚ_[5]) / (5 : ℚ_[5])) * 0 +
        (1 / (5 : ℚ_[5])) *
          ((10 : ℚ_[5]) * (w i : ℚ_[5]) + (5 : ℚ_[5]) ^ 2 * ((2 * k i : ℤ_[5]) : ℚ_[5]))
    simp only [zero_mul, zero_smul, sub_zero, hi, PadicInt.coe_add, PadicInt.coe_mul, h2coe, h5coe]
    field_simp [h5ne]
    ring

/-! ## All Four Branches of Theorem C (Self-Contained, No Assumed `hFirstCol`/`hSplit_iff`) -/

/-- Helper: `v₅((5 : ℚ_[5])⁻¹) = -1` in `WithTop ℤ`. -/
private lemma addValuation_inv_five :
    Padic.addValuation ((5 : ℚ_[5])⁻¹) = ((-1 : ℤ) : WithTop ℤ) := by
  have h5ne : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
  have hge : ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation ((5 : ℚ_[5])⁻¹) := by
    rw [← inPowZp_iff_addValuation_ge]
    exact ⟨1, by simp⟩
  apply le_antisymm _ hge
  by_contra hlt
  rw [not_le] at hlt
  have h0_le : ((0 : ℤ) : WithTop ℤ) ≤ Padic.addValuation ((5 : ℚ_[5])⁻¹) := by
    rw [Padic.addValuation.apply (inv_ne_zero h5ne)] at hlt ⊢
    rw [WithTop.coe_lt_coe] at hlt
    rw [WithTop.coe_le_coe]
    omega
  obtain ⟨a, ha⟩ := (inPowZp_iff_addValuation_ge (0 : ℤ) ((5 : ℚ_[5])⁻¹)).mpr h0_le
  rw [zpow_zero, one_mul] at ha
  have hmul : (1 : ℚ_[5]) = ((5 : ℤ_[5]) * a : ℤ_[5]) := by
    have h5coe : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    rw [PadicInt.coe_mul, h5coe, ← ha, mul_inv_cancel₀ h5ne]
  have hzp : (1 : ℤ_[5]) = (5 : ℤ_[5]) * a := PadicInt.coe_inj.mp hmul
  have hmod := congrArg (PadicInt.toZMod (p := 5)) hzp
  have h5 : PadicInt.toZMod (5 : ℤ_[5]) = 0 := by
    change PadicInt.toZMod ((5 : ℕ) : ℤ_[5]) = 0
    rw [map_natCast, ZMod.natCast_self]
  rw [map_one, map_mul, h5, zero_mul] at hmod
  exact absurd hmod (by decide)

private lemma mkAnomalousData5_scaledReg_zero (G0 : Matrix (Fin 2) (Fin 2) ℤ_[5])
    (w : Fin 2 → ℤ_[5]) :
    (mkAnomalousData5 G0 w).scaledReg 0 = G0.det := by
  unfold AnomalousE2Data.scaledReg mkAnomalousData5
  simp only [Matrix.det_one, one_pow, one_mul, zero_mul, zero_smul, sub_zero]

/-- Branch 1 (Neither): nonsplit, `v₅(R(0)) = -2`, hence `v₅(κ(0)) = 0`. -/
def branch1Neither : FirstColumnInputs 5 2 :=
  mkFirstColumnInputs5 !![1, 0; 0, 1] (by ext i j; fin_cases i <;> fin_cases j <;> rfl)
    ![1, 0] ![0, 0] (by intro i; fin_cases i <;> simp) nonsplitProP5 nonsplitProP5_logDivP_pU.symm

theorem branch1Neither_kappa_unit :
    ¬ (((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch1Neither.data.kappa 0)) := by
  rw [branch1Neither.anomalous_kappa_criterion 0]
  rintro (hR | htor)
  · have hiff := branch1Neither.toAnomalousKappaData.addValuation_reg_ge_neg_one_iff 0
    change (((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch1Neither.data.R 0)) ↔
      PadicInt.toZMod (branch1Neither.data.scaledReg 0) = 0 at hiff
    rw [hiff] at hR
    have hdet : PadicInt.toZMod (branch1Neither.data.scaledReg 0) = 1 := by
      have hsc := mkAnomalousData5_scaledReg_zero !![1, 0; 0, 1] ![1, 0]
      change PadicInt.toZMod ((mkAnomalousData5 !![1, 0; 0, 1] ![1, 0]).scaledReg 0) = 1
      rw [hsc, Matrix.det_fin_two]
      simp
    rw [hdet] at hR
    exact absurd hR (by decide)
  · exact nonsplitProP5_no_torsion htor

/-- Branch 2 (Pure regulator): nonsplit, `v₅(R(0)) = -1`, hence exact `v₅(κ(0)) = 1`. -/
def branch2PureReg : FirstColumnInputs 5 2 :=
  mkFirstColumnInputs5 !![1, 0; 0, 5] (by ext i j; fin_cases i <;> fin_cases j <;> rfl)
    ![1, 0] ![0, 0] (by intro i; fin_cases i <;> simp) nonsplitProP5 nonsplitProP5_logDivP_pU.symm

theorem branch2PureReg_kappa_val_one :
    Padic.addValuation (branch2PureReg.data.kappa 0) = ((1 : ℤ) : WithTop ℤ) := by
  apply branch2PureReg.nonsplit_val_neg_one_imp_kappa_val_one 0 nonsplitProP5_no_torsion
  have h5ne : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
  have hsc : (5 : ℚ_[5]) ^ 2 * branch2PureReg.data.R 0 =
      ((branch2PureReg.data.scaledReg 0 : ℤ_[5]) : ℚ_[5]) := by
    simpa [branch2PureReg, mkFirstColumnInputs5, mkAnomalousData5] using
      branch2PureReg.data.pow_mul_reg_eq_scaledReg 0
  have hscaled : branch2PureReg.data.scaledReg 0 = (5 : ℤ_[5]) := by
    have h := mkAnomalousData5_scaledReg_zero !![1, 0; 0, 5] ![1, 0]
    change (mkAnomalousData5 !![1, 0; 0, 5] ![1, 0]).scaledReg 0 = 5
    rw [h, Matrix.det_fin_two]
    simp
  have hR : branch2PureReg.data.R 0 = (5 : ℚ_[5])⁻¹ := by
    have h5coe : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    rw [hscaled, h5coe] at hsc
    apply mul_left_cancel₀ (pow_ne_zero 2 h5ne)
    rw [hsc]
    field_simp [h5ne]
  rw [hR]
  exact addValuation_inv_five

/-- Branch 3 (Pure local torsion): split (`E(ℚ₅)[5] ≠ 0`), `v₅(R(0)) = -2`, hence `v₅(κ(0)) ≥ 1`
and `¬ (-1 ≤ v₅(R(0)))`. -/
def branch3PureTorsion : FirstColumnInputs 5 2 :=
  mkFirstColumnInputs5 !![0, 1; 1, 0] (by ext i j; fin_cases i <;> fin_cases j <;> rfl)
    ![0, 1] ![0, 0] (by intro i; fin_cases i <;> simp) splitProP5 splitProP5_logDivP_pU.symm

theorem branch3PureTorsion_kappa_ge_one_and_reg_neg_two :
    ((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch3PureTorsion.data.kappa 0) ∧
      ¬ (((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch3PureTorsion.data.R 0)) := by
  constructor
  · exact (branch3PureTorsion.anomalous_kappa_criterion 0).mpr (Or.inr splitProP5_has_torsion)
  · have hiff := branch3PureTorsion.toAnomalousKappaData.addValuation_reg_ge_neg_one_iff 0
    change (((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch3PureTorsion.data.R 0)) ↔
      PadicInt.toZMod (branch3PureTorsion.data.scaledReg 0) = 0 at hiff
    rw [hiff]
    have hdet : PadicInt.toZMod (branch3PureTorsion.data.scaledReg 0) = (-1 : ZMod 5) := by
      have h := mkAnomalousData5_scaledReg_zero !![0, 1; 1, 0] ![0, 1]
      change PadicInt.toZMod ((mkAnomalousData5 !![0, 1; 1, 0] ![0, 1]).scaledReg 0) = -1
      rw [h, Matrix.det_fin_two]
      simp
    rw [hdet]
    decide

/-- Branch 4 (Both mechanisms): split (`E(ℚ₅)[5] ≠ 0`) AND `v₅(R(0)) = -1`,
hence `v₅(κ(0)) ≥ 2`. -/
def branch4Both : FirstColumnInputs 5 2 :=
  mkFirstColumnInputs5 !![5, 0; 0, 1] (by ext i j; fin_cases i <;> fin_cases j <;> rfl)
    ![0, 0] ![1, 0] (by intro i; fin_cases i <;> simp) splitProP5 splitProP5_logDivP_pU.symm

theorem branch4Both_kappa_val_ge_two :
    ((2 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch4Both.data.kappa 0) := by
  apply branch4Both.both_mechanisms_imp_kappa_val_ge_two 0 _ splitProP5_has_torsion
  have hiff := branch4Both.toAnomalousKappaData.addValuation_reg_ge_neg_one_iff 0
  change (((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (branch4Both.data.R 0)) ↔
    PadicInt.toZMod (branch4Both.data.scaledReg 0) = 0 at hiff
  rw [hiff]
  have hdet : branch4Both.data.scaledReg 0 = (5 : ℤ_[5]) := by
    have h := mkAnomalousData5_scaledReg_zero !![5, 0; 0, 1] ![0, 0]
    change (mkAnomalousData5 !![5, 0; 0, 1] ![0, 0]).scaledReg 0 = 5
    rw [h, Matrix.det_fin_two]
    simp
  rw [hdet]
  change PadicInt.toZMod ((5 : ℕ) : ℤ_[5]) = 0
  rw [map_natCast, ZMod.natCast_self]

/-- Concrete Miller-product nonvanishing check at `p = 5`:
for `h = (1 + 2 X) * (1 + X)^5 ∈ ℤ_[5][[X]]`, reducing modulo `5` matches a normalized
Miller product with `(∑ s_k) - a₁ = 2 ≠ 0` in `ZMod 5`, so
`isUnit_coeff_zero_one_of_miller_reduction` proves both `coeff 0 h` and `coeff 1 h` are units
in `ℤ_[5]`. -/
theorem miller_reduction_example_p5 :
    let h : PowerSeries ℤ_[5] :=
      (1 + PowerSeries.C (2 : ℤ_[5]) * PowerSeries.X) * (1 + PowerSeries.X) ^ 5
    IsUnit (PowerSeries.coeff 0 h) ∧ IsUnit (PowerSeries.coeff 1 h) := by
  intro h
  refine isUnit_coeff_zero_one_of_miller_reduction (p := 5)
    h (1 + PowerSeries.X) (by simp)
    ({0} : Finset (Fin 1)) (fun _ => (2 : ZMod 5)) (fun _ => 0) (0 : ZMod 5) 0 (by decide) ?_
  dsimp [h]
  have h2 : PadicInt.toZMod (2 : ℤ_[5]) = (2 : ZMod 5) := by
    change PadicInt.toZMod ((2 : ℕ) : ℤ_[5]) = (2 : ZMod 5)
    rw [map_natCast]
    rfl
  simp [map_mul, map_add, map_pow, PowerSeries.map_C, PowerSeries.map_X, h2]

end

end AnomalousE2Invariance.Examples
