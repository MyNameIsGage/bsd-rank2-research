import AnomalousE2Invariance

/-!
# Claude cross-audit: branch-coverage witnesses for `AnomalousKappaData` (Season 2 Exp 4)

The package's only `AnomalousKappaData` witness (`modelRank2Kappa`) sits in the corner where
both sides of `anomalous_kappa_criterion` are false (nonsplit, `v₅(R) = -2`, unit `κ`).
This file checks that the hypotheses of the *other* branches are also inhabited, so that
`nonsplit_val_neg_one_imp_kappa_val_one` and `both_mechanisms_imp_kappa_val_ge_two` are not
vacuous, and that the split mechanism alone fires the criterion.

All instances are rank 2 at `p = 5`, `ι = 1`, `S = 1`, `e* = 0`, `c = 1`, built from one generic
constructor `mk5 A w₀ w₁` with `L = 5 · 12⁻¹` (so `12 L = 5` and `G₁(e) = A - 5e · w wᵀ`).
These are abstract linear-algebra models of the bundled hypotheses, not data of a real curve.

Compile from `formal/lean4/anomalous_e2_invariance/` with
`lake env lean -DwarningAsError=true <path to this file>`.
-/

namespace ClaudeAudit

open Matrix AnomalousE2Invariance

noncomputable section

instance fact_prime_five : Fact (Nat.Prime 5) := ⟨by decide⟩

/-- `12⁻¹` as a unit of `ℤ_[5]`. -/
def u12inv : ℤ_[5]ˣ := (isUnit_twelve_padicInt (p := 5) (by decide)).unit⁻¹

lemma twelve_mul_u12inv : (12 : ℚ_[5]) * ((u12inv : ℤ_[5]) : ℚ_[5]) = 1 := by
  have hspec : (((isUnit_twelve_padicInt (p := 5) (by decide)).unit : ℤ_[5]) : ℚ_[5]) = 12 := by
    rw [(isUnit_twelve_padicInt (p := 5) (by decide)).unit_spec]; rfl
  rw [← hspec, ← PadicInt.coe_mul]
  exact congrArg (fun z : ℤ_[5] => (z : ℚ_[5]))
    (isUnit_twelve_padicInt (p := 5) (by decide)).unit.mul_inv

/-- Generic rank-2, `p = 5`, `ι = 1`, `S = 1` model with integral Gram `A` at `e = 0` and
`w = (w₀, w₁)`; `z_f = (w₀, 5 w₁)` so that `D z_f = 5 w`. -/
def mk5 (A : Matrix (Fin 2) (Fin 2) ℤ_[5]) (w0 w1 : ℤ_[5]) : AnomalousE2Data 5 2 where
  hp5 := by decide
  iota := 1
  hiota := Or.inr rfl
  L := 5 * ((u12inv : ℤ_[5]) : ℚ_[5])
  hL := ⟨u12inv, rfl⟩
  zP := fun i => if i = 0 then (w0 : ℚ_[5]) else 5 * (w1 : ℚ_[5])
  G := fun e =>
    adaptedDiagInv 5 2 1 *
      (A - (5 * e) • Matrix.vecMulVec (fun i => if i = 0 then w0 else w1)
        (fun i => if i = 0 then w0 else w1)).map PadicInt.Coe.ringHom *
      adaptedDiagInv 5 2 1
  hShift := fun e δ => by
    have h12 := twelve_mul_u12inv
    have hden : (12 : ℚ_[5]) * (5 * ((u12inv : ℤ_[5]) : ℚ_[5])) = 5 := by
      linear_combination 5 * h12
    have h5 : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
    have hc5 : ((5 : ℤ_[5]) : ℚ_[5]) = 5 := rfl
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, adaptedDiagInv, Matrix.vecMulVec_apply,
        Matrix.diagonal_apply] <;>
      rw [hden, hc5] <;> field_simp <;> ring
  S := 1
  hS_unit := by simp
  G1 := fun e => A - (5 * e) • Matrix.vecMulVec (fun i => if i = 0 then w0 else w1)
    (fun i => if i = 0 then w0 else w1)
  hG_adapted := fun e => by
    have hS1 : ((1 : Matrix (Fin 2) (Fin 2) ℤ_[5]).map PadicInt.Coe.ringHom) = 1 := by
      ext i j
      by_cases hij : i = j <;> simp [Matrix.one_apply, hij]
    dsimp only
    rw [hS1, Matrix.transpose_one, Matrix.one_mul, Matrix.mul_one]
  zf := fun i => if i = 0 then (w0 : ℚ_[5]) else 5 * (w1 : ℚ_[5])
  hzP_adapted := by
    ext i
    fin_cases i <;> simp [Matrix.mulVec, dotProduct, Matrix.one_apply, Fin.sum_univ_two]
  w := fun i => if i = 0 then w0 else w1
  hLog_L1 := by
    ext i
    fin_cases i <;> simp [adaptedDiag, Matrix.mulVec, dotProduct, Fin.sum_univ_two]

lemma mk5_G1_zero (A : Matrix (Fin 2) (Fin 2) ℤ_[5]) (w0 w1 : ℤ_[5]) :
    (mk5 A w0 w1).G1 0 = A := by
  simp [mk5]

lemma mk5_scaledReg_zero (A : Matrix (Fin 2) (Fin 2) ℤ_[5]) (w0 w1 : ℤ_[5]) :
    (mk5 A w0 w1).scaledReg 0 = A.det := by
  simp [AnomalousE2Data.scaledReg, mk5]

lemma toZMod_five : PadicInt.toZMod (5 : ℤ_[5]) = 0 := by
  have h : ((5 : ℕ) : ℤ_[5]) = 5 := by norm_num
  rw [← h, map_natCast]; decide

/-! ### Branch 1: nonsplit, `v₅(R) = -1` (hypotheses of `nonsplit_val_neg_one_imp_kappa_val_one`) -/

/-- `A = diag(1, 5)`, `w = (1, 0)`: nonsplit (`w₀` a unit), `det A = 5`, so `v₅(R) = -1`. -/
def kNonsplitVm1 : AnomalousKappaData 5 2 where
  data := mk5 !![1, 0; 0, 5] 1 0
  hiota := rfl
  eStar := 0
  hG1_symm := by
    rw [mk5_G1_zero]; ext i j; fin_cases i <;> fin_cases j <;> rfl
  c := 1
  hFirstCol := by
    rw [mk5_G1_zero]; ext i
    fin_cases i <;> simp [mk5, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  hasLocalPTorsion := False
  hSplit_iff := by simp [mk5]

theorem kNonsplitVm1_reg_val :
    Padic.addValuation (kNonsplitVm1.data.R 0) = ((-1 : ℤ) : WithTop ℤ) := by
  have h := kNonsplitVm1.data.pow_mul_reg_eq_scaledReg 0
  have hd : (kNonsplitVm1.data.scaledReg 0 : ℚ_[5]) = 5 := by
    change ((mk5 !![1, 0; 0, 5] 1 0).scaledReg 0 : ℚ_[5]) = 5
    rw [mk5_scaledReg_zero, Matrix.det_fin_two_of]; norm_num; rfl
  have hi : kNonsplitVm1.data.iota = 1 := rfl
  rw [hd, hi] at h
  have h5 : (5 : ℚ_[5]) ≠ 0 := padic_p_ne_zero (p := 5)
  have h' : (25 : ℚ_[5]) * kNonsplitVm1.data.R 0 = 5 := by
    push_cast at h; linear_combination h
  have h1 : kNonsplitVm1.data.R 0 * 5 = 1 :=
    mul_left_cancel₀ h5 (by linear_combination h')
  have hR : kNonsplitVm1.data.R 0 = (5 : ℚ_[5])⁻¹ := eq_inv_of_mul_eq_one_left h1
  rw [hR, Padic.addValuation.apply (inv_ne_zero h5), Padic.valuation_inv]
  have hv : (5 : ℚ_[5]).valuation = 1 := by
    have := Padic.valuation_p (p := 5); exact_mod_cast this
  rw [hv]

/-- The hypotheses of `nonsplit_val_neg_one_imp_kappa_val_one` are inhabited; it yields
`v₅(κ) = 1` (direct check: `κ = wᵀ adj(A) w = adj(A)₀₀ = 5`). -/
theorem kNonsplitVm1_kappa_val_one :
    Padic.addValuation (kNonsplitVm1.data.kappa 0) = ((1 : ℤ) : WithTop ℤ) :=
  kNonsplitVm1.nonsplit_val_neg_one_imp_kappa_val_one 0 (fun h => h) kNonsplitVm1_reg_val

/-! ### Branch 2: split only (`v₅(R) = -2`, `w₀ ≡ 0`) -/

/-- `A = [[0,1],[1,0]]`, `w = (5, 1)`: split (`w₀ ≡ 0`), `det A = -1`, so `v₅(R) = -2`. -/
def kSplitOnly : AnomalousKappaData 5 2 where
  data := mk5 !![0, 1; 1, 0] 5 1
  hiota := rfl
  eStar := 0
  hG1_symm := by
    rw [mk5_G1_zero]; ext i j; fin_cases i <;> fin_cases j <;> rfl
  c := 1
  hFirstCol := by
    rw [mk5_G1_zero]; ext i
    fin_cases i <;> simp [mk5, Matrix.mulVec, dotProduct, Fin.sum_univ_two, toZMod_five]
  hasLocalPTorsion := True
  hSplit_iff := by simp [mk5, toZMod_five]

theorem kSplitOnly_reg_not_ge :
    ¬ (((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (kSplitOnly.data.R 0)) := by
  rw [kSplitOnly.addValuation_reg_ge_neg_one_iff 0]
  change PadicInt.toZMod ((mk5 !![0, 1; 1, 0] 5 1).scaledReg 0) ≠ 0
  rw [mk5_scaledReg_zero, Matrix.det_fin_two_of]
  simp

/-- The split mechanism alone fires the criterion: `v₅(κ) ≥ 1` although `v₅(R) = -2`
(direct check: `κ = -2 w₀ w₁ = -10`). -/
theorem kSplitOnly_kappa_ge_one :
    ((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (kSplitOnly.data.kappa 0) :=
  (kSplitOnly.anomalous_kappa_criterion 0).mpr (Or.inr trivial)

/-! ### Branch 3: both mechanisms (hypotheses of `both_mechanisms_imp_kappa_val_ge_two`) -/

/-- `A = diag(5, 1)`, `w = (5, 5)`: split and `det A = 5`, so `v₅(R) = -1`. -/
def kBoth : AnomalousKappaData 5 2 where
  data := mk5 !![5, 0; 0, 1] 5 5
  hiota := rfl
  eStar := 0
  hG1_symm := by
    rw [mk5_G1_zero]; ext i j; fin_cases i <;> fin_cases j <;> rfl
  c := 1
  hFirstCol := by
    rw [mk5_G1_zero]; ext i
    fin_cases i <;> simp [mk5, Matrix.mulVec, dotProduct, Fin.sum_univ_two, toZMod_five]
  hasLocalPTorsion := True
  hSplit_iff := by simp [mk5, toZMod_five]

theorem kBoth_reg_ge :
    ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (kBoth.data.R 0) := by
  rw [kBoth.addValuation_reg_ge_neg_one_iff 0]
  change PadicInt.toZMod ((mk5 !![5, 0; 0, 1] 5 5).scaledReg 0) = 0
  rw [mk5_scaledReg_zero, Matrix.det_fin_two_of]
  simpa using toZMod_five

/-- The hypotheses of `both_mechanisms_imp_kappa_val_ge_two` are inhabited; it yields
`v₅(κ) ≥ 2` (direct check: `κ = 25 + 125 = 150`, so the bound is attained). -/
theorem kBoth_kappa_ge_two :
    ((2 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (kBoth.data.kappa 0) :=
  kBoth.both_mechanisms_imp_kappa_val_ge_two 0 kBoth_reg_ge trivial

#print axioms kNonsplitVm1_kappa_val_one
#print axioms kSplitOnly_reg_not_ge
#print axioms kSplitOnly_kappa_ge_one
#print axioms kBoth_kappa_ge_two

end

end ClaudeAudit
