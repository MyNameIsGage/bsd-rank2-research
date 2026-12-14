module

public import AnomalousE2Invariance.MatrixDetLemma
public import AnomalousE2Invariance.PadicValuations
public import Mathlib.Tactic.Linarith

/-!
# Theorem 4.1 (Theorem C): Anomalous `E₂`-Invariance of the `p`-adic Regulator

Formalization of the complete linear-algebraic and `p`-adic valuation core of
Theorem 4.1 from `paper/v2/sha_hecke_rows_v2.tex` for arbitrary rank `r ≥ 1`
and lattice index `[ℒ : ℒ₁] = p^ι` (`ι ∈ {0, 1}`).

## Isolated Arithmetic Inputs (`AnomalousE2Data`)

Elliptic-curve, formal-group, and Mazur–Tate–Katz inputs are cleanly isolated as fields
of the structure `AnomalousE2Data p r`:

* `hp5 : 5 ≤ p` (good ordinary prime `p ≥ 5` so `12 ∈ ℤ_[p]ˣ`).
* `iota : ℕ`, `hiota : iota = 0 ∨ iota = 1` (`[ℒ : ℒ₁] = p^ι`, justified by Hasse's bound
  in `hasse_p_power_index_le_one`).
* `L : ℚ_[p]`, `hL : ∃ u : ℤ_[p]ˣ, L = p * u` (`v_p(L) = 1`, e.g. `L = log_p γ`).
* `hShift`: rank-one `E₂`-shift `G (e + δ) = G e - (δ / (12 * L)) • z_P z_Pᵀ`
  (from `σ_e(z) = σ_{e*}(z) exp((e - e*) z² / 24)` and polarization of `H_e`).
* `S : Matrix (Fin r) (Fin r) ℤ_[p]`, `G1 : ℤ_[p] → Matrix (Fin r) (Fin r) ℤ_[p]`,
  `hG_adapted`: adapted-basis presentation `G e = Sᵀ (D⁻¹ G₁(e) D⁻¹) S` with
  `D = diag(p^ι, 1, ..., 1)` and `G₁(e) ∈ M_r(ℤ_[p])` (from Katz's `e* ∈ ℤ_p`,
  Mazur–Tate's `σ_{e*}(t)/t ∈ 1 + t ℤ_p[[t]]`, and the elementary divisor theorem).
* `zf`, `w`, `hzP_adapted`, `hLog_L1`: formal-group log integrality `D * z_f = p • w`
  with `w ∈ ℤ_[p]^r` (encoding `λ_E(ℒ₁) ⊂ p ℤ_p`).

## Main Theorems (completely proved)

* `AnomalousE2Data.reg_add_eq` (Thm 4.1(1)):
  `R(e + δ) = R(e) - (δ / (12 * L)) * κ(e)`.
* `AnomalousE2Data.kappa_const` (Thm 4.1(1)):
  `κ(e₁) = κ(e₂)` for all `e₁, e₂ ∈ ℤ_[p]`.
* `AnomalousE2Data.gram_scaled_integral` & `AnomalousE2Data.reg_valuation_ge` (Thm 4.1(2)):
  `p^(2ι) * G(e)` is `ℤ_[p]`-integral and `v_p(R(e)) ≥ -2ι`.
* `AnomalousE2Data.kappa_mem_pow_zp` & `AnomalousE2Data.reg_shift_mem_pow_zp` (Thm 4.1(3)):
  `κ ∈ p^(2 - 2ι) ℤ_[p]` and `p^k ∣ δ → R(e + δ) - R(e) ∈ p^(k + 1 - 2ι) ℤ_[p]`.
* `AnomalousE2Data.anomalous_leading_digit_invariant` (Cor., `ι = 1`):
  `PadicInt.toZMod (scaledReg e₂) = PadicInt.toZMod (scaledReg e₁)` for all `e₁, e₂ ∈ ℤ_[p]`.
* `AnomalousE2Data.anomalous_mod_Zp_of_congr_mod_p` (Cor., `ι = 1`):
  `toZMod e₁ = toZMod e₂ → R(e₂) - R(e₁) ∈ ℤ_[p]` (and `toZModPow 2` of `p² R(e)` agrees).
* `AnomalousE2Data.nonanomalous_mod_p2_of_congr_mod_p` (Cor., `ι = 0`):
  `toZMod e₁ = toZMod e₂ → PadicInt.toZModPow 2 (scaledReg e₂) = PadicInt.toZModPow 2 (scaledReg e₁)`.
* `AnomalousE2Data.adapted_scaled_gram_mod_p_rank_one` (Rem. 4.2(b) / RC-2 Lemma (3)):
  when `ι = 1`, `p² G_f(e) mod p` equals `(G₁(e)₀₀ mod p) • E₀₀` (rank ≤ 1).
* `hasse_p_power_index_le_one` (Thm 4.1(4) core):
  for prime `p ≥ 3` and `m ≥ 1` satisfying Hasse's bound `(m - (p + 1))² ≤ 4p`,
  `p^ι ∣ m → ι = 0 ∨ ι = 1`.
-/

@[expose] public section

namespace AnomalousE2Invariance

noncomputable section

open Matrix

section AdaptedDiagonal

variable (p : ℕ) [hp : Fact p.Prime] (r : ℕ) (iota : ℕ)

/-- Adapted diagonal matrix `D = diag(p^ι, 1, ..., 1)` over `ℚ_[p]`. -/
def adaptedDiag : Matrix (Fin r) (Fin r) ℚ_[p] :=
  Matrix.diagonal fun i : Fin r => if i.val = 0 then (p : ℚ_[p]) ^ iota else 1

/-- Inverse adapted diagonal matrix `D⁻¹ = diag(p^(-ι), 1, ..., 1)` over `ℚ_[p]`. -/
def adaptedDiagInv : Matrix (Fin r) (Fin r) ℚ_[p] :=
  Matrix.diagonal fun i : Fin r => if i.val = 0 then ((p : ℚ_[p]) ^ iota)⁻¹ else 1

/-- Integral scaled inverse `p^ι D⁻¹ = diag(1, p^ι, ..., p^ι)` over `ℤ_[p]`. -/
def adaptedDiagCofactorZp : Matrix (Fin r) (Fin r) ℤ_[p] :=
  Matrix.diagonal fun i : Fin r => if i.val = 0 then 1 else (p : ℤ_[p]) ^ iota

lemma adaptedDiag_transpose : (adaptedDiag p r iota)ᵀ = adaptedDiag p r iota :=
  Matrix.diagonal_transpose _

lemma adaptedDiag_mul_inv : adaptedDiag p r iota * adaptedDiagInv p r iota = 1 := by
  rw [adaptedDiag, adaptedDiagInv, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr 1
  ext i
  split_ifs with hi
  · exact mul_inv_cancel₀ (pow_ne_zero iota padic_p_ne_zero)
  · exact mul_one 1

lemma adaptedDiagInv_mul : adaptedDiagInv p r iota * adaptedDiag p r iota = 1 := by
  rw [adaptedDiag, adaptedDiagInv, Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
  congr 1
  ext i
  split_ifs with hi
  · exact inv_mul_cancel₀ (pow_ne_zero iota padic_p_ne_zero)
  · exact mul_one 1

lemma pow_smul_adaptedDiagInv :
    (p : ℚ_[p]) ^ iota • adaptedDiagInv p r iota =
      (adaptedDiagCofactorZp p r iota).map PadicInt.Coe.ringHom := by
  ext i j
  by_cases hij : i = j
  · subst hij
    simp only [Matrix.smul_apply, Matrix.map_apply, adaptedDiagInv, adaptedDiagCofactorZp,
      Matrix.diagonal_apply_eq, smul_eq_mul, PadicInt.Coe.ringHom_apply]
    split_ifs with hi
    · rw [mul_inv_cancel₀ (pow_ne_zero iota padic_p_ne_zero), PadicInt.coe_one]
    · rw [mul_one, PadicInt.coe_pow, PadicInt.coe_natCast]
  · simp [adaptedDiagInv, adaptedDiagCofactorZp, Matrix.diagonal_apply_ne _ hij]

lemma det_adaptedDiag [NeZero r] : (adaptedDiag p r iota).det = (p : ℚ_[p]) ^ iota := by
  rw [adaptedDiag, Matrix.det_diagonal]
  let i0 : Fin r := ⟨0, Nat.pos_of_ne_zero (NeZero.ne r)⟩
  rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ i0)]
  have hi0 : i0.val = 0 := rfl
  have hrest : ∏ x ∈ Finset.univ.erase i0, (if x.val = 0 then (p : ℚ_[p]) ^ iota else 1) = 1 := by
    apply Finset.prod_eq_one
    intro x hx
    have hne : x ≠ i0 := (Finset.mem_erase.mp hx).1
    have hval : x.val ≠ 0 := fun h0 => hne (Fin.ext h0)
    simp [hval]
  rw [hrest, mul_one]
  simp [hi0]

lemma det_adaptedDiagInv [NeZero r] :
    (adaptedDiagInv p r iota).det = ((p : ℚ_[p]) ^ iota)⁻¹ := by
  have h := congrArg Matrix.det (adaptedDiag_mul_inv p r iota)
  rw [Matrix.det_mul, Matrix.det_one, det_adaptedDiag] at h
  exact eq_inv_of_mul_eq_one_right h

end AdaptedDiagonal

/-- Bundled arithmetic inputs for Theorem 4.1 (Theorem C: Anomalous `E₂`-invariance)
at a good ordinary prime `p ≥ 5` and arbitrary rank `r ≥ 1`.

All elliptic-curve, formal-group, Katz `E₂`, and Mazur–Tate `σ`-function hypotheses
are captured explicitly in the fields of this structure. -/
structure AnomalousE2Data (p : ℕ) [Fact p.Prime] (r : ℕ) [NeZero r] where
  /-- Good ordinary prime satisfies `p ≥ 5` (so `12` is a `p`-adic unit). -/
  hp5 : 5 ≤ p
  /-- Lattice index exponent `ι` with `[ℒ : ℒ₁] = p^ι`. -/
  iota : ℕ
  /-- By Hasse's bound and `p ∤ Tam(E)`, `ι ∈ {0, 1}`. -/
  hiota : iota = 0 ∨ iota = 1
  /-- Cyclotomic logarithm `L = log_p γ ∈ ℚ_[p]`. -/
  L : ℚ_[p]
  /-- `v_p(L) = 1`, i.e. `L = p * u_L` for a `p`-adic unit `u_L ∈ ℤ_[p]ˣ`. -/
  hL : ∃ u : ℤ_[p]ˣ, L = (p : ℚ_[p]) * (u : ℚ_[p])
  /-- Formal-logarithm vector `z_P = (λ_E(P_i))_i` in the basis `P₁, ..., P_r`. -/
  zP : Fin r → ℚ_[p]
  /-- Height Gram matrix `G_e` as a function of `e ∈ ℤ_[p]`. -/
  G : ℤ_[p] → Matrix (Fin r) (Fin r) ℚ_[p]
  /-- Rank-one `E₂`-shift law (Theorem 4.1(1), from `σ_e` ODE and polarization):
  `G_{e + δ} = G_e - (δ / (12 L)) z_P z_Pᵀ`. -/
  hShift : ∀ e δ : ℤ_[p],
    G (e + δ) = G e - ((δ : ℚ_[p]) / (12 * L)) • Matrix.vecMulVec zP zP
  /-- Basis-change matrix `S ∈ M_r(ℤ_[p])` from an adapted basis `f` to `P` (with `S ∈ GL_r(ℤ_[p])`). -/
  S : Matrix (Fin r) (Fin r) ℤ_[p]
  /-- `S` is unimodular over `ℤ_[p]`. -/
  hS_unit : IsUnit S.det
  /-- Integral Gram matrix `G₁(e) ∈ M_r(ℤ_[p])` on the `ℒ₁`-basis `p^ι f₁, f₂, ..., f_r`. -/
  G1 : ℤ_[p] → Matrix (Fin r) (Fin r) ℤ_[p]
  /-- Adapted-basis Gram relation: `G_e = Sᵀ (D⁻¹ G₁(e) D⁻¹) S`. -/
  hG_adapted : ∀ e : ℤ_[p],
    let S_qp := S.map PadicInt.Coe.ringHom
    let D_inv := adaptedDiagInv p r iota
    G e = S_qpᵀ * (D_inv * (G1 e).map PadicInt.Coe.ringHom * D_inv) * S_qp
  /-- Formal-logarithm vector `z_f = (λ_E(f_i))_i` in the adapted basis `f`. -/
  zf : Fin r → ℚ_[p]
  /-- Basis-change compatibility for the formal logarithm: `z_P = Sᵀ z_f`. -/
  hzP_adapted : zP = (S.map PadicInt.Coe.ringHom)ᵀ *ᵥ zf
  /-- Integral scaled formal logarithm vector `w ∈ ℤ_[p]^r` on the `ℒ₁`-basis (`λ_E(ℒ₁) ⊂ p ℤ_p`). -/
  w : Fin r → ℤ_[p]
  /-- Formal-group valuation input: `D * z_f = p • w` (every entry of `D z_f` lies in `p ℤ_[p]`). -/
  hLog_L1 : adaptedDiag p r iota *ᵥ zf = (p : ℚ_[p]) • (fun i => (w i : ℚ_[p]))

namespace AnomalousE2Data

variable {p : ℕ} [hp : Fact p.Prime] {r : ℕ} [NeZero r] (d : AnomalousE2Data p r)

/-- Normalized `p`-adic regulator `R(e) = det G_e`. -/
def R (e : ℤ_[p]) : ℚ_[p] := (d.G e).det

/-- Adjugate quadratic form `κ(e) = z_Pᵀ adj(G_e) z_P`. -/
def kappa (e : ℤ_[p]) : ℚ_[p] := dotProduct d.zP ((d.G e).adjugate *ᵥ d.zP)

/-- Gram matrix in the adapted basis `f`: `G_f(e) = D⁻¹ G₁(e) D⁻¹`. -/
def Gf (e : ℤ_[p]) : Matrix (Fin r) (Fin r) ℚ_[p] :=
  adaptedDiagInv p r d.iota * (d.G1 e).map PadicInt.Coe.ringHom * adaptedDiagInv p r d.iota

/-- Explicit `ℤ_[p]`-integral matrix representing `p^(2ι) G_e`. -/
def scaledGramZp (e : ℤ_[p]) : Matrix (Fin r) (Fin r) ℤ_[p] :=
  d.Sᵀ * (adaptedDiagCofactorZp p r d.iota * d.G1 e * adaptedDiagCofactorZp p r d.iota) * d.S

/-- Explicit `ℤ_[p]`-integral scalar representing `p^(2ι) R(e)`. -/
def scaledReg (e : ℤ_[p]) : ℤ_[p] :=
  d.S.det ^ 2 * (d.G1 e).det

/-- Explicit `ℤ_[p]`-integral matrix representing `p^(2ι) G_f(e)` in the adapted basis `f`. -/
def scaledGfZp (e : ℤ_[p]) : Matrix (Fin r) (Fin r) ℤ_[p] :=
  adaptedDiagCofactorZp p r d.iota * d.G1 e * adaptedDiagCofactorZp p r d.iota

/-! ### Part (1): Affine dependence of `R(e)` and constancy of `κ` -/

/-- **Theorem 4.1(1a):** Affine dependence of the regulator on `e`:
`R(e + δ) = R(e) - (δ / (12 L)) * κ(e)`. -/
theorem reg_add_eq (e δ : ℤ_[p]) :
    d.R (e + δ) = d.R e - ((δ : ℚ_[p]) / (12 * d.L)) * d.kappa e := by
  unfold R kappa
  rw [d.hShift e δ, det_sub_smul_vecMulVec]

/-- **Theorem 4.1(1b):** `κ(e) = z_Pᵀ adj(G_e) z_P` is independent of `e ∈ ℤ_[p]`. -/
theorem kappa_const (e₁ e₂ : ℤ_[p]) : d.kappa e₂ = d.kappa e₁ := by
  have he : e₂ = e₁ + (e₂ - e₁) := by ring
  unfold kappa
  rw [he, d.hShift e₁ (e₂ - e₁), quadForm_adjugate_sub_smul_vecMulVec]

/-! ### Part (2): `p^(2ι)`-integrality of `G_e` and `v_p(R(e)) ≥ -2ι` -/

/-- Matrix-level form of **Theorem 4.1(2):**
`p^(2ι) • G_e` equals the `ℤ_[p]`-matrix `d.scaledGramZp e` mapped into `ℚ_[p]`. -/
theorem gram_scaled_eq_map (e : ℤ_[p]) :
    (p : ℚ_[p]) ^ (2 * d.iota) • d.G e = (d.scaledGramZp e).map PadicInt.Coe.ringHom := by
  have hpow : (p : ℚ_[p]) ^ (2 * d.iota) = (p : ℚ_[p]) ^ d.iota * (p : ℚ_[p]) ^ d.iota := by
    rw [two_mul, pow_add]
  have hG := d.hG_adapted e
  dsimp only at hG
  rw [hG, hpow]
  have hmid :
      ((p : ℚ_[p]) ^ d.iota * (p : ℚ_[p]) ^ d.iota) •
          ((d.S.map PadicInt.Coe.ringHom)ᵀ *
            (adaptedDiagInv p r d.iota * (d.G1 e).map PadicInt.Coe.ringHom *
              adaptedDiagInv p r d.iota) *
            d.S.map PadicInt.Coe.ringHom) =
        (d.S.map PadicInt.Coe.ringHom)ᵀ *
          (((p : ℚ_[p]) ^ d.iota • adaptedDiagInv p r d.iota) *
            (d.G1 e).map PadicInt.Coe.ringHom *
            ((p : ℚ_[p]) ^ d.iota • adaptedDiagInv p r d.iota)) *
          d.S.map PadicInt.Coe.ringHom := by
    simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul]
  rw [hmid, pow_smul_adaptedDiagInv]
  unfold scaledGramZp
  have hmul : ∀ A B : Matrix (Fin r) (Fin r) ℤ_[p],
      (A * B).map PadicInt.Coe.ringHom =
        A.map PadicInt.Coe.ringHom * B.map PadicInt.Coe.ringHom := fun A B => by
    simp
  have htr : (d.Sᵀ).map PadicInt.Coe.ringHom = (d.S.map PadicInt.Coe.ringHom)ᵀ := by
    ext i j; rfl
  rw [hmul, hmul, hmul, hmul, htr]

/-- Entrywise integrality of **Theorem 4.1(2):** every entry of `p^(2ι) G_e` lies in `ℤ_[p]`. -/
theorem gram_scaled_integral (e : ℤ_[p]) (i j : Fin r) :
    ∃ a : ℤ_[p], (p : ℚ_[p]) ^ (2 * d.iota) * d.G e i j = (a : ℚ_[p]) := by
  refine ⟨d.scaledGramZp e i j, ?_⟩
  have h := congrArg (fun M => M i j) (d.gram_scaled_eq_map e)
  simpa [Matrix.smul_apply, smul_eq_mul, Matrix.map_apply, PadicInt.Coe.ringHom_apply] using h

/-- Exact `ℤ_[p]` scaling identity for the regulator: `p^(2ι) * R(e) = (d.scaledReg e : ℚ_[p])`. -/
theorem pow_mul_reg_eq_scaledReg (e : ℤ_[p]) :
    (p : ℚ_[p]) ^ (2 * d.iota) * d.R e = (d.scaledReg e : ℚ_[p]) := by
  unfold R scaledReg
  have hG := d.hG_adapted e
  dsimp only at hG
  rw [hG, Matrix.det_mul, Matrix.det_mul, Matrix.det_mul, Matrix.det_mul,
    Matrix.det_transpose, det_adaptedDiagInv]
  have hdetS : (d.S.map PadicInt.Coe.ringHom).det = (d.S.det : ℚ_[p]) := by
    simpa [RingHom.mapMatrix_apply] using (PadicInt.Coe.ringHom.map_det d.S).symm
  have hdetG1 : ((d.G1 e).map PadicInt.Coe.ringHom).det = ((d.G1 e).det : ℚ_[p]) := by
    simpa [RingHom.mapMatrix_apply] using (PadicInt.Coe.ringHom.map_det (d.G1 e)).symm
  rw [hdetS, hdetG1]
  have hpne : (p : ℚ_[p]) ^ d.iota ≠ 0 := pow_ne_zero d.iota padic_p_ne_zero
  have hpow : (p : ℚ_[p]) ^ (2 * d.iota) = (p : ℚ_[p]) ^ d.iota * (p : ℚ_[p]) ^ d.iota := by
    rw [two_mul, pow_add]
  rw [hpow]
  push_cast
  field_simp [hpne]

/-- **Theorem 4.1(2) (`WithTop ℤ` valuation form):** `v_p(R(e)) ≥ -2ι` for all `e ∈ ℤ_[p]`. -/
theorem reg_addValuation_ge (e : ℤ_[p]) :
    ((-(2 * (d.iota : ℤ)) : ℤ) : WithTop ℤ) ≤ Padic.addValuation (d.R e) := by
  have h := d.pow_mul_reg_eq_scaledReg e
  have hv := addValuation_ge_neg_of_pow_mul_mem h
  simpa [Nat.cast_mul, Nat.cast_ofNat] using hv

/-- **Theorem 4.1(2) (nonzero `ℤ` valuation form):** if `R(e) ≠ 0`, then `v_p(R(e)) ≥ -2ι`. -/
theorem reg_valuation_ge (e : ℤ_[p]) (hR : d.R e ≠ 0) :
    -(2 * (d.iota : ℤ)) ≤ (d.R e).valuation := by
  have hv := d.reg_addValuation_ge e
  rw [Padic.addValuation.apply hR, WithTop.coe_le_coe] at hv
  exact hv

/-! ### Part (3): Valuation of `κ` and the shift bound `R(e + δ) - R(e) ∈ p^(v_p(δ) + 1 - 2ι) ℤ_[p]` -/

/-- Exact `ℤ_[p]`-witness formula for `κ(e)`:
`κ(e) = p^(2 - 2ι) * (det(S)² * wᵀ adj(G₁(e)) w)`. -/
theorem kappa_eq_pow_mul_zp (e : ℤ_[p]) :
    d.kappa e =
      (p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ)) *
        ((d.S.det ^ 2 * dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p]) := by
  unfold kappa
  have hG := d.hG_adapted e
  dsimp only at hG
  rw [hG, d.hzP_adapted, quadForm_adjugate_congr]
  have hadj :
      (adaptedDiagInv p r d.iota * (d.G1 e).map PadicInt.Coe.ringHom *
          adaptedDiagInv p r d.iota).adjugate =
        (adaptedDiagInv p r d.iota).det ^ 2 •
          (adaptedDiag p r d.iota * ((d.G1 e).map PadicInt.Coe.ringHom).adjugate *
            adaptedDiag p r d.iota) :=
    adjugate_inv_mul_mul_inv _ _ _ (adaptedDiagInv_mul p r d.iota)
  rw [hadj, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul, det_adaptedDiagInv]
  have hquad :
      dotProduct d.zf
          ((adaptedDiag p r d.iota * ((d.G1 e).map PadicInt.Coe.ringHom).adjugate *
            adaptedDiag p r d.iota) *ᵥ d.zf) =
        dotProduct (adaptedDiag p r d.iota *ᵥ d.zf)
          (((d.G1 e).map PadicInt.Coe.ringHom).adjugate *ᵥ (adaptedDiag p r d.iota *ᵥ d.zf)) := by
    rw [Matrix.mul_assoc, ← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec,
      Matrix.dotProduct_mulVec]
    have hvec : d.zf ᵥ* adaptedDiag p r d.iota = adaptedDiag p r d.iota *ᵥ d.zf := by
      rw [← Matrix.mulVec_transpose, adaptedDiag_transpose]
    rw [hvec]
  rw [hquad, d.hLog_L1, Matrix.mulVec_smul, dotProduct_smul, smul_dotProduct, smul_eq_mul,
    smul_eq_mul]
  have hadj_map :
      ((d.G1 e).map PadicInt.Coe.ringHom).adjugate =
        (d.G1 e).adjugate.map PadicInt.Coe.ringHom := by
    simpa [RingHom.mapMatrix_apply] using (PadicInt.Coe.ringHom.map_adjugate (d.G1 e)).symm
  have hquad_zp :
      dotProduct (fun i => (d.w i : ℚ_[p]))
          (((d.G1 e).map PadicInt.Coe.ringHom).adjugate *ᵥ fun i => (d.w i : ℚ_[p])) =
        ((dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p]) := by
    rw [hadj_map]
    simp only [dotProduct, Matrix.mulVec, Matrix.map_apply, PadicInt.Coe.ringHom_apply,
      PadicInt.coe_sum, PadicInt.coe_mul]
  have hdetS : (d.S.map PadicInt.Coe.ringHom).det = (d.S.det : ℚ_[p]) := by
    simpa [RingHom.mapMatrix_apply] using (PadicInt.Coe.ringHom.map_det d.S).symm
  rw [hquad_zp, hdetS]
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  have hpow_comb :
      (((p : ℚ_[p]) ^ d.iota)⁻¹ ^ 2) * ((p : ℚ_[p]) * (p : ℚ_[p])) =
        (p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ)) := by
    rw [← sq, ← zpow_natCast (p : ℚ_[p]) d.iota, ← zpow_neg,
      ← zpow_natCast ((p : ℚ_[p]) ^ (-(d.iota : ℤ))) 2, ← zpow_mul,
      ← zpow_natCast (p : ℚ_[p]) 2, ← zpow_add₀ hp_ne]
    congr 1
    ring
  push_cast
  calc
    (d.S.det : ℚ_[p]) ^ 2 *
        ((((p : ℚ_[p]) ^ d.iota)⁻¹ ^ 2) *
          ((p : ℚ_[p]) * ((p : ℚ_[p]) * ((dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p]))))
        = ((((p : ℚ_[p]) ^ d.iota)⁻¹ ^ 2) * ((p : ℚ_[p]) * (p : ℚ_[p]))) *
            ((d.S.det : ℚ_[p]) ^ 2 * ((dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p])) := by
          ring
    _ = (p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ)) *
          ((d.S.det : ℚ_[p]) ^ 2 * ((dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p])) := by
          rw [hpow_comb]

/-- **Theorem 4.1(3a):** `κ(e) ∈ p^(2 - 2ι) ℤ_[p]`. -/
theorem kappa_mem_pow_zp (e : ℤ_[p]) :
    ∃ b : ℤ_[p], d.kappa e = (p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ)) * (b : ℚ_[p]) :=
  ⟨d.S.det ^ 2 * dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w), d.kappa_eq_pow_mul_zp e⟩

/-- **Theorem 4.1(3a) (`WithTop ℤ` valuation form):** `v_p(κ(e)) ≥ 2 - 2ι`. -/
theorem kappa_addValuation_ge (e : ℤ_[p]) :
    ((2 - 2 * (d.iota : ℤ) : ℤ) : WithTop ℤ) ≤ Padic.addValuation (d.kappa e) :=
  (inPowZp_iff_addValuation_ge _ _).mp (d.kappa_mem_pow_zp e)

/-- **Theorem 4.1(3b):** Shift bound `R(e + δ) - R(e) ∈ p^(k + 1 - 2ι) ℤ_[p]` whenever `p^k ∣ δ`. -/
theorem reg_shift_mem_pow_zp (e δ : ℤ_[p]) {k : ℕ} (hδ : (p : ℤ_[p]) ^ k ∣ δ) :
    ∃ c : ℤ_[p],
      d.R (e + δ) - d.R e = (p : ℚ_[p]) ^ ((k : ℤ) + 1 - 2 * (d.iota : ℤ)) * (c : ℚ_[p]) := by
  obtain ⟨c₁, hc₁⟩ := div_twelve_mul_L_inPowZp d.hp5 d.hL hδ
  obtain ⟨c₂, hc₂⟩ := d.kappa_mem_pow_zp e
  refine ⟨-(c₁ * c₂), ?_⟩
  have hdiff : d.R (e + δ) - d.R e = -(((δ : ℚ_[p]) / (12 * d.L)) * d.kappa e) := by
    rw [d.reg_add_eq e δ]
    ring
  rw [hdiff, hc₁, hc₂]
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  have hexp : ((k : ℤ) - 1) + (2 - 2 * (d.iota : ℤ)) = (k : ℤ) + 1 - 2 * (d.iota : ℤ) := by ring
  push_cast
  calc
    -(((p : ℚ_[p]) ^ ((k : ℤ) - 1) * (c₁ : ℚ_[p])) *
        ((p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ)) * (c₂ : ℚ_[p])))
        = ((p : ℚ_[p]) ^ ((k : ℤ) - 1) * (p : ℚ_[p]) ^ (2 - 2 * (d.iota : ℤ))) *
            (-((c₁ : ℚ_[p]) * (c₂ : ℚ_[p]))) := by ring
    _ = (p : ℚ_[p]) ^ ((k : ℤ) + 1 - 2 * (d.iota : ℤ)) *
            (-((c₁ : ℚ_[p]) * (c₂ : ℚ_[p]))) := by
          rw [← zpow_add₀ hp_ne, hexp]

/-- **Theorem 4.1(3b) (`WithTop ℤ` valuation form):**
if `p^k ∣ δ`, then `v_p(R(e + δ) - R(e)) ≥ k + 1 - 2ι`. -/
theorem reg_shift_addValuation_ge (e δ : ℤ_[p]) {k : ℕ} (hδ : (p : ℤ_[p]) ^ k ∣ δ) :
    (((k : ℤ) + 1 - 2 * (d.iota : ℤ) : ℤ) : WithTop ℤ) ≤
      Padic.addValuation (d.R (e + δ) - d.R e) :=
  (inPowZp_iff_addValuation_ge _ _).mp (d.reg_shift_mem_pow_zp e δ hδ)

/-! ### Corollaries: Anomalous (`ι = 1`) and Non-Anomalous (`ι = 0`) Invariance -/

/-- **Corollary (anomalous `ι = 1`, valuation floor):** `v_p(R(e)) ≥ -2` for all `e ∈ ℤ_[p]`. -/
theorem anomalous_reg_addValuation_ge (hi : d.iota = 1) (e : ℤ_[p]) :
    ((-2 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (d.R e) := by
  simpa [hi] using d.reg_addValuation_ge e

/-- **Corollary (anomalous `ι = 1`, `p^(-2)` leading-digit invariance):**
For ALL `e₁, e₂ ∈ ℤ_[p]`, `p² R(e₂) - p² R(e₁) ∈ p ℤ_[p]`, so the leading `p^(-2)` digit
`PadicInt.toZMod (d.scaledReg e) : ZMod p` is independent of `e ∈ ℤ_[p]`. -/
theorem anomalous_leading_digit_invariant (hi : d.iota = 1) (e₁ e₂ : ℤ_[p]) :
    PadicInt.toZMod (d.scaledReg e₂) = PadicInt.toZMod (d.scaledReg e₁) := by
  have hδ0 : (p : ℤ_[p]) ^ 0 ∣ (e₂ - e₁) := by simp
  obtain ⟨c, hc⟩ := d.reg_shift_mem_pow_zp e₁ (e₂ - e₁) hδ0
  have he : e₁ + (e₂ - e₁) = e₂ := by ring
  rw [he, hi] at hc
  apply toZMod_eq_of_sub_eq_p_mul
  refine ⟨c, ?_⟩
  have h1 := d.pow_mul_reg_eq_scaledReg e₁
  have h2 := d.pow_mul_reg_eq_scaledReg e₂
  rw [hi] at h1 h2
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  have hc' : d.R e₂ - d.R e₁ = (p : ℚ_[p]) ^ (-1 : ℤ) * (c : ℚ_[p]) := by
    convert hc using 2
    norm_num
  calc
    (d.scaledReg e₂ : ℚ_[p]) - (d.scaledReg e₁ : ℚ_[p])
        = (p : ℚ_[p]) ^ 2 * (d.R e₂ - d.R e₁) := by
          rw [← h1, ← h2]
          ring
    _ = (p : ℚ_[p]) ^ 2 * ((p : ℚ_[p]) ^ (-1 : ℤ) * (c : ℚ_[p])) := by
          rw [hc']
    _ = ((p : ℚ_[p]) ^ (2 : ℤ) * (p : ℚ_[p]) ^ (-1 : ℤ)) * (c : ℚ_[p]) := by
          rw [zpow_ofNat]
          ring
    _ = (p : ℚ_[p]) * (c : ℚ_[p]) := by
          rw [← zpow_add₀ hp_ne]
          norm_num

/-- **Corollary (anomalous `ι = 1`, `R(e) mod ℤ_p` depends only on `e mod p`):**
If `PadicInt.toZMod e₁ = PadicInt.toZMod e₂`, then `R(e₂) - R(e₁) ∈ ℤ_[p]` (equivalently
`p² R(e₂) ≡ p² R(e₁) (mod p²)`, fixing both the `p^(-2)` and `p^(-1)` digits). -/
theorem anomalous_mod_Zp_of_congr_mod_p (hi : d.iota = 1) {e₁ e₂ : ℤ_[p]}
    (hcongr : PadicInt.toZMod e₁ = PadicInt.toZMod e₂) :
    (∃ c : ℤ_[p], d.R e₂ - d.R e₁ = (c : ℚ_[p])) ∧
      PadicInt.toZModPow 2 (d.scaledReg e₂) = PadicInt.toZModPow 2 (d.scaledReg e₁) := by
  have hdvd : (p : ℤ_[p]) ^ 1 ∣ (e₂ - e₁) := by
    have hker : e₂ - e₁ ∈ RingHom.ker (PadicInt.toZMod (p := p)) := by
      rw [RingHom.mem_ker, map_sub, hcongr, sub_self]
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    simpa using hker
  obtain ⟨c, hc⟩ := d.reg_shift_mem_pow_zp e₁ (e₂ - e₁) hdvd
  have he : e₁ + (e₂ - e₁) = e₂ := by ring
  rw [he, hi] at hc
  have hdiff : d.R e₂ - d.R e₁ = (c : ℚ_[p]) := by
    simpa using hc
  refine ⟨⟨c, hdiff⟩, ?_⟩
  apply toZModPow_eq_of_sub_eq_p_pow_mul
  refine ⟨c, ?_⟩
  have h1 := d.pow_mul_reg_eq_scaledReg e₁
  have h2 := d.pow_mul_reg_eq_scaledReg e₂
  rw [hi] at h1 h2
  calc
    (d.scaledReg e₂ : ℚ_[p]) - (d.scaledReg e₁ : ℚ_[p])
        = (p : ℚ_[p]) ^ 2 * (d.R e₂ - d.R e₁) := by
          rw [← h1, ← h2]
          ring
    _ = (p : ℚ_[p]) ^ 2 * (c : ℚ_[p]) := by rw [hdiff]

/-- **Corollary (non-anomalous `ι = 0`, integrality):** `R(e) ∈ ℤ_[p]` and `v_p(R(e)) ≥ 0`. -/
theorem nonanomalous_reg_integral (hi : d.iota = 0) (e : ℤ_[p]) :
    d.R e = (d.scaledReg e : ℚ_[p]) ∧ ((0 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (d.R e) := by
  have h := d.pow_mul_reg_eq_scaledReg e
  rw [hi] at h
  simp only [mul_zero, pow_zero, one_mul] at h
  exact ⟨h, by simpa [hi] using d.reg_addValuation_ge e⟩

/-- **Corollary (non-anomalous `ι = 0`, `R(e) mod p²` depends only on `e mod p`):**
If `PadicInt.toZMod e₁ = PadicInt.toZMod e₂`, then `R(e₂) - R(e₁) ∈ p² ℤ_[p]` and
`PadicInt.toZModPow 2 (d.scaledReg e₂) = PadicInt.toZModPow 2 (d.scaledReg e₁)`. -/
theorem nonanomalous_mod_p2_of_congr_mod_p (hi : d.iota = 0) {e₁ e₂ : ℤ_[p]}
    (hcongr : PadicInt.toZMod e₁ = PadicInt.toZMod e₂) :
    (∃ c : ℤ_[p], d.R e₂ - d.R e₁ = (p : ℚ_[p]) ^ 2 * (c : ℚ_[p])) ∧
      PadicInt.toZModPow 2 (d.scaledReg e₂) = PadicInt.toZModPow 2 (d.scaledReg e₁) := by
  have hdvd : (p : ℤ_[p]) ^ 1 ∣ (e₂ - e₁) := by
    have hker : e₂ - e₁ ∈ RingHom.ker (PadicInt.toZMod (p := p)) := by
      rw [RingHom.mem_ker, map_sub, hcongr, sub_self]
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    simpa using hker
  obtain ⟨c, hc⟩ := d.reg_shift_mem_pow_zp e₁ (e₂ - e₁) hdvd
  have he : e₁ + (e₂ - e₁) = e₂ := by ring
  rw [he, hi] at hc
  have hdiff : d.R e₂ - d.R e₁ = (p : ℚ_[p]) ^ 2 * (c : ℚ_[p]) := by
    simpa using hc
  refine ⟨⟨c, hdiff⟩, ?_⟩
  apply toZModPow_eq_of_sub_eq_p_pow_mul
  refine ⟨c, ?_⟩
  have h1 := (d.nonanomalous_reg_integral hi e₁).1
  have h2 := (d.nonanomalous_reg_integral hi e₂).1
  rw [← h1, ← h2]
  exact hdiff

/-! ### Leading Part Rank ≤ 1 in Adapted Basis (Remark 4.2(b) / RC-2 Lemma (3)) -/

/-- When `ι = 1`, the scaled adapted Gram matrix `p² G_f(e) = d.scaledGfZp e` reduces modulo `p`
to the rank-at-most-one matrix `(G₁(e)₀₀ mod p) • E₀₀`. -/
theorem adapted_scaled_gram_mod_p_rank_one (hi : d.iota = 1) (e : ℤ_[p]) :
    let i0 : Fin r := ⟨0, Nat.pos_of_ne_zero (NeZero.ne r)⟩
    (d.scaledGfZp e).map PadicInt.toZMod =
      PadicInt.toZMod (d.G1 e i0 i0) •
        Matrix.vecMulVec (Pi.single i0 (1 : ZMod p)) (Pi.single i0 (1 : ZMod p)) := by
  intro i0
  have hp_zmod : PadicInt.toZMod (p : ℤ_[p]) = 0 := by
    rw [map_natCast, ZMod.natCast_self]
  ext i j
  simp only [scaledGfZp, hi, pow_one, adaptedDiagCofactorZp, Matrix.map_apply,
    Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.smul_apply, Matrix.vecMulVec_apply,
    smul_eq_mul, map_mul]
  by_cases hi0 : i.val = 0
  · have hi_eq : i = i0 := Fin.ext hi0
    subst hi_eq
    by_cases hj0 : j.val = 0
    · have hj_eq : j = i0 := Fin.ext hj0
      subst hj_eq
      simp [hi0, Pi.single_eq_same]
    · have hj_ne : j ≠ i0 := fun h => hj0 (congrArg Fin.val h)
      simp [hi0, hj0, hp_zmod, Pi.single_eq_of_ne hj_ne]
  · have hi_ne : i ≠ i0 := fun h => hi0 (congrArg Fin.val h)
    by_cases hj0 : j.val = 0
    · simp [hi0, hj0, hp_zmod, Pi.single_eq_of_ne hi_ne]
    · simp [hi0, hj0, hp_zmod, Pi.single_eq_of_ne hi_ne]

/-! ### Exact Criterion for Extra Vanishing `v_p(κ) ≥ 1` (Anomalous `ι = 1`) -/

/-- Exact characterization of extra vanishing `v_p(κ) ≥ 1` in the anomalous case `ι = 1`:
because `det(S)` is a `ℤ_[p]`-unit, `κ ∈ p ℤ_[p]` if and only if
`wᵀ adj(G₁(e)) w ≡ 0 (mod p)`. -/
theorem anomalous_kappa_dvd_p_iff (hi : d.iota = 1) (e : ℤ_[p]) :
    (∃ c : ℤ_[p], d.kappa e = (p : ℚ_[p]) * (c : ℚ_[p])) ↔
      PadicInt.toZMod (dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w)) = 0 := by
  have hk := d.kappa_eq_pow_mul_zp e
  rw [hi] at hk
  have hk' : d.kappa e =
      ((d.S.det ^ 2 * dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) : ℤ_[p]) : ℚ_[p]) := by
    simpa using hk
  have hunit_det : IsUnit (PadicInt.toZMod (d.S.det ^ 2)) :=
    (d.hS_unit.pow 2).map PadicInt.toZMod
  constructor
  · rintro ⟨c, hc⟩
    have hEq : d.S.det ^ 2 * dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) = (p : ℤ_[p]) * c := by
      apply PadicInt.ext
      rw [← hk', hc, PadicInt.coe_mul, PadicInt.coe_natCast]
    have h0 : PadicInt.toZMod (d.S.det ^ 2 * dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w)) = 0 := by
      rw [hEq, map_mul, map_natCast, ZMod.natCast_self, zero_mul]
    rw [map_mul] at h0
    exact (hunit_det.mul_right_eq_zero).mp h0
  · intro hz
    have hker : dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w) ∈
        RingHom.ker (PadicInt.toZMod (p := p)) := hz
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    obtain ⟨q, hq⟩ := hker
    refine ⟨d.S.det ^ 2 * q, ?_⟩
    rw [hk', hq]
    push_cast
    ring

/-- **Sharpened shift bound when `v_p(κ) ≥ 1` (e.g. the `p = 5, m = 10` anomaly):**
if `ι = 1` and `wᵀ adj(G₁(e)) w ≡ 0 (mod p)`, then for `p^k ∣ δ`,
`R(e + δ) - R(e) ∈ p^k ℤ_[p]`; in particular `R(e) mod ℤ_[p]` (both the `p^(-2)` and
`p^(-1)` digits) is completely independent of `e ∈ ℤ_[p]`. -/
theorem anomalous_extra_vanishing_shift (hi : d.iota = 1) (e δ : ℤ_[p]) {k : ℕ}
    (hδ : (p : ℤ_[p]) ^ k ∣ δ)
    (hvan : PadicInt.toZMod (dotProduct d.w ((d.G1 e).adjugate *ᵥ d.w)) = 0) :
    ∃ c : ℤ_[p], d.R (e + δ) - d.R e = (p : ℚ_[p]) ^ k * (c : ℚ_[p]) := by
  obtain ⟨c₁, hc₁⟩ := div_twelve_mul_L_inPowZp d.hp5 d.hL hδ
  obtain ⟨c₂, hc₂⟩ := (d.anomalous_kappa_dvd_p_iff hi e).mpr hvan
  refine ⟨-(c₁ * c₂), ?_⟩
  have hdiff : d.R (e + δ) - d.R e = -(((δ : ℚ_[p]) / (12 * d.L)) * d.kappa e) := by
    rw [d.reg_add_eq e δ]
    ring
  rw [hdiff, hc₁, hc₂]
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  push_cast
  calc
    -(((p : ℚ_[p]) ^ ((k : ℤ) - 1) * (c₁ : ℚ_[p])) * ((p : ℚ_[p]) * (c₂ : ℚ_[p])))
        = ((p : ℚ_[p]) ^ ((k : ℤ) - 1) * (p : ℚ_[p])) * (-((c₁ : ℚ_[p]) * (c₂ : ℚ_[p]))) := by
          ring
    _ = (p : ℚ_[p]) ^ k * (-((c₁ : ℚ_[p]) * (c₂ : ℚ_[p]))) := by
          rw [zpow_sub_one₀ hp_ne, inv_mul_cancel_right₀ hp_ne, zpow_natCast]

end AnomalousE2Data

/-! ### Theorem 4.1(4) Core: Hasse-Bound Index Restriction (`ι ∈ {0, 1}`) -/

section HasseIndex

/-- **Hasse-bound strict inequality:** For any `p ≥ 3` and `m : ℕ` satisfying
`(m - (p + 1))² ≤ 4p`, we have `m < p²`. -/
theorem hasse_lt_sq {p m : ℕ} (hp3 : 3 ≤ p)
    (hHasse : ((m : ℤ) - ((p : ℤ) + 1)) ^ 2 ≤ 4 * (p : ℤ)) :
    m < p ^ 2 := by
  by_contra hge
  push Not at hge
  have hm : (p : ℤ) ^ 2 ≤ (m : ℤ) := by exact_mod_cast hge
  have hp3z : (3 : ℤ) ≤ (p : ℤ) := by exact_mod_cast hp3
  have h1 : 2 * (p : ℤ) - 1 ≤ (m : ℤ) - ((p : ℤ) + 1) := by nlinarith
  have hpos : (0 : ℤ) ≤ 2 * (p : ℤ) - 1 := by linarith
  have hsq : (2 * (p : ℤ) - 1) ^ 2 ≤ ((m : ℤ) - ((p : ℤ) + 1)) ^ 2 := by nlinarith
  nlinarith

/-- **Theorem 4.1(4) arithmetic core:** For prime `p ≥ 3` and `m ≥ 1` satisfying Hasse's bound
`(m - (p + 1))² ≤ 4p` (including the boundary case `p = 5, m = 10`), `p²` cannot divide `m`.
Hence any `p`-power divisor `p^ι ∣ m` (such as `[ℒ : ℒ₁] = p^ι` when `p ∤ Tam(E)`) satisfies
`ι = 0 ∨ ι = 1`, with `ι = 1 ↔ p ∣ p^ι` (and `ι = 1 → p ∣ m`). -/
theorem hasse_p_power_index_le_one {p m iota : ℕ} (hp3 : 3 ≤ p) (hm_pos : 0 < m)
    (hHasse : ((m : ℤ) - ((p : ℤ) + 1)) ^ 2 ≤ 4 * (p : ℤ))
    (hdvd : p ^ iota ∣ m) :
    iota = 0 ∨ iota = 1 := by
  have hlt : m < p ^ 2 := hasse_lt_sq hp3 hHasse
  by_contra h
  push Not at h
  have hge2 : 2 ≤ iota := by omega
  have hp2 : p ^ 2 ∣ m := dvd_trans (Nat.pow_dvd_pow p hge2) hdvd
  have hle : p ^ 2 ≤ m := Nat.le_of_dvd hm_pos hp2
  omega

end HasseIndex

end

end AnomalousE2Invariance
