import RankTwoBSD
import RankTwoBSD.Examples

/-!
# Independent Branch-Witness & Non-Vacuity Tests for RankTwoBSD.TameWitness.BullachHonnor

Tests every conditional branch and algebraic edge case not directly instantiated
in `RankTwoBSD/Audit.lean`, compiled with `-DwarningAsError=true` against `codex-track`
`4956957` and `c158b10` (6-field `RayPrime` without the superfluous `split` assumption).
-/

namespace GeminiAuditDepth1

open RankTwoBSD RankTwoBSD.Arithmetic RankTwoBSD.TameWitness
open RankTwoBSD.TameWitness.BullachHonnor Polynomial

local instance : Fact (Nat.Prime 5) := ⟨by decide⟩
local instance : Fact (Nat.Prime 11) := ⟨by decide⟩
local instance : NeZero (11 : ℕ) := ⟨by decide⟩
local instance (p : Nat.Primes) : NeZero p.val := ⟨p.property.ne_zero⟩

/-! ## 1. Concrete depth-one surjective additive `inverseLog : (ZMod 11)ˣ → Fin 5` -/

def u1 : (ZMod 11)ˣ := 1
def u2 : (ZMod 11)ˣ := Units.mkOfMulEqOne 2 6 (by decide)
def u4 : (ZMod 11)ˣ := Units.mkOfMulEqOne 4 3 (by decide)
def u5 : (ZMod 11)ˣ := Units.mkOfMulEqOne 5 9 (by decide)
def u8 : (ZMod 11)ˣ := Units.mkOfMulEqOne 8 7 (by decide)

/-- For `r = 11` (primitive root `g = 2`, `5 ∣ 11 - 1`, `25 ∤ 11 - 1`),
`invLog11 (2^i) = (-i) mod 5`. -/
def invLog11 (a : (ZMod 11)ˣ) : Fin 5 :=
  match a.val.val with
  | 1 | 10 => ⟨0, by decide⟩
  | 2 | 9  => ⟨4, by decide⟩
  | 4 | 7  => ⟨3, by decide⟩
  | 8 | 3  => ⟨2, by decide⟩
  | 5 | 6  => ⟨1, by decide⟩
  | _      => ⟨0, by decide⟩

theorem depth1_11_5 : 5 ∣ 11 - 1 ∧ ¬ 5 ^ 2 ∣ 11 - 1 := by decide

theorem invLog11_surjective : Function.Surjective invLog11 := by
  intro j
  fin_cases j
  · exact ⟨u1, by decide⟩
  · exact ⟨u5, by decide⟩
  · exact ⟨u8, by decide⟩
  · exact ⟨u4, by decide⟩
  · exact ⟨u2, by decide⟩

theorem invLog11_mul : ∀ a b : (ZMod 11)ˣ, invLog11 (a * b) = invLog11 a + invLog11 b := by
  decide

/-! ## 2. Concrete symbol tables: nonzero quadratic moment (`c2 = 1`) and zero-moment nonzero symbol (`projected = X^3`) -/

/-- Nonzero quadratic moment symbol on `(ZMod 11)ˣ`:
supported on `{u1, u5, u8}` with values `(1, -2, 1)`, so
`projected invLog11 symNonzero = 1 - 2(1+X) + (1+X)^2 = X^2`. -/
def symNonzero (a : (ZMod 11)ˣ) : ZMod 5 :=
  match a.val.val with
  | 1 => 1
  | 5 => -2
  | 8 => 1
  | _ => 0

theorem projected_symNonzero :
    projected (q := 5) invLog11 symNonzero = (X : (ZMod 5)[X]) ^ 2 := by
  unfold projected
  have hsub :
      ∑ a : (ZMod 11)ˣ, (1 + X) ^ (invLog11 a).val * C (symNonzero a) =
        ∑ a ∈ ({u1, u5, u8} : Finset (ZMod 11)ˣ),
          (1 + X) ^ (invLog11 a).val * C (symNonzero a) := by
    symm
    apply Finset.sum_subset (Finset.subset_univ _)
    intro a _ ha
    have h0 : symNonzero a = 0 := by revert a ha; decide
    simp [h0]
  rw [hsub]
  have h15 : u1 ≠ u5 := by decide
  have h18 : u1 ≠ u8 := by decide
  have h58 : u5 ≠ u8 := by decide
  rw [Finset.sum_insert (by simp [h15, h18]), Finset.sum_insert (by simp [h58]),
    Finset.sum_singleton]
  have hl1 : (invLog11 u1).val = 0 := by decide
  have hl5 : (invLog11 u5).val = 1 := by decide
  have hl8 : (invLog11 u8).val = 2 := by decide
  have hs1 : symNonzero u1 = 1 := by decide
  have hs5 : symNonzero u5 = -2 := by decide
  have hs8 : symNonzero u8 = 1 := by decide
  rw [hl1, hl5, hl8, hs1, hs5, hs8]
  simp only [pow_zero, pow_one, map_one, map_neg, map_ofNat]
  ring

theorem quadraticMoment_symNonzero :
    quadraticMoment (q := 5) invLog11 symNonzero = 1 := by
  rw [← projected_coeff_two, projected_symNonzero]
  simp

theorem quadraticMoment_symNonzero_ne_zero :
    quadraticMoment (q := 5) invLog11 symNonzero ≠ 0 := by
  rw [quadraticMoment_symNonzero]
  decide

/-- Nonzero symbol with vanishing `c0, c1, c2`:
supported on `{u1, u5, u8, u4}` with values `(-1, 3, -3, 1)`, so
`projected invLog11 symZeroMoment = -1 + 3(1+X) - 3(1+X)^2 + (1+X)^3 = X^3`. -/
def symZeroMoment (a : (ZMod 11)ˣ) : ZMod 5 :=
  match a.val.val with
  | 1 => -1
  | 5 => 3
  | 8 => -3
  | 4 => 1
  | _ => 0

theorem symZeroMoment_ne_zero : symZeroMoment u1 ≠ 0 := by decide

theorem projected_symZeroMoment :
    projected (q := 5) invLog11 symZeroMoment = (X : (ZMod 5)[X]) ^ 3 := by
  unfold projected
  have hsub :
      ∑ a : (ZMod 11)ˣ, (1 + X) ^ (invLog11 a).val * C (symZeroMoment a) =
        ∑ a ∈ ({u1, u5, u8, u4} : Finset (ZMod 11)ˣ),
          (1 + X) ^ (invLog11 a).val * C (symZeroMoment a) := by
    symm
    apply Finset.sum_subset (Finset.subset_univ _)
    intro a _ ha
    have h0 : symZeroMoment a = 0 := by revert a ha; decide
    simp [h0]
  rw [hsub]
  have h15 : u1 ≠ u5 := by decide
  have h18 : u1 ≠ u8 := by decide
  have h14 : u1 ≠ u4 := by decide
  have h58 : u5 ≠ u8 := by decide
  have h54 : u5 ≠ u4 := by decide
  have h84 : u8 ≠ u4 := by decide
  rw [Finset.sum_insert (by simp [h15, h18, h14]),
    Finset.sum_insert (by simp [h58, h54]),
    Finset.sum_insert (by simp [h84]),
    Finset.sum_singleton]
  have hl1 : (invLog11 u1).val = 0 := by decide
  have hl5 : (invLog11 u5).val = 1 := by decide
  have hl8 : (invLog11 u8).val = 2 := by decide
  have hl4 : (invLog11 u4).val = 3 := by decide
  have hs1 : symZeroMoment u1 = -1 := by decide
  have hs5 : symZeroMoment u5 = 3 := by decide
  have hs8 : symZeroMoment u8 = -3 := by decide
  have hs4 : symZeroMoment u4 = 1 := by decide
  rw [hl1, hl5, hl8, hl4, hs1, hs5, hs8, hs4]
  simp only [pow_zero, pow_one, map_one, map_neg, map_ofNat]
  ring

theorem quadraticMoment_symZeroMoment :
    quadraticMoment (q := 5) invLog11 symZeroMoment = 0 := by
  rw [← projected_coeff_two, projected_symZeroMoment]
  simp

/-! ## 3. Concrete tests of `cube_dvd_inversion` (both directions) and all `fittingModCube` matrix regimes -/

theorem cube_dvd_inversion_pos_witness :
    (X : (ZMod 5)[X]) ^ 3 ∣ ((X : (ZMod 5)[X]) ^ 3 + X ^ 4).comp (invVar (ZMod 5)) :=
  (cube_dvd_inversion ((X : (ZMod 5)[X]) ^ 3 + X ^ 4)).mpr ⟨1 + X, by ring⟩

theorem cube_dvd_inversion_neg_witness :
    ¬ (X : (ZMod 5)[X]) ^ 3 ∣ (1 + 2 * X + 3 * (X : (ZMod 5)[X]) ^ 2).comp (invVar (ZMod 5)) := by
  intro h
  have h0 := (cube_dvd_inversion _).mp h
  have hc := X_pow_dvd_iff.mp h0 0 (by decide)
  simp at hc

/-- Branch A: Square `3×3` minimal matrix with nonzero determinant `X^3`. -/
noncomputable def mat3x3 : Matrix (Fin 3) (Fin 3) (ZMod 5)[X] :=
  !![X, X ^ 2, 0; 0, X, X ^ 2; 0, 0, X]

theorem mat3x3_minimal : ∀ i j, (X : (ZMod 5)[X]) ∣ mat3x3 i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> simp [mat3x3]

theorem mat3x3_fitting_le_cube :
    fittingModCube mat3x3 ≤ Ideal.span ({(X : (ZMod 5)[X]) ^ 3} : Set (ZMod 5)[X]) :=
  fitting_le_cube mat3x3 mat3x3_minimal le_rfl

/-- Branch B: Rectangular `3×4` minimal matrix (`m > n`). -/
noncomputable def mat3x4 : Matrix (Fin 3) (Fin 4) (ZMod 5)[X] :=
  !![X, 0, 0, X; 0, X, 0, X ^ 2; 0, 0, X, X]

theorem mat3x4_minimal : ∀ i j, (X : (ZMod 5)[X]) ∣ mat3x4 i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> simp [mat3x4]

theorem mat3x4_fitting_le_cube :
    fittingModCube mat3x4 ≤ Ideal.span ({(X : (ZMod 5)[X]) ^ 3} : Set (ZMod 5)[X]) :=
  fitting_le_cube mat3x4 mat3x4_minimal le_rfl

/-- Branch C1: Underdetermined `3×2` minimal matrix (`0 < m < n`, every column map repeats). -/
noncomputable def mat3x2 : Matrix (Fin 3) (Fin 2) (ZMod 5)[X] :=
  !![X, 0; 0, X; X ^ 2, X]

theorem mat3x2_minimal : ∀ i j, (X : (ZMod 5)[X]) ∣ mat3x2 i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> simp [mat3x2]

theorem mat3x2_fitting_eq_cube :
    fittingModCube mat3x2 = Ideal.span ({(X : (ZMod 5)[X]) ^ 3} : Set (ZMod 5)[X]) := by
  apply le_antisymm (fitting_le_cube mat3x2 mat3x2_minimal le_rfl)
  apply Ideal.span_le.mpr
  intro z hz
  rcases Set.mem_singleton_iff.mp hz with rfl
  exact Ideal.subset_span (Set.mem_insert _ _)

/-- Branch C2: Zero-relation `3×0` minimal matrix (`m = 0 < n`, empty range of minors). -/
def mat3x0 : Matrix (Fin 3) (Fin 0) (ZMod 5)[X] :=
  fun _ j => Fin.elim0 j

theorem mat3x0_minimal : ∀ i j, (X : (ZMod 5)[X]) ∣ mat3x0 i j :=
  fun _ j => Fin.elim0 j

theorem mat3x0_fitting_eq_cube :
    fittingModCube mat3x0 = Ideal.span ({(X : (ZMod 5)[X]) ^ 3} : Set (ZMod 5)[X]) := by
  apply le_antisymm (fitting_le_cube mat3x0 mat3x0_minimal le_rfl)
  apply Ideal.span_le.mpr
  intro z hz
  rcases Set.mem_singleton_iff.mp hz with rfl
  exact Ideal.subset_span (Set.mem_insert _ _)

/-- Branch D: Sharpness boundary `2×2` minimal matrix: `fittingModCube` is NOT `≤ (X^3)`. -/
noncomputable def mat2x2 : Matrix (Fin 2) (Fin 2) (ZMod 5)[X] :=
  !![X, 0; 0, X]

theorem mat2x2_minimal : ∀ i j, (X : (ZMod 5)[X]) ∣ mat2x2 i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> simp [mat2x2]

theorem mat2x2_det_eq : (mat2x2.submatrix id id).det = (X : (ZMod 5)[X]) ^ 2 := by
  change mat2x2.det = X ^ 2
  rw [mat2x2, Matrix.det_fin_two_of]
  ring

theorem mat2x2_not_fitting_le_cube :
    ¬ fittingModCube mat2x2 ≤ Ideal.span ({(X : (ZMod 5)[X]) ^ 3} : Set (ZMod 5)[X]) := by
  intro hle
  have hmem : (X : (ZMod 5)[X]) ^ 2 ∈ fittingModCube mat2x2 := by
    rw [← mat2x2_det_eq]
    exact Ideal.subset_span (Set.mem_insert_of_mem _ ⟨id, rfl⟩)
  have hdvd : (X : (ZMod 5)[X]) ^ 3 ∣ X ^ 2 := Ideal.mem_span_singleton.mp (hle hmem)
  have h2 := X_pow_dvd_iff.mp hdvd 2 (by decide)
  simp at h2

/-! ## 4. Non-vacuous inhabitation of `BullachHonnor.Inputs` across ALL three regimes -/

section InputsWitnesses

variable {E : WeierstrassCurve ℚ}
variable {T : ResidualCoefficients E 5} {δ : T.LocalKummerMaps}
variable {r : RayPrime T} {F : IntermediateField ℚ (AlgebraicClosure ℚ)}

/-- Transport `(ZMod r.prime.val)ˣ ≃* (ZMod 11)ˣ` when `r.prime.val = 11`. -/
def unitsEquiv11 (hr : r.prime.val = 11) : (ZMod r.prime.val)ˣ ≃* (ZMod 11)ˣ :=
  Units.mapEquiv (ZMod.ringEquivCongr hr).toMulEquiv

private theorem projected_transport (hr : r.prime.val = 11) (sym : (ZMod 11)ˣ → ZMod 5) :
    projected (q := 5) (fun a => invLog11 (unitsEquiv11 hr a)) (fun a => sym (unitsEquiv11 hr a)) =
      projected (q := 5) invLog11 sym := by
  unfold projected
  exact Fintype.sum_equiv (unitsEquiv11 hr).toEquiv _ _ (fun _ => rfl)

/-- Branch 1 (Active witness, `generators = 2`, nontrivial `scale = 2 ≠ 1`,
`theta = 3*X^2 + X^3`, `quadraticMoment = 1 ≠ 0`):
proves `normalization` and `bhFitting` unconditionally (without assuming `Hypotheses` false),
then fires `generators_le_two`, `selmer_finrank_le_two`, `kummer_surjective`, `sha_primary_eq_bot`. -/
noncomputable def witnessActive (hr : r.prime.val = 11)
    (restr : T.selmer δ →ₗ[ZMod 5] (Fin 2 → ZMod 5))
    (hInj : Function.Injective restr) :
    Inputs δ r F where
  inverseLog := fun a => invLog11 (unitsEquiv11 hr a)
  logSurjective := invLog11_surjective.comp (unitsEquiv11 hr).surjective
  logMul := fun a b => by
    rw [map_mul, invLog11_mul]
  symbol := fun a => symNonzero (unitsEquiv11 hr a)
  theta := 3 * X ^ 2 + X ^ 3
  scale := Units.mkOfMulEqOne 2 3 (by decide)
  normalization := by
    rw [projected_transport hr symNonzero, projected_symNonzero]
    refine ⟨-2, ?_⟩
    change X ^ 2 - C (2 : ZMod 5) * (3 * X ^ 2 + X ^ 3) = X ^ 3 * -2
    have h2 : C (2 : ZMod 5) = 2 := map_ofNat C 2
    rw [h2]
    have h6 : (2 : (ZMod 5)[X]) * 3 = 1 := by
      simpa only [← map_ofNat C, ← map_mul, map_one] using
        congrArg C (show (2 : ZMod 5) * 3 = 1 by decide)
    calc
      X ^ 2 - 2 * (3 * X ^ 2 + X ^ 3)
          = X ^ 2 - (2 * 3) * X ^ 2 - 2 * X ^ 3 := by ring
      _   = X ^ 2 - 1 * X ^ 2 - 2 * X ^ 3 := by rw [h6]
      _   = X ^ 3 * -2 := by ring
  generators := 2
  relations := 2
  matrix := mat2x2
  minimal := mat2x2_minimal
  restriction := restr
  restrictionInj := fun _ => hInj
  bhFitting := fun _ => by
    have hX2 : (X : (ZMod 5)[X]) ^ 2 ∈ fittingModCube mat2x2 := by
      rw [← mat2x2_det_eq]
      exact Ideal.subset_span (Set.mem_insert_of_mem _ ⟨id, rfl⟩)
    have hX3 : (X : (ZMod 5)[X]) ^ 3 ∈ fittingModCube mat2x2 :=
      Ideal.subset_span (Set.mem_insert _ _)
    have hdecomp :
        ((3 * X ^ 2 + X ^ 3 : (ZMod 5)[X]).comp (invVar (ZMod 5))) =
          3 * X ^ 2 + (3 * X - 6 + (X - 1) ^ 3) * X ^ 3 := by
      simp only [invVar, add_comp, mul_comp, pow_comp, X_comp, ofNat_comp]
      ring
    rw [hdecomp]
    exact Ideal.add_mem _ (Ideal.mul_mem_left _ 3 hX2) (Ideal.mul_mem_left _ _ hX3)

theorem witnessActive_fires_sha_bot [E.IsElliptic] (hr : r.prime.val = 11)
    (restr : T.selmer δ →ₗ[ZMod 5] (Fin 2 → ZMod 5))
    (hInj : Function.Injective restr)
    (hyp : Hypotheses r F) {D : FullPointLocalization E}
    (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod 5) (RationalPointQuotient E 5) = 2) :
    AddCommGroup.primaryComponent D.sha 5 = ⊥ := by
  have hw : quadraticMoment (witnessActive (F := F) hr restr hInj).inverseLog
      (witnessActive (F := F) hr restr hInj).symbol ≠ 0 := by
    rw [← projected_coeff_two]
    change (projected (q := 5) (fun a => invLog11 (unitsEquiv11 hr a))
      (fun a => symNonzero (unitsEquiv11 hr a))).coeff 2 ≠ 0
    rw [projected_transport hr symNonzero, projected_coeff_two]
    exact quadraticMoment_symNonzero_ne_zero
  exact sha_primary_eq_bot (witnessActive hr restr hInj) hyp seq rankTwo hw

/-- Branch 2 (Excess-generator / nontrivial-Sha regime, `generators = 3`, `relations = 3`,
nonzero `symbol`, `projected = X^3`, `scale = 3 ≠ 1`, `theta = 2 * X^3`):
fires `vanishing_of_three` and confirms `c0 = c1 = c2 = 0` without inconsistency. -/
noncomputable def witnessExcess3 (hr : r.prime.val = 11)
    (restr : T.selmer δ →ₗ[ZMod 5] (Fin 3 → ZMod 5))
    (hInj : Function.Injective restr) :
    Inputs δ r F where
  inverseLog := fun a => invLog11 (unitsEquiv11 hr a)
  logSurjective := invLog11_surjective.comp (unitsEquiv11 hr).surjective
  logMul := fun a b => by rw [map_mul, invLog11_mul]
  symbol := fun a => symZeroMoment (unitsEquiv11 hr a)
  theta := 2 * X ^ 3
  scale := Units.mkOfMulEqOne 3 2 (by decide)
  normalization := by
    rw [projected_transport hr symZeroMoment, projected_symZeroMoment]
    refine ⟨0, ?_⟩
    change X ^ 3 - C (3 : ZMod 5) * (2 * X ^ 3) = X ^ 3 * 0
    have h3 : C (3 : ZMod 5) = 3 := map_ofNat C 3
    rw [h3]
    have h6 : (3 : (ZMod 5)[X]) * 2 = 1 := by
      simpa only [← map_ofNat C, ← map_mul, map_one] using
        congrArg C (show (3 : ZMod 5) * 2 = 1 by decide)
    calc
      X ^ 3 - 3 * (2 * X ^ 3) = X ^ 3 - (3 * 2) * X ^ 3 := by ring
      _ = X ^ 3 - 1 * X ^ 3 := by rw [h6]
      _ = X ^ 3 * 0 := by ring
  generators := 3
  relations := 3
  matrix := mat3x3
  minimal := mat3x3_minimal
  restriction := restr
  restrictionInj := fun _ => hInj
  bhFitting := fun _ => by
    have hX3 : (X : (ZMod 5)[X]) ^ 3 ∈ fittingModCube mat3x3 :=
      Ideal.subset_span (Set.mem_insert _ _)
    have hdecomp :
        ((2 * X ^ 3 : (ZMod 5)[X]).comp (invVar (ZMod 5))) =
          (2 * (X - 1) ^ 3) * X ^ 3 := by
      simp only [invVar, mul_comp, pow_comp, X_comp, ofNat_comp]
      ring
    rw [hdecomp]
    exact Ideal.mul_mem_left _ _ hX3

theorem witnessExcess3_vanishes_below_three (hr : r.prime.val = 11)
    (restr : T.selmer δ →ₗ[ZMod 5] (Fin 3 → ZMod 5))
    (hInj : Function.Injective restr)
    (hyp : Hypotheses r F) :
    let b := witnessExcess3 (F := F) hr restr hInj
    (projected b.inverseLog b.symbol).coeff 0 = 0 ∧
    (projected b.inverseLog b.symbol).coeff 1 = 0 ∧
    quadraticMoment b.inverseLog b.symbol = 0 := by
  have hdvd := vanishing_of_three (witnessExcess3 (F := F) hr restr hInj) hyp le_rfl
  refine ⟨X_pow_dvd_iff.mp hdvd 0 (by decide),
    X_pow_dvd_iff.mp hdvd 1 (by decide), ?_⟩
  rw [← projected_coeff_two]
  exact X_pow_dvd_iff.mp hdvd 2 (by decide)

/-- Branch 3 (Zero-moment control with `generators = 2`, mirroring `(389a1, 5, 1831)`):
proves `generators = 2` is consistent with `quadraticMoment = 0` (no converse smuggled). -/
noncomputable def witnessZeroControl (hr : r.prime.val = 11)
    (restr : T.selmer δ →ₗ[ZMod 5] (Fin 2 → ZMod 5))
    (hInj : Function.Injective restr) :
    Inputs δ r F where
  inverseLog := fun a => invLog11 (unitsEquiv11 hr a)
  logSurjective := invLog11_surjective.comp (unitsEquiv11 hr).surjective
  logMul := fun a b => by rw [map_mul, invLog11_mul]
  symbol := fun a => symZeroMoment (unitsEquiv11 hr a)
  theta := 2 * X ^ 3
  scale := Units.mkOfMulEqOne 3 2 (by decide)
  normalization := by
    rw [projected_transport hr symZeroMoment, projected_symZeroMoment]
    refine ⟨0, ?_⟩
    change X ^ 3 - C (3 : ZMod 5) * (2 * X ^ 3) = X ^ 3 * 0
    have h3 : C (3 : ZMod 5) = 3 := map_ofNat C 3
    rw [h3]
    have h6 : (3 : (ZMod 5)[X]) * 2 = 1 := by
      simpa only [← map_ofNat C, ← map_mul, map_one] using
        congrArg C (show (3 : ZMod 5) * 2 = 1 by decide)
    calc
      X ^ 3 - 3 * (2 * X ^ 3) = X ^ 3 - (3 * 2) * X ^ 3 := by ring
      _ = X ^ 3 - 1 * X ^ 3 := by rw [h6]
      _ = X ^ 3 * 0 := by ring
  generators := 2
  relations := 2
  matrix := mat2x2
  minimal := mat2x2_minimal
  restriction := restr
  restrictionInj := fun _ => hInj
  bhFitting := fun _ => by
    have hX3 : (X : (ZMod 5)[X]) ^ 3 ∈ fittingModCube mat2x2 :=
      Ideal.subset_span (Set.mem_insert _ _)
    have hdecomp :
        ((2 * X ^ 3 : (ZMod 5)[X]).comp (invVar (ZMod 5))) =
          (2 * (X - 1) ^ 3) * X ^ 3 := by
      simp only [invVar, mul_comp, pow_comp, X_comp, ofNat_comp]
      ring
    rw [hdecomp]
    exact Ideal.mul_mem_left _ _ hX3

/-- Branch 4: Forgetful map `SplitPrime.toRayPrime` preserves prime and drops depth 2 → depth 1. -/
theorem toRayPrime_preserves_prime (s : SplitPrime T) :
    s.toRayPrime.prime = s.prime ∧ 5 ∣ s.toRayPrime.prime.val - 1 :=
  ⟨rfl, s.toRayPrime.ray⟩

/-- Branch 5 (`c158b10` 6-field `RayPrime`): concrete non-split depth-one ray prime `r = 11`
for `E389` at `q = 5` constructed directly without any splitting hypothesis. -/
def witnessNonSplitRay11 (T389 : ResidualCoefficients RankTwoBSD.Examples.E389 5) :
    RayPrime T389 where
  prime := ⟨11, by decide⟩
  large := by decide
  away := by decide
  goodQ := by
    unfold goodModelAt
    rw [RankTwoBSD.Examples.E389_discriminant]
    simp [RankTwoBSD.Examples.E389]
  goodR := by
    unfold goodModelAt
    rw [RankTwoBSD.Examples.E389_discriminant]
    simp [RankTwoBSD.Examples.E389]
  ray := by decide

theorem witnessNonSplitRay11_prime (T389 : ResidualCoefficients RankTwoBSD.Examples.E389 5) :
    (witnessNonSplitRay11 T389).prime.val = 11 ∧ ¬ 5 ^ 2 ∣ (witnessNonSplitRay11 T389).prime.val - 1 :=
  ⟨rfl, by change ¬ 5 ^ 2 ∣ 11 - 1; decide⟩

end InputsWitnesses

#print axioms invLog11_surjective
#print axioms invLog11_mul
#print axioms projected_symNonzero
#print axioms quadraticMoment_symNonzero_ne_zero
#print axioms projected_symZeroMoment
#print axioms quadraticMoment_symZeroMoment
#print axioms cube_dvd_inversion_pos_witness
#print axioms cube_dvd_inversion_neg_witness
#print axioms mat3x3_fitting_le_cube
#print axioms mat3x4_fitting_le_cube
#print axioms mat3x2_fitting_eq_cube
#print axioms mat3x0_fitting_eq_cube
#print axioms mat2x2_not_fitting_le_cube
#print axioms witnessActive_fires_sha_bot
#print axioms witnessExcess3_vanishes_below_three
#print axioms witnessZeroControl
#print axioms toRayPrime_preserves_prime
#print axioms witnessNonSplitRay11_prime

end GeminiAuditDepth1
