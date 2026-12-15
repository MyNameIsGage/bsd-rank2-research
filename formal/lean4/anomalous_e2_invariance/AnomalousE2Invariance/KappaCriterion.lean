module

public import AnomalousE2Invariance.Theorem41

/-!
# Exact Anomalous-`κ` Criterion (Season 2 Experiment 4)

Machine-checked Lean 4 formalization of the general algebraic and `p`-adic valuation proof
of the anomalous-`κ` criterion from `experiments/anomalous_kappa_anomaly/proof.md`
(independently cross-audited in `synthesis/kappa_anomaly_audit.md`) for arbitrary rank `r ≥ 1`
and anomalous lattice index `ι = 1`:

```text
  v_p(κ) ≥ 1   ↔   v_p(R_γ) ≥ -1  ∨  E(ℚ_p)[p] ≠ 0
```

## Structure of the Proof

1. **Pure Commutative-Ring Expansion (`quadForm_adjugate_of_first_col_approx`):**
   Over any commutative ring `R`, for any symmetric matrix `A : Matrix n n R`,
   index `i0 : n`, scalars `α, π : R`, and vectors `w, u : n → R` satisfying
   `w = α • (A *ᵥ Pi.single i0 1) + π • u`, we prove the exact identity
   `wᵀ adj(A) w = det(A) * (2 α w_{i0} - α² A_{i0, i0}) + π² * uᵀ adj(A) u`.
2. **Isolated Arithmetic Inputs (`AnomalousKappaData`):**
   Packages an `AnomalousE2Data p r` with `ι = 1`, symmetry of the adapted integral Gram
   matrix `G₁(e*)`, the First-Column Lemma (`G₁(e*)_{*,0} ≡ c • w (mod p)` for a nonzero
   `c ∈ (ZMod p)ˣ`), and the local-torsion equivalence (`w₀ ≡ 0 (mod p) ↔ E(ℚ_p)[p] ≠ 0`).
3. **Consequences (all completely proved):**
   * `exact_kappa_identity`: exact `ℤ_[p]` expansion `κ = (p² R_γ) χ + p² (det S)² uᵀ adj(A) u`.
   * `toZMod_chi` & `toZMod_kappaZp`: `χ ≡ w₀ / c (mod p)` and `κ ≡ (p² R_γ) (w₀ / c) (mod p)`.
   * `anomalous_kappa_criterion`: `v_p(κ(e)) ≥ 1 ↔ v_p(R(e)) ≥ -1 ∨ E(ℚ_p)[p] ≠ 0`
     (in `WithTop ℤ`, for every `e ∈ ℤ_[p]`).
   * `nonsplit_val_neg_one_imp_kappa_val_one`: in the nonsplit case, `v_p(R(e)) = -1` forces
     `v_p(κ(e)) = 1` exactly.
   * `both_mechanisms_imp_kappa_val_ge_two`: if `v_p(R(e)) ≥ -1` and `E(ℚ_p)[p] ≠ 0`, then
     `v_p(κ(e)) ≥ 2`.
   * `adapted_leading_part_zero_iff_split` & `leading_part_zero_iff_split`:
     `p² G_e mod p = 0 ↔ E(ℚ_p)[p] ≠ 0` (rank 0 in the split case, rank 1 otherwise).
   * `singular_adjugate_mulVec_w_eq_zero`: when `G₁(e*) mod p` is singular,
     `adj(G₁(e*) mod p) *ᵥ (w mod p) = 0`.
-/

@[expose] public section

namespace AnomalousE2Invariance

open Matrix

section CommRingIdentity

variable {n : Type*} [Fintype n] [DecidableEq n] {R : Type*} [CommRing R]

/-- **Exact adjugate quadratic-form expansion** under a first-column approximation
`w = α • (A *ᵥ e_{i0}) + π • u` for a symmetric matrix `A` over any commutative ring `R`:
`wᵀ adj(A) w = det(A) * (2 α w_{i0} - α² A_{i0,i0}) + π² * uᵀ adj(A) u`. -/
theorem quadForm_adjugate_of_first_col_approx (A : Matrix n n R) (hA : A.IsSymm)
    (i0 : n) (α π : R) (w u : n → R)
    (hw : w = α • (A *ᵥ Pi.single i0 1) + π • u) :
    dotProduct w (A.adjugate *ᵥ w) =
      A.det * (2 * α * w i0 - α ^ 2 * A i0 i0) + π ^ 2 * dotProduct u (A.adjugate *ᵥ u) := by
  let e0 : n → R := Pi.single i0 (1 : R)
  have hAe0_i0 : (A *ᵥ e0) i0 = A i0 i0 := by
    simp [e0, Matrix.mulVec, dotProduct, Pi.single_apply]
  have hw0 : π * u i0 = w i0 - α * A i0 i0 := by
    have h0 := congrFun hw i0
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at h0
    change w i0 = α * (A *ᵥ e0) i0 + π * u i0 at h0
    rw [hAe0_i0] at h0
    linear_combination -h0
  have hadj_Ae0 : A.adjugate *ᵥ (A *ᵥ e0) = A.det • e0 := by
    rw [Matrix.mulVec_mulVec, Matrix.adjugate_mul, Matrix.smul_mulVec, Matrix.one_mulVec]
  have hterm1 : dotProduct (A *ᵥ e0) (A.adjugate *ᵥ (A *ᵥ e0)) = A.det * A i0 i0 := by
    rw [hadj_Ae0, dotProduct_smul, smul_eq_mul]
    have hdot : dotProduct (A *ᵥ e0) e0 = (A *ᵥ e0) i0 := by
      simp [e0, dotProduct, Pi.single_apply]
    rw [hdot, hAe0_i0]
  have hterm2 : dotProduct (A *ᵥ e0) (A.adjugate *ᵥ u) = A.det * u i0 := by
    have hrow : A *ᵥ e0 = e0 ᵥ* A := by
      rw [← Matrix.mulVec_transpose, hA.eq]
    rw [hrow, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, Matrix.mul_adjugate,
      Matrix.vecMul_smul, Matrix.vecMul_one, smul_dotProduct, smul_eq_mul]
    simp [e0, dotProduct, Pi.single_apply]
  have hterm3 : dotProduct u (A.adjugate *ᵥ (A *ᵥ e0)) = A.det * u i0 := by
    rw [hadj_Ae0, dotProduct_smul, smul_eq_mul]
    simp [e0, dotProduct, Pi.single_apply]
  have hexp :
      dotProduct w (A.adjugate *ᵥ w) =
        α ^ 2 * dotProduct (A *ᵥ e0) (A.adjugate *ᵥ (A *ᵥ e0)) +
          α * π * dotProduct (A *ᵥ e0) (A.adjugate *ᵥ u) +
          π * α * dotProduct u (A.adjugate *ᵥ (A *ᵥ e0)) +
          π ^ 2 * dotProduct u (A.adjugate *ᵥ u) := by
    rw [hw]
    change dotProduct (α • (A *ᵥ e0) + π • u) (A.adjugate *ᵥ (α • (A *ᵥ e0) + π • u)) = _
    rw [Matrix.mulVec_add, Matrix.mulVec_smul, Matrix.mulVec_smul,
      add_dotProduct, dotProduct_add, dotProduct_add,
      smul_dotProduct, smul_dotProduct, smul_dotProduct, smul_dotProduct,
      dotProduct_smul, dotProduct_smul, dotProduct_smul, dotProduct_smul]
    simp only [smul_eq_mul]
    ring
  rw [hexp, hterm1, hterm2, hterm3]
  calc
    α ^ 2 * (A.det * A i0 i0) + α * π * (A.det * u i0) + π * α * (A.det * u i0) +
        π ^ 2 * dotProduct u (A.adjugate *ᵥ u)
        = A.det * (α ^ 2 * A i0 i0 + 2 * α * (π * u i0)) +
            π ^ 2 * dotProduct u (A.adjugate *ᵥ u) := by ring
    _ = A.det * (α ^ 2 * A i0 i0 + 2 * α * (w i0 - α * A i0 i0)) +
            π ^ 2 * dotProduct u (A.adjugate *ᵥ u) := by rw [hw0]
    _ = A.det * (2 * α * w i0 - α ^ 2 * A i0 i0) +
            π ^ 2 * dotProduct u (A.adjugate *ᵥ u) := by ring

/-- If column `i0` of `A` equals `c • w` with `c` a unit and `det A = 0`, then
`adj(A) *ᵥ w = 0`. -/
theorem adjugate_mulVec_eq_zero_of_col_eq_unit_smul (A : Matrix n n R) (i0 : n)
    {c : R} (hc : IsUnit c) (w : n → R)
    (hcol : A *ᵥ Pi.single i0 1 = c • w) (hdet : A.det = 0) :
    A.adjugate *ᵥ w = 0 := by
  have hcw : c • (A.adjugate *ᵥ w) = 0 := by
    rw [← Matrix.mulVec_smul, ← hcol, Matrix.mulVec_mulVec, Matrix.adjugate_mul, hdet,
      zero_smul, Matrix.zero_mulVec]
  ext i
  have hi := congrFun hcw i
  simp only [Pi.smul_apply, smul_eq_mul, Pi.zero_apply] at hi ⊢
  exact (hc.mul_right_eq_zero).mp hi

end CommRingIdentity

noncomputable section

/-- Bundled hypotheses for the exact anomalous-`κ` criterion at an anomalous good ordinary
prime `p ≥ 5` (`ι = 1`) in arbitrary rank `r ≥ 1`.

In addition to `AnomalousE2Data p r`, this isolates the two arithmetic inputs from
`experiments/anomalous_kappa_anomaly/proof.md`:
* `hFirstCol`: the First-Column Lemma `(G₁(e*))_{*,0} ≡ c • w (mod p)` with `c ∈ (ZMod p)ˣ`
  (proved from the Miller rational function and Mazur–Tate height polarization);
* `hSplit_iff`: the local-torsion criterion `w₀ ≡ 0 (mod p) ↔ E(ℚ_p)[p] ≠ 0`. -/
structure AnomalousKappaData (p : ℕ) [Fact p.Prime] (r : ℕ) [NeZero r] where
  /-- Underlying Theorem 4.1 data (`p ≥ 5`, rank `r ≥ 1`, adapted basis `S, G₁, w`). -/
  data : AnomalousE2Data p r
  /-- Anomalous lattice index `ι = 1`. -/
  hiota : data.iota = 1
  /-- Distinguished evaluation point `e* ∈ ℤ_[p]` (e.g. Katz's canonical `E₂(E, ω)`). -/
  eStar : ℤ_[p]
  /-- Symmetry of the integral height Gram matrix `G₁(e*)`. -/
  hG1_symm : (data.G1 eStar).IsSymm
  /-- Nonzero mod-`p` proportionality scalar `c ∈ (ZMod p)ˣ` from the First-Column Lemma. -/
  c : (ZMod p)ˣ
  /-- First-Column Lemma: column `0` of `G₁(e*) mod p` equals `c • (w mod p)`. -/
  hFirstCol :
    ((data.G1 eStar).map PadicInt.toZMod) *ᵥ
        Pi.single (⟨0, Nat.pos_of_ne_zero (NeZero.ne r)⟩ : Fin r) (1 : ZMod p) =
      (c : ZMod p) • (PadicInt.toZMod ∘ data.w)
  /-- Abstract proposition encoding `E(ℚ_p)[p] ≠ 0` (the local split case). -/
  hasLocalPTorsion : Prop
  /-- Local-torsion equivalence: `w₀ ≡ 0 (mod p) ↔ E(ℚ_p)[p] ≠ 0`. -/
  hSplit_iff :
    PadicInt.toZMod (data.w ⟨0, Nat.pos_of_ne_zero (NeZero.ne r)⟩) = 0 ↔ hasLocalPTorsion

namespace AnomalousKappaData

variable {p : ℕ} [hp : Fact p.Prime] {r : ℕ} [NeZero r]

/-- Distinguished pivot index `0 : Fin r` corresponding to `p f₁ ∈ ℒ₁`. -/
abbrev i0 : Fin r := ⟨0, Nat.pos_of_ne_zero (NeZero.ne r)⟩

variable (K : AnomalousKappaData p r)

/-- Integral Gram matrix `A = G₁(e*) ∈ M_r(ℤ_[p])`. -/
def A : Matrix (Fin r) (Fin r) ℤ_[p] := K.data.G1 K.eStar

/-- Integral `ℤ_[p]` representative of `κ(e)` at `ι = 1`:
`kappaZp e = det(S)² * wᵀ adj(G₁(e)) w`. -/
def kappaZp (e : ℤ_[p]) : ℤ_[p] :=
  K.data.S.det ^ 2 * dotProduct K.data.w ((K.data.G1 e).adjugate *ᵥ K.data.w)

lemma coe_kappaZp (e : ℤ_[p]) : (K.kappaZp e : ℚ_[p]) = K.data.kappa e := by
  have hk := K.data.kappa_eq_pow_mul_zp e
  rw [K.hiota] at hk
  simpa [kappaZp] using hk.symm

/-- Lift of `c⁻¹ ∈ (ZMod p)ˣ` to a `p`-adic unit `α ∈ ℤ_[p]ˣ`. -/
lemma exists_alpha_unit :
    ∃ α : ℤ_[p]ˣ, PadicInt.toZMod (α : ℤ_[p]) = ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) := by
  obtain ⟨a, ha⟩ := ZMod.ringHom_surjective (PadicInt.toZMod (p := p)) ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p)
  have hunit : IsUnit a := by
    rw [← IsLocalRing.notMem_maximalIdeal, ← PadicInt.ker_toZMod, RingHom.mem_ker, ha]
    exact K.c⁻¹.ne_zero
  refine ⟨hunit.unit, ?_⟩
  rw [hunit.unit_spec]
  exact ha

/-- Chosen unit lift `α ∈ ℤ_[p]ˣ` of `c⁻¹ ∈ (ZMod p)ˣ`. -/
def alpha : ℤ_[p]ˣ := Classical.choose K.exists_alpha_unit

lemma toZMod_alpha :
    PadicInt.toZMod (K.alpha : ℤ_[p]) = ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) :=
  Classical.choose_spec K.exists_alpha_unit

/-- Existence of the error vector `u ∈ ℤ_[p]^r` satisfying `w = α • (A *ᵥ e₀) + p • u`. -/
lemma exists_u_vec :
    ∃ u : Fin r → ℤ_[p],
      K.data.w = (K.alpha : ℤ_[p]) • (K.A *ᵥ Pi.single (i0 (r := r)) 1) + (p : ℤ_[p]) • u := by
  have hcol_entry : ∀ i : Fin r,
      PadicInt.toZMod (K.A i (i0 (r := r))) = (K.c : ZMod p) * PadicInt.toZMod (K.data.w i) := by
    intro i
    have hi := congrFun K.hFirstCol i
    simpa [A, i0, Matrix.mulVec, dotProduct, Pi.single_apply] using hi
  have hex : ∀ i : Fin r,
      ∃ ui : ℤ_[p], K.data.w i - (K.alpha : ℤ_[p]) * (K.A *ᵥ Pi.single (i0 (r := r)) 1) i =
        (p : ℤ_[p]) * ui := by
    intro i
    have hAe0_i : (K.A *ᵥ Pi.single (i0 (r := r)) 1) i = K.A i (i0 (r := r)) := by
      simp [Matrix.mulVec, dotProduct, Pi.single_apply]
    have hker : K.data.w i - (K.alpha : ℤ_[p]) * (K.A *ᵥ Pi.single (i0 (r := r)) 1) i ∈
        RingHom.ker (PadicInt.toZMod (p := p)) := by
      rw [RingHom.mem_ker, map_sub, map_mul, hAe0_i, K.toZMod_alpha, hcol_entry i, ← mul_assoc]
      have hcinv : ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * (K.c : ZMod p) = 1 := K.c.inv_mul
      rw [hcinv, one_mul, sub_self]
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    exact hker
  choose u hu using hex
  refine ⟨u, ?_⟩
  funext i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  linear_combination hu i

/-- Error vector `u ∈ ℤ_[p]^r` with `w = α • (A *ᵥ e₀) + p • u`. -/
def uVec : Fin r → ℤ_[p] := Classical.choose K.exists_u_vec

lemma w_eq_alpha_col_add_p_u :
    K.data.w = (K.alpha : ℤ_[p]) • (K.A *ᵥ Pi.single (i0 (r := r)) 1) + (p : ℤ_[p]) • K.uVec :=
  Classical.choose_spec K.exists_u_vec

/-- Scalar `χ = 2 α w₀ - α² A₀₀ ∈ ℤ_[p]` in Astra's exact identity. -/
def chi : ℤ_[p] :=
  2 * (K.alpha : ℤ_[p]) * K.data.w (i0 (r := r)) -
    (K.alpha : ℤ_[p]) ^ 2 * K.A (i0 (r := r)) (i0 (r := r))

/-! ### Exact Expansion Identity and Mod-`p` Reductions -/

/-- **Exact `ℤ_[p]` expansion of `κ`:**
`kappaZp e* = scaledReg e* * χ + p² * (det S)² * (uᵀ adj(A) u)`. -/
theorem exact_kappaZp_identity :
    K.kappaZp K.eStar =
      K.data.scaledReg K.eStar * K.chi +
        (p : ℤ_[p]) ^ 2 * (K.data.S.det ^ 2 * dotProduct K.uVec (K.A.adjugate *ᵥ K.uVec)) := by
  have hcore :=
    quadForm_adjugate_of_first_col_approx K.A K.hG1_symm (i0 (r := r)) (K.alpha : ℤ_[p]) (p : ℤ_[p])
      K.data.w K.uVec K.w_eq_alpha_col_add_p_u
  change K.data.S.det ^ 2 * dotProduct K.data.w (K.A.adjugate *ᵥ K.data.w) =
    K.data.S.det ^ 2 * K.A.det * K.chi +
      (p : ℤ_[p]) ^ 2 * (K.data.S.det ^ 2 * dotProduct K.uVec (K.A.adjugate *ᵥ K.uVec))
  rw [hcore]
  unfold chi
  ring

/-- **Exact `ℚ_[p]` expansion of `κ(e)`** (for any `e ∈ ℤ_[p]`, using `e`-independence of `κ`). -/
theorem exact_kappa_identity (e : ℤ_[p]) :
    K.data.kappa e =
      ((K.data.scaledReg K.eStar * K.chi +
        (p : ℤ_[p]) ^ 2 * (K.data.S.det ^ 2 * dotProduct K.uVec (K.A.adjugate *ᵥ K.uVec)) : ℤ_[p]) :
        ℚ_[p]) := by
  rw [K.data.kappa_const K.eStar e, ← K.coe_kappaZp K.eStar, K.exact_kappaZp_identity]

/-- First-entry reduction from the First-Column Lemma: `A₀₀ ≡ c * w₀ (mod p)`. -/
lemma toZMod_A00 :
    PadicInt.toZMod (K.A (i0 (r := r)) (i0 (r := r))) =
      (K.c : ZMod p) * PadicInt.toZMod (K.data.w (i0 (r := r))) := by
  have h0 := congrFun K.hFirstCol (i0 (r := r))
  simpa [A, i0, Matrix.mulVec, dotProduct, Pi.single_apply] using h0

/-- Mod-`p` reduction of `χ`: `χ ≡ c⁻¹ * w₀ (mod p)`. -/
theorem toZMod_chi :
    PadicInt.toZMod K.chi =
      ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * PadicInt.toZMod (K.data.w (i0 (r := r))) := by
  unfold chi
  rw [map_sub, map_mul, map_mul, map_mul, map_pow, K.toZMod_alpha, K.toZMod_A00]
  have hcinv : ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * (K.c : ZMod p) = 1 := K.c.inv_mul
  calc
    (PadicInt.toZMod (2 : ℤ_[p])) * ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) *
          PadicInt.toZMod (K.data.w (i0 (r := r))) -
        ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) ^ 2 *
          ((K.c : ZMod p) * PadicInt.toZMod (K.data.w (i0 (r := r))))
        = (2 : ZMod p) * ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) *
            PadicInt.toZMod (K.data.w (i0 (r := r))) -
            ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) *
              (((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * (K.c : ZMod p)) *
              PadicInt.toZMod (K.data.w (i0 (r := r))) := by
          have h2 : PadicInt.toZMod (2 : ℤ_[p]) = (2 : ZMod p) := map_ofNat _ 2
          rw [h2]
          ring
    _ = ((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * PadicInt.toZMod (K.data.w (i0 (r := r))) := by
          rw [hcinv]
          ring

/-- Mod-`p` product formula for `κ`:
`κ mod p = (p² R(e) mod p) * (c⁻¹ * (w₀ mod p))` for every `e ∈ ℤ_[p]`. -/
theorem toZMod_kappaZp (e : ℤ_[p]) :
    PadicInt.toZMod (K.kappaZp e) =
      PadicInt.toZMod (K.data.scaledReg e) *
        (((K.c⁻¹ : (ZMod p)ˣ) : ZMod p) * PadicInt.toZMod (K.data.w (i0 (r := r)))) := by
  have hk_eq : K.kappaZp e = K.kappaZp K.eStar := by
    apply PadicInt.ext
    rw [K.coe_kappaZp e, K.coe_kappaZp K.eStar, K.data.kappa_const K.eStar e]
  have hd_eq : PadicInt.toZMod (K.data.scaledReg e) = PadicInt.toZMod (K.data.scaledReg K.eStar) :=
    K.data.anomalous_leading_digit_invariant K.hiota K.eStar e
  rw [hk_eq, hd_eq, K.exact_kappaZp_identity, map_add, map_mul, map_mul, map_pow, map_natCast,
    ZMod.natCast_self, zero_pow (by decide), zero_mul, add_zero, K.toZMod_chi]

/-! ### Valuation Characterization Helpers -/

lemma addValuation_reg_ge_neg_one_iff (e : ℤ_[p]) :
    ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.R e) ↔
      PadicInt.toZMod (K.data.scaledReg e) = 0 := by
  rw [← inPowZp_iff_addValuation_ge (-1 : ℤ) (K.data.R e)]
  have hscaled := K.data.pow_mul_reg_eq_scaledReg e
  rw [K.hiota] at hscaled
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  constructor
  · rintro ⟨a, ha⟩
    have hEq : K.data.scaledReg e = (p : ℤ_[p]) * a := by
      apply PadicInt.ext
      rw [← hscaled, ha, PadicInt.coe_mul, PadicInt.coe_natCast]
      calc
        (p : ℚ_[p]) ^ (2 * 1) * ((p : ℚ_[p]) ^ (-1 : ℤ) * (a : ℚ_[p]))
            = ((p : ℚ_[p]) ^ (2 : ℤ) * (p : ℚ_[p]) ^ (-1 : ℤ)) * (a : ℚ_[p]) := by
              rw [mul_one, zpow_ofNat]
              ring
        _ = (p : ℚ_[p]) * (a : ℚ_[p]) := by
              rw [← zpow_add₀ hp_ne]
              norm_num
    rw [hEq, map_mul, map_natCast, ZMod.natCast_self, zero_mul]
  · intro hz
    have hker : K.data.scaledReg e ∈ RingHom.ker (PadicInt.toZMod (p := p)) := hz
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    obtain ⟨a, ha⟩ := hker
    refine ⟨a, ?_⟩
    have h2 : (p : ℚ_[p]) ^ 2 * K.data.R e = (p : ℚ_[p]) * (a : ℚ_[p]) := by
      have hscaled' : (p : ℚ_[p]) ^ 2 * K.data.R e = (K.data.scaledReg e : ℚ_[p]) := by
        simpa using hscaled
      rw [hscaled', ha, PadicInt.coe_mul, PadicInt.coe_natCast]
    calc
      K.data.R e = ((p : ℚ_[p]) ^ 2)⁻¹ * ((p : ℚ_[p]) ^ 2 * K.data.R e) := by
            rw [inv_mul_cancel_left₀ (pow_ne_zero 2 hp_ne)]
      _ = ((p : ℚ_[p]) ^ 2)⁻¹ * ((p : ℚ_[p]) * (a : ℚ_[p])) := by rw [h2]
      _ = ((p : ℚ_[p]) ^ (-2 : ℤ) * (p : ℚ_[p]) ^ (1 : ℤ)) * (a : ℚ_[p]) := by
            rw [zpow_neg, zpow_ofNat, zpow_one]
            ring
      _ = (p : ℚ_[p]) ^ (-1 : ℤ) * (a : ℚ_[p]) := by
            rw [← zpow_add₀ hp_ne]
            norm_num

lemma addValuation_kappa_ge_one_iff (e : ℤ_[p]) :
    ((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.kappa e) ↔
      PadicInt.toZMod (K.kappaZp e) = 0 := by
  rw [← inPowZp_iff_addValuation_ge (1 : ℤ) (K.data.kappa e), ← K.coe_kappaZp e]
  constructor
  · rintro ⟨a, ha⟩
    have hEq : K.kappaZp e = (p : ℤ_[p]) * a := by
      apply PadicInt.ext
      simpa [zpow_one, PadicInt.coe_mul, PadicInt.coe_natCast] using ha
    rw [hEq, map_mul, map_natCast, ZMod.natCast_self, zero_mul]
  · intro hz
    have hker : K.kappaZp e ∈ RingHom.ker (PadicInt.toZMod (p := p)) := hz
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    obtain ⟨a, ha⟩ := hker
    refine ⟨a, ?_⟩
    rw [ha, PadicInt.coe_mul, PadicInt.coe_natCast, zpow_one]

/-! ### Main Theorem: The Exact Anomalous-`κ` Criterion -/

/-- **Main Theorem (Exact Anomalous-`κ` Criterion, conditional on `hFirstCol` and `hSplit_iff`):**
For every `e ∈ ℤ_[p]`,
`v_p(κ(e)) ≥ 1  ↔  v_p(R(e)) ≥ -1  ∨  E(ℚ_p)[p] ≠ 0`.
See `FirstColumnInputs.anomalous_kappa_criterion` in `FirstColumnLemma.lean` for the
self-contained version that proves both `hFirstCol` and `hSplit_iff`. -/
theorem anomalous_kappa_criterion (e : ℤ_[p]) :
    ((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.kappa e) ↔
      ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.R e) ∨ K.hasLocalPTorsion := by
  rw [K.addValuation_kappa_ge_one_iff e, K.addValuation_reg_ge_neg_one_iff e,
    K.toZMod_kappaZp e, mul_eq_zero, ← K.hSplit_iff]
  have hcinv_unit : IsUnit (((K.c⁻¹ : (ZMod p)ˣ) : ZMod p)) := Units.isUnit K.c⁻¹
  rw [hcinv_unit.mul_right_eq_zero]

/-- **Exact Valuation-One Theorem (Nonsplit Case):**
If `E(ℚ_p)[p] = 0` (`¬ K.hasLocalPTorsion`) and `v_p(R(e)) = -1`, then `v_p(κ(e)) = 1`
(and in particular `κ(e) ≠ 0` and `(κ(e)).valuation = 1`). -/
theorem nonsplit_val_neg_one_imp_kappa_val_one (e : ℤ_[p])
    (hnonsplit : ¬ K.hasLocalPTorsion)
    (hR : Padic.addValuation (K.data.R e) = ((-1 : ℤ) : WithTop ℤ)) :
    Padic.addValuation (K.data.kappa e) = ((1 : ℤ) : WithTop ℤ) := by
  have hR_star : Padic.addValuation (K.data.R K.eStar) = ((-1 : ℤ) : WithTop ℤ) := by
    have hle1 : ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.R K.eStar) := by
      rw [K.addValuation_reg_ge_neg_one_iff K.eStar,
        ← K.data.anomalous_leading_digit_invariant K.hiota K.eStar e,
        ← K.addValuation_reg_ge_neg_one_iff e, hR]
    -- Since `v_p(κ) ≥ 1`, `anomalous_extra_vanishing_shift` with `k = 0` gives `R(e) - R(e*) ∈ ℤ_[p]`.
    have hvan : PadicInt.toZMod (dotProduct K.data.w ((K.data.G1 K.eStar).adjugate *ᵥ K.data.w)) = 0 := by
      have hk1 : ((1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.kappa K.eStar) := by
        rw [K.anomalous_kappa_criterion K.eStar]
        exact Or.inl hle1
      obtain ⟨c, hc⟩ := (inPowZp_iff_addValuation_ge 1 _).mpr hk1
      rw [← K.data.anomalous_kappa_dvd_p_iff K.hiota K.eStar]
      exact ⟨c, by simpa [zpow_one] using hc⟩
    obtain ⟨c0, hc0⟩ :=
      K.data.anomalous_extra_vanishing_shift K.hiota K.eStar (e - K.eStar)
        (by simp : (p : ℤ_[p]) ^ 0 ∣ (e - K.eStar)) hvan
    have heq : K.eStar + (e - K.eStar) = e := by ring
    rw [heq, pow_zero, one_mul] at hc0
    have hdiff_ge0 : ((0 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.R e - K.data.R K.eStar) := by
      rw [← inPowZp_iff_addValuation_ge 0]
      exact ⟨c0, by simpa using hc0⟩
    have hRe_star_eq : K.data.R K.eStar = K.data.R e - (K.data.R e - K.data.R K.eStar) := by ring
    have hlt : Padic.addValuation (K.data.R e) < Padic.addValuation (K.data.R e - K.data.R K.eStar) := by
      rw [hR]
      exact lt_of_lt_of_le (WithTop.coe_lt_coe.mpr (by decide : (-1 : ℤ) < 0)) hdiff_ge0
    have hsub_val :
        Padic.addValuation (K.data.R e - (K.data.R e - K.data.R K.eStar)) =
          Padic.addValuation (K.data.R e) := by
      have hneg : Padic.addValuation (-(K.data.R e - K.data.R K.eStar)) =
          Padic.addValuation (K.data.R e - K.data.R K.eStar) := by
        simp only [AddValuation.map_neg]
      rw [sub_eq_add_neg]
      apply le_antisymm
      · by_contra hgt
        push Not at hgt
        have h1 : Padic.addValuation (K.data.R e) =
            Padic.addValuation ((K.data.R e + -(K.data.R e - K.data.R K.eStar)) +
              (K.data.R e - K.data.R K.eStar)) := by ring_nf
        have hmin := (Padic.addValuation (p := p)).map_add
          (K.data.R e + -(K.data.R e - K.data.R K.eStar)) (K.data.R e - K.data.R K.eStar)
        rw [← h1] at hmin
        have hlt_min : Padic.addValuation (K.data.R e) <
            min (Padic.addValuation (K.data.R e + -(K.data.R e - K.data.R K.eStar)))
              (Padic.addValuation (K.data.R e - K.data.R K.eStar)) := lt_min hgt hlt
        exact not_le_of_gt hlt_min hmin
      · calc
          Padic.addValuation (K.data.R e)
              = min (Padic.addValuation (K.data.R e))
                  (Padic.addValuation (-(K.data.R e - K.data.R K.eStar))) := by
                rw [hneg, min_eq_left hlt.le]
          _ ≤ Padic.addValuation (K.data.R e + -(K.data.R e - K.data.R K.eStar)) :=
                (Padic.addValuation (p := p)).map_add _ _
    rw [hRe_star_eq, hsub_val, hR]
  -- Now extract `d_reg = p * u_d` with `u_d` a unit in `ℤ_[p]`.
  have hscaled_star := K.data.pow_mul_reg_eq_scaledReg K.eStar
  rw [K.hiota, mul_one] at hscaled_star
  have hd_val : Padic.addValuation (K.data.scaledReg K.eStar : ℚ_[p]) = ((1 : ℤ) : WithTop ℤ) := by
    rw [← hscaled_star, AddValuation.map_mul, AddValuation.map_pow, hR_star]
    have hp_val : Padic.addValuation (p : ℚ_[p]) = ((1 : ℤ) : WithTop ℤ) := by
      rw [Padic.addValuation.apply padic_p_ne_zero, Padic.valuation_p]
    rw [hp_val]
    rfl
  have hd_dvd : (p : ℤ_[p]) ∣ K.data.scaledReg K.eStar := by
    have hker : K.data.scaledReg K.eStar ∈ RingHom.ker (PadicInt.toZMod (p := p)) := by
      rw [RingHom.mem_ker, ← K.addValuation_reg_ge_neg_one_iff K.eStar, hR_star]
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    exact hker
  obtain ⟨ud, hud⟩ := hd_dvd
  have hud_ne_zero_mod_p : PadicInt.toZMod ud ≠ 0 := by
    intro h0
    have hker : ud ∈ RingHom.ker (PadicInt.toZMod (p := p)) := h0
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
    obtain ⟨q, hq⟩ := hker
    have hge2 : ((2 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.scaledReg K.eStar : ℚ_[p]) := by
      rw [← inPowZp_iff_addValuation_ge 2]
      refine ⟨q, ?_⟩
      rw [hud, hq]
      push_cast
      rw [zpow_ofNat]
      ring
    rw [hd_val] at hge2
    exact absurd (WithTop.coe_le_coe.mp hge2) (by decide)
  have hchi_ne_zero_mod_p : PadicInt.toZMod K.chi ≠ 0 := by
    rw [K.toZMod_chi]
    have hw0_ne : PadicInt.toZMod (K.data.w (i0 (r := r))) ≠ 0 := mt K.hSplit_iff.mp hnonsplit
    exact mul_ne_zero K.c⁻¹.ne_zero hw0_ne
  -- Factor `kappaZp e* = p * v` where `v ≡ ud * chi ≠ 0 (mod p)`, hence `v` is a unit!
  let v : ℤ_[p] :=
    ud * K.chi + (p : ℤ_[p]) * (K.data.S.det ^ 2 * dotProduct K.uVec (K.A.adjugate *ᵥ K.uVec))
  have hk_fac : K.kappaZp K.eStar = (p : ℤ_[p]) * v := by
    rw [K.exact_kappaZp_identity, hud]
    dsimp [v]
    ring
  have hv_mod_p : PadicInt.toZMod v ≠ 0 := by
    have hv_eq : PadicInt.toZMod v = PadicInt.toZMod ud * PadicInt.toZMod K.chi := by
      dsimp [v]
      rw [map_add, map_mul, map_mul, map_natCast, ZMod.natCast_self, zero_mul, add_zero]
    rw [hv_eq]
    exact mul_ne_zero hud_ne_zero_mod_p hchi_ne_zero_mod_p
  have hv_unit : IsUnit v := by
    rw [← IsLocalRing.notMem_maximalIdeal, ← PadicInt.ker_toZMod, RingHom.mem_ker]
    exact hv_mod_p
  have hv_norm : ‖(v : ℚ_[p])‖ = 1 := by
    rw [← PadicInt.norm_def]
    exact PadicInt.isUnit_iff.mp hv_unit
  have hv_ne : (v : ℚ_[p]) ≠ 0 := by
    intro h0
    rw [h0, norm_zero] at hv_norm
    exact zero_ne_one hv_norm
  have hv_val : (v : ℚ_[p]).valuation = 0 := by
    have h1 := Padic.norm_eq_zpow_neg_valuation hv_ne
    rw [hv_norm] at h1
    have h1p : (1 : ℝ) < (p : ℝ) := by exact_mod_cast hp.out.one_lt
    have h0 := (zpow_right_strictMono₀ h1p).injective (h1.symm.trans (zpow_zero (p : ℝ)).symm)
    omega
  rw [K.data.kappa_const K.eStar e, ← K.coe_kappaZp K.eStar, hk_fac, PadicInt.coe_mul,
    PadicInt.coe_natCast, AddValuation.map_mul, Padic.addValuation.apply padic_p_ne_zero,
    Padic.valuation_p, Padic.addValuation.apply hv_ne, hv_val]
  rfl

/-- **Double-mechanism theorem:** If both `v_p(R(e)) ≥ -1` and `E(ℚ_p)[p] ≠ 0`, then
`v_p(κ(e)) ≥ 2`. -/
theorem both_mechanisms_imp_kappa_val_ge_two (e : ℤ_[p])
    (hR : ((-1 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.R e))
    (hsplit : K.hasLocalPTorsion) :
    ((2 : ℤ) : WithTop ℤ) ≤ Padic.addValuation (K.data.kappa e) := by
  have hd_zero : PadicInt.toZMod (K.data.scaledReg K.eStar) = 0 := by
    rw [← K.data.anomalous_leading_digit_invariant K.hiota K.eStar e,
      ← K.addValuation_reg_ge_neg_one_iff e]
    exact hR
  have hchi_zero : PadicInt.toZMod K.chi = 0 := by
    rw [K.toZMod_chi, K.hSplit_iff.mpr hsplit, mul_zero]
  have hd_dvd : (p : ℤ_[p]) ∣ K.data.scaledReg K.eStar := by
    have hker : K.data.scaledReg K.eStar ∈ RingHom.ker (PadicInt.toZMod (p := p)) := hd_zero
    rwa [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
  have hchi_dvd : (p : ℤ_[p]) ∣ K.chi := by
    have hker : K.chi ∈ RingHom.ker (PadicInt.toZMod (p := p)) := hchi_zero
    rwa [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton] at hker
  obtain ⟨qd, hqd⟩ := hd_dvd
  obtain ⟨qc, hqc⟩ := hchi_dvd
  rw [← inPowZp_iff_addValuation_ge 2, K.exact_kappa_identity e, hqd, hqc]
  refine ⟨qd * qc + K.data.S.det ^ 2 * dotProduct K.uVec (K.A.adjugate *ᵥ K.uVec), ?_⟩
  push_cast
  rw [zpow_ofNat]
  ring

/-! ### Leading-Part Rank Dichotomy & Singular Adjugate Annihilation -/

/-- **Leading-part rank dichotomy (adapted basis `f`):**
`p² G_f(e*) mod p = 0` (rank 0) if and only if `E(ℚ_p)[p] ≠ 0` (split case);
otherwise it is a nonzero rank-one matrix `(A₀₀ mod p) • E₀₀`. -/
theorem adapted_leading_part_zero_iff_split :
    (K.data.scaledGfZp K.eStar).map PadicInt.toZMod = 0 ↔ K.hasLocalPTorsion := by
  have hrank1 := K.data.adapted_scaled_gram_mod_p_rank_one K.hiota K.eStar
  dsimp only at hrank1
  change (K.data.scaledGfZp K.eStar).map PadicInt.toZMod =
      PadicInt.toZMod (K.A (i0 (r := r)) (i0 (r := r))) •
        Matrix.vecMulVec (Pi.single (i0 (r := r)) (1 : ZMod p))
          (Pi.single (i0 (r := r)) (1 : ZMod p)) at hrank1
  rw [hrank1, ← K.hSplit_iff]
  constructor
  · intro h0
    have h00 := congrArg (fun M => M (i0 (r := r)) (i0 (r := r))) h0
    simp only [Matrix.smul_apply, Matrix.vecMulVec_apply, Pi.single_eq_same, mul_one,
      smul_eq_mul, Matrix.zero_apply] at h00
    rw [K.toZMod_A00] at h00
    exact ((Units.isUnit K.c).mul_right_eq_zero).mp h00
  · intro hw0
    rw [K.toZMod_A00, hw0, mul_zero, zero_smul]

/-- **Leading-part rank dichotomy (original basis `P`):**
`p² G_{e*} mod p = 0` if and only if `E(ℚ_p)[p] ≠ 0`. -/
theorem leading_part_zero_iff_split :
    (K.data.scaledGramZp K.eStar).map PadicInt.toZMod = 0 ↔ K.hasLocalPTorsion := by
  rw [← K.adapted_leading_part_zero_iff_split]
  let Sbar : Matrix (Fin r) (Fin r) (ZMod p) := K.data.S.map PadicInt.toZMod
  have hSbar_unit : IsUnit Sbar.det := by
    have hdet : Sbar.det = PadicInt.toZMod K.data.S.det := by
      simpa [Sbar, RingHom.mapMatrix_apply] using (PadicInt.toZMod.map_det K.data.S).symm
    rw [hdet]
    exact K.data.hS_unit.map PadicInt.toZMod
  have hSbarT_unit : IsUnit Sbarᵀ.det := by
    rw [Matrix.det_transpose]
    exact hSbar_unit
  have hcongr :
      (K.data.scaledGramZp K.eStar).map PadicInt.toZMod =
        Sbarᵀ * (K.data.scaledGfZp K.eStar).map PadicInt.toZMod * Sbar := by
    have hmul : ∀ X Y : Matrix (Fin r) (Fin r) ℤ_[p],
        (X * Y).map PadicInt.toZMod = X.map PadicInt.toZMod * Y.map PadicInt.toZMod := fun X Y => by
      simp
    have htr : (K.data.Sᵀ).map PadicInt.toZMod = Sbarᵀ := by ext i j; rfl
    change (K.data.Sᵀ * K.data.scaledGfZp K.eStar * K.data.S).map PadicInt.toZMod = _
    rw [hmul, hmul, htr]
  rw [hcongr]
  constructor
  · intro h0
    let uS : (ZMod p)ˣ := hSbar_unit.unit
    let uST : (ZMod p)ˣ := hSbarT_unit.unit
    let Sinv : Matrix (Fin r) (Fin r) (ZMod p) := ((uS⁻¹ : (ZMod p)ˣ) : ZMod p) • Sbar.adjugate
    let STinv : Matrix (Fin r) (Fin r) (ZMod p) := ((uST⁻¹ : (ZMod p)ˣ) : ZMod p) • Sbarᵀ.adjugate
    have hL : STinv * Sbarᵀ = 1 := by
      dsimp [STinv]
      rw [Matrix.smul_mul, Matrix.adjugate_mul, smul_smul, ← hSbarT_unit.unit_spec]
      change (((uST⁻¹ : (ZMod p)ˣ) : ZMod p) * (uST : ZMod p)) • (1 : Matrix (Fin r) (Fin r) (ZMod p)) = 1
      rw [uST.inv_mul, one_smul]
    have hR : Sbar * Sinv = 1 := by
      dsimp [Sinv]
      rw [Matrix.mul_smul, Matrix.mul_adjugate, smul_smul, ← hSbar_unit.unit_spec]
      change (((uS⁻¹ : (ZMod p)ˣ) : ZMod p) * (uS : ZMod p)) • (1 : Matrix (Fin r) (Fin r) (ZMod p)) = 1
      rw [uS.inv_mul, one_smul]
    calc
      (K.data.scaledGfZp K.eStar).map PadicInt.toZMod
          = (STinv * Sbarᵀ) * (K.data.scaledGfZp K.eStar).map PadicInt.toZMod * (Sbar * Sinv) := by
            rw [hL, hR, Matrix.one_mul, Matrix.mul_one]
      _ = STinv * (Sbarᵀ * (K.data.scaledGfZp K.eStar).map PadicInt.toZMod * Sbar) * Sinv := by
            simp only [Matrix.mul_assoc]
      _ = STinv * 0 * Sinv := by rw [h0]
      _ = 0 := by simp
  · intro h0
    rw [h0, Matrix.mul_zero, Matrix.zero_mul]

/-- **Singular adjugate annihilation (`proof.md` line 93):**
Whenever `G₁(e*) mod p` is singular (equivalently `v_p(R(e*)) ≥ -1`), its adjugate
annihilates `w mod p`: `adj(G₁(e*) mod p) *ᵥ (w mod p) = 0`. -/
theorem singular_adjugate_mulVec_w_eq_zero
    (hsing : (K.A.map PadicInt.toZMod).det = 0) :
    (K.A.map PadicInt.toZMod).adjugate *ᵥ (PadicInt.toZMod ∘ K.data.w) = 0 :=
  adjugate_mulVec_eq_zero_of_col_eq_unit_smul (K.A.map PadicInt.toZMod) (i0 (r := r))
    (Units.isUnit K.c) (PadicInt.toZMod ∘ K.data.w) K.hFirstCol hsing

end AnomalousKappaData

end

end AnomalousE2Invariance
