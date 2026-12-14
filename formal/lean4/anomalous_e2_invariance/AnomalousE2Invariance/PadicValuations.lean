module

public import Mathlib.NumberTheory.Padics.PadicIntegers
public import Mathlib.NumberTheory.Padics.RingHoms

/-!
# `p`-adic Integrality, Valuation Bounds, and Residue Lemmas

Helper lemmas over `ℤ_[p]` and `ℚ_[p]` supporting Theorem 4.1 (Theorem C: Anomalous
`E₂`-invariance):

* `inPowZp_iff_norm_le` and `inPowZp_iff_addValuation_ge`:
  equivalence of `∃ a : ℤ_[p], x = p^k * a`, `‖x‖ ≤ p^(-k)`, and `k ≤ Padic.addValuation x`.
* `isUnit_twelve_padicInt`: for prime `p ≥ 5`, `12` is a unit in `ℤ_[p]`.
* `div_twelve_mul_L_inPowZp`: for `p ≥ 5`, `v_p(L) = 1`, and `p^k ∣ δ`, we have
  `δ / (12 * L) ∈ p^(k - 1) ℤ_[p]`.
* `toZMod_eq_of_sub_eq_p_mul` and `toZModPow_eq_of_sub_eq_p_pow_mul`:
  congruences in `ZMod p` and `ZMod (p^n)` from `ℚ_[p]` difference formulas.
-/

@[expose] public section

namespace AnomalousE2Invariance

variable {p : ℕ} [hp : Fact p.Prime]

lemma padic_p_ne_zero : (p : ℚ_[p]) ≠ 0 :=
  Nat.cast_ne_zero.mpr hp.out.ne_zero

lemma padicInt_p_ne_zero : (p : ℤ_[p]) ≠ 0 :=
  Nat.cast_ne_zero.mpr hp.out.ne_zero

/-- `x ∈ p^k ℤ_[p]` iff `‖x‖ ≤ p^(-k)`. -/
theorem inPowZp_iff_norm_le (k : ℤ) (x : ℚ_[p]) :
    (∃ a : ℤ_[p], x = (p : ℚ_[p]) ^ k * (a : ℚ_[p])) ↔ ‖x‖ ≤ (p : ℝ) ^ (-k) := by
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr hp.out.pos
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  constructor
  · rintro ⟨a, rfl⟩
    rw [norm_mul, norm_zpow, Padic.norm_p, inv_zpow, ← zpow_neg]
    calc
      (p : ℝ) ^ (-k) * ‖(a : ℚ_[p])‖ ≤ (p : ℝ) ^ (-k) * 1 :=
        mul_le_mul_of_nonneg_left a.2 (le_of_lt (zpow_pos hp_pos _))
      _ = (p : ℝ) ^ (-k) := mul_one _
  · intro hx
    let y : ℚ_[p] := (p : ℚ_[p]) ^ (-k) * x
    have hy : ‖y‖ ≤ 1 := by
      rw [show y = (p : ℚ_[p]) ^ (-k) * x from rfl, norm_mul, norm_zpow, Padic.norm_p,
        inv_zpow, ← zpow_neg, neg_neg]
      calc
        (p : ℝ) ^ k * ‖x‖ ≤ (p : ℝ) ^ k * (p : ℝ) ^ (-k) :=
          mul_le_mul_of_nonneg_left hx (le_of_lt (zpow_pos hp_pos _))
        _ = 1 := by rw [← zpow_add₀ hp_pos.ne', add_neg_cancel, zpow_zero]
    refine ⟨Padic.lift y hy, ?_⟩
    rw [PadicInt.coe_lift]
    dsimp [y]
    rw [← mul_assoc, ← zpow_add₀ hp_ne, add_neg_cancel, zpow_zero, one_mul]

/-- `x ∈ p^k ℤ_[p]` iff `k ≤ Padic.addValuation x` (in `WithTop ℤ`, where `v_p(0) = ⊤`). -/
theorem inPowZp_iff_addValuation_ge (k : ℤ) (x : ℚ_[p]) :
    (∃ a : ℤ_[p], x = (p : ℚ_[p]) ^ k * (a : ℚ_[p])) ↔
      (k : WithTop ℤ) ≤ Padic.addValuation x := by
  rw [inPowZp_iff_norm_le]
  by_cases hx : x = 0
  · subst hx
    have hpos : (0 : ℝ) ≤ (p : ℝ) ^ (-k) := le_of_lt (zpow_pos (Nat.cast_pos.mpr hp.out.pos) _)
    have htop : Padic.addValuation (0 : ℚ_[p]) = ⊤ := AddValuation.map_zero _
    simp only [norm_zero, hpos, htop, le_top]
  · rw [Padic.addValuation.apply hx, WithTop.coe_le_coe, Padic.norm_eq_zpow_neg_valuation hx,
      zpow_le_zpow_iff_right₀ (by exact_mod_cast hp.out.one_lt : (1 : ℝ) < p), neg_le_neg_iff]

/-- Nonzero valuation form of `x ∈ p^k ℤ_[p]`: `k ≤ x.valuation`. -/
theorem valuation_ge_of_inPowZp {k : ℤ} {x : ℚ_[p]}
    (h : ∃ a : ℤ_[p], x = (p : ℚ_[p]) ^ k * (a : ℚ_[p])) (hx : x ≠ 0) :
    k ≤ x.valuation := by
  have hv := (inPowZp_iff_addValuation_ge k x).mp h
  rw [Padic.addValuation.apply hx, WithTop.coe_le_coe] at hv
  exact hv

/-- If `p^m * x ∈ ℤ_[p]` (for `m : ℕ`), then `x ∈ p^(-m) ℤ_[p]` and `-m ≤ v_p(x)`. -/
theorem addValuation_ge_neg_of_pow_mul_mem {m : ℕ} {x : ℚ_[p]} {a : ℤ_[p]}
    (h : (p : ℚ_[p]) ^ m * x = (a : ℚ_[p])) :
    ((-(m : ℤ) : ℤ) : WithTop ℤ) ≤ Padic.addValuation x := by
  rw [← inPowZp_iff_addValuation_ge (-(m : ℤ)) x]
  refine ⟨a, ?_⟩
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  calc
    x = (p : ℚ_[p]) ^ (-(m : ℤ)) * ((p : ℚ_[p]) ^ m * x) := by
      rw [← mul_assoc, ← zpow_natCast, ← zpow_add₀ hp_ne, neg_add_cancel, zpow_zero, one_mul]
    _ = (p : ℚ_[p]) ^ (-(m : ℤ)) * (a : ℚ_[p]) := by rw [h]

/-- For prime `p ≥ 5`, `p` does not divide `12`, hence `12` is a unit in `ℤ_[p]`. -/
theorem isUnit_twelve_padicInt (hp5 : 5 ≤ p) : IsUnit (12 : ℤ_[p]) := by
  rw [PadicInt.isUnit_iff]
  apply le_antisymm (12 : ℤ_[p]).2
  rw [← not_lt]
  intro hlt
  rw [PadicInt.norm_lt_one_iff_dvd] at hlt
  have hdvd : (p : ℤ) ∣ 12 := by
    have h1 := (PadicInt.pow_p_dvd_int_iff (p := p) 1 12).mp (by simpa using hlt)
    simpa using h1
  have hnat : p ∣ 12 := Int.ofNat_dvd.mp hdvd
  have hle : p ≤ 12 := Nat.le_of_dvd (by decide) hnat
  have hp_prime := hp.out
  interval_cases p <;> first | exact absurd hp_prime (by decide) | exact absurd hnat (by decide)

/-- For prime `p ≥ 5`, `L = p * u_L` with `u_L ∈ ℤ_[p]ˣ`, and `δ ∈ p^k ℤ_[p]`,
we have `δ / (12 * L) ∈ p^(k - 1) ℤ_[p]`. -/
theorem div_twelve_mul_L_inPowZp (hp5 : 5 ≤ p) {L : ℚ_[p]}
    (hL : ∃ u : ℤ_[p]ˣ, L = (p : ℚ_[p]) * (u : ℚ_[p]))
    {k : ℕ} {δ : ℤ_[p]} (hδ : (p : ℤ_[p]) ^ k ∣ δ) :
    ∃ c : ℤ_[p], (δ : ℚ_[p]) / (12 * L) = (p : ℚ_[p]) ^ ((k : ℤ) - 1) * (c : ℚ_[p]) := by
  obtain ⟨uL, rfl⟩ := hL
  obtain ⟨δ₀, rfl⟩ := hδ
  let u12 : ℤ_[p]ˣ := (isUnit_twelve_padicInt hp5).unit
  let u : ℤ_[p]ˣ := u12 * uL
  have hu12 : (u12 : ℤ_[p]) = 12 := (isUnit_twelve_padicInt hp5).unit_spec
  have hden : (12 : ℚ_[p]) * ((p : ℚ_[p]) * (uL : ℚ_[p])) = (p : ℚ_[p]) * ((u : ℤ_[p]) : ℚ_[p]) := by
    have hcoe12 : ((12 : ℤ_[p]) : ℚ_[p]) = 12 := rfl
    have : ((u : ℤ_[p]) : ℚ_[p]) = (12 : ℚ_[p]) * (uL : ℚ_[p]) := by
      change (((u12 : ℤ_[p]) * (uL : ℤ_[p]) : ℤ_[p]) : ℚ_[p]) = (12 : ℚ_[p]) * (uL : ℚ_[p])
      rw [PadicInt.coe_mul, hu12, hcoe12]
    rw [this]
    ring
  have hu_ne : ((u : ℤ_[p]) : ℚ_[p]) ≠ 0 := by
    rw [PadicInt.coe_ne_zero]
    exact u.ne_zero
  have hp_ne : (p : ℚ_[p]) ≠ 0 := padic_p_ne_zero
  refine ⟨δ₀ * ((u⁻¹ : ℤ_[p]ˣ) : ℤ_[p]), ?_⟩
  rw [hden]
  have hu_inv : ((u : ℤ_[p]) : ℚ_[p]) * (((u⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) : ℚ_[p]) = 1 := by
    rw [← PadicInt.coe_mul]
    exact congrArg (fun z : ℤ_[p] => (z : ℚ_[p])) u.mul_inv
  rw [div_eq_iff (mul_ne_zero hp_ne hu_ne)]
  calc
    (((p : ℤ_[p]) ^ k * δ₀ : ℤ_[p]) : ℚ_[p])
        = (p : ℚ_[p]) ^ (k : ℤ) * (δ₀ : ℚ_[p]) := by
          push_cast
          rw [zpow_natCast]
    _ = ((p : ℚ_[p]) ^ ((k : ℤ) - 1) * (p : ℚ_[p])) * (δ₀ : ℚ_[p]) := by
          rw [zpow_sub_one₀ hp_ne, inv_mul_cancel_right₀ hp_ne]
    _ = (p : ℚ_[p]) ^ ((k : ℤ) - 1) * (δ₀ : ℚ_[p]) * (p : ℚ_[p]) * 1 := by ring
    _ = (p : ℚ_[p]) ^ ((k : ℤ) - 1) * (δ₀ : ℚ_[p]) * (p : ℚ_[p]) *
          (((u : ℤ_[p]) : ℚ_[p]) * (((u⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) : ℚ_[p])) := by
          rw [hu_inv]
    _ = (p : ℚ_[p]) ^ ((k : ℤ) - 1) * ((δ₀ * ((u⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) : ℤ_[p]) : ℚ_[p]) *
          ((p : ℚ_[p]) * ((u : ℤ_[p]) : ℚ_[p])) := by
          push_cast
          ring

/-- If `(a : ℚ_[p]) - (b : ℚ_[p]) = p * c` with `c : ℤ_[p]`, then `a` and `b` have the same
residue modulo `p` (`PadicInt.toZMod a = PadicInt.toZMod b`). -/
theorem toZMod_eq_of_sub_eq_p_mul {a b : ℤ_[p]}
    (h : ∃ c : ℤ_[p], (a : ℚ_[p]) - (b : ℚ_[p]) = (p : ℚ_[p]) * (c : ℚ_[p])) :
    PadicInt.toZMod a = PadicInt.toZMod b := by
  obtain ⟨c, hc⟩ := h
  have hab : a - b = (p : ℤ_[p]) * c := by
    apply PadicInt.ext
    simpa [PadicInt.coe_sub, PadicInt.coe_mul, PadicInt.coe_natCast] using hc
  have hmem : a - b ∈ RingHom.ker (PadicInt.toZMod (p := p)) := by
    rw [PadicInt.ker_toZMod, PadicInt.maximalIdeal_eq_span_p, Ideal.mem_span_singleton]
    exact ⟨c, hab⟩
  rw [RingHom.mem_ker, map_sub, sub_eq_zero] at hmem
  exact hmem

/-- If `(a : ℚ_[p]) - (b : ℚ_[p]) = p^n * c` with `c : ℤ_[p]`, then `a` and `b` have the same
residue modulo `p^n` (`PadicInt.toZModPow n a = PadicInt.toZModPow n b`). -/
theorem toZModPow_eq_of_sub_eq_p_pow_mul {n : ℕ} {a b : ℤ_[p]}
    (h : ∃ c : ℤ_[p], (a : ℚ_[p]) - (b : ℚ_[p]) = (p : ℚ_[p]) ^ n * (c : ℚ_[p])) :
    PadicInt.toZModPow n a = PadicInt.toZModPow n b := by
  obtain ⟨c, hc⟩ := h
  have hab : a - b = (p : ℤ_[p]) ^ n * c := by
    apply PadicInt.ext
    simpa [PadicInt.coe_sub, PadicInt.coe_mul, PadicInt.coe_pow, PadicInt.coe_natCast] using hc
  have hmem : a - b ∈ RingHom.ker (PadicInt.toZModPow (p := p) n) := by
    rw [PadicInt.ker_toZModPow, Ideal.mem_span_singleton]
    exact ⟨c, hab⟩
  rw [RingHom.mem_ker, map_sub, sub_eq_zero] at hmem
  exact hmem

end AnomalousE2Invariance
