module

public import Mathlib.Algebra.Polynomial.Taylor
public import Mathlib.RingTheory.Polynomial.Pochhammer
public import Mathlib.NumberTheory.Padics.PadicIntegers
public import Mathlib.NumberTheory.Padics.RingHoms

/-!
# Depth-3 to Depth-2 Hecke-Row Reduction (`1 ≤ r < p`, mod `p²`)

Formalization of the Taylor-expansion and depth-3-to-depth-2 parent collapse theorem
from `experiments/arbitrary_rank_reduction/proof.md` (audited in
`synthesis/arbitrary_rank_reduction_claude_audit.md`) for an odd prime `p` and
arbitrary degree `1 ≤ r < p`:

* `poly_taylor_quadratic_rem`: over any commutative ring `R`,
  `f.eval (y + h) = f.eval y + f.derivative.eval y * h + h² * q`.
* `isUnit_factorial_padicInt`: for prime `p` and `r < p`, `r!` is a unit in `ℤ_[p]`,
  so `binomPoly p r hr : ℤ_[p][X]` is an integral polynomial over `ℤ_[p]`.
* `binomRecStep_spec`: verifies the division-free recurrence `(u, v) ↦ ((y - j) u, (y - j) v + u)`
  computing `(y^{\underline r}, (y^{\underline r})')` without dividing by `y - j`.
* `measure_additivity`: derives `∑_{t < p} μ₃(t) = μ₂` from the Hecke relation
  `∑_{t < p} s₃(t) = a_p s₂ - s₁` and `α² - a_p α + p = 0`.
* `parent_depth3_to_depth2_mod_p2` & `parent_binom_depth3_to_depth2_mod_p2`:
  for any odd prime `p` and any integral polynomial `f : ℤ_[p][X]` (in particular
  `F_r = binomPoly p r hr` for `1 ≤ r < p`),
  `∑_{t < p} F_r(η(t)) μ₃(t) ≡ F_r(y) μ₂ + (p α⁻³ / (c_∞ b)) F_r'(y) S_{b,2} (mod p²)`.
* `parent_pairing_neg_eq_mod_p2`: proves that pairing `b` and `-b` doubles each
  parent's contribution modulo `p²` when `η(-b) = η(b)`, `μ₂(-b) = μ₂(b)`, and
  `S_{-b,2} ≡ -S_{b,2} (mod p)`.
* `parent_shift_invariance_mod_p2`: proves invariance modulo `p²` under lifting
  `b ↦ b + k p²` (`y ↦ y + k p b⁻¹`, `S_{b,2} ↦ S_{b,2} - k (a_p s₂ - s₁)`).
-/

@[expose] public section

namespace ArbitraryRankReduction

open Polynomial

section CommRingTaylor

variable {R : Type*} [CommRing R]

/-- **Quadratic Taylor remainder for polynomials over any commutative ring `R`:**
`f.eval (y + h) = f.eval y + f.derivative.eval y * h + h² * q`. -/
theorem poly_taylor_quadratic_rem (f : R[X]) (y h : R) :
    ∃ q : R, f.eval (y + h) = f.eval y + f.derivative.eval y * h + h ^ 2 * q := by
  let g : R[X] := Polynomial.taylor y f
  have hval : f.eval (y + h) = g.eval h := by
    dsimp [g]
    rw [Polynomial.taylor_apply, Polynomial.eval_comp, Polynomial.eval_add,
      Polynomial.eval_X, Polynomial.eval_C, add_comm]
  have h0 : g.coeff 0 = f.eval y := Polynomial.taylor_coeff_zero y f
  have h1 : g.coeff 1 = f.derivative.eval y := Polynomial.taylor_coeff_one y f
  let m : ℕ := max g.natDegree 1
  have hm_deg : g.natDegree ≤ m := le_max_left _ _
  have hm_one : 1 ≤ m := le_max_right _ _
  have hg_sum : g.eval h = ∑ k ∈ Finset.range (m + 1), g.coeff k * h ^ k := by
    rw [Polynomial.eval_eq_sum_range' (Nat.lt_succ_of_le hm_deg)]
  obtain ⟨m', hm'⟩ := Nat.exists_eq_add_of_le' hm_one
  have hsplit :
      ∑ k ∈ Finset.range (m + 1), g.coeff k * h ^ k =
        g.coeff 0 + g.coeff 1 * h +
          h ^ 2 * ∑ k ∈ Finset.range m', g.coeff (k + 2) * h ^ k := by
    rw [hm', show m' + 1 + 1 = (m' + 1) + 1 from rfl, Finset.sum_range_succ',
      Finset.sum_range_succ']
    simp only [pow_zero, mul_one]
    rw [Finset.mul_sum]
    have htail :
        ∑ x ∈ Finset.range m', g.coeff (x + 1 + 1) * h ^ (x + 1 + 1) =
          ∑ x ∈ Finset.range m', h ^ 2 * (g.coeff (x + 2) * h ^ x) := by
      refine Finset.sum_congr rfl fun x _ => ?_
      rw [show x + 1 + 1 = x + 2 from rfl, pow_add]
      ring
    rw [htail]
    ring
  refine ⟨∑ k ∈ Finset.range m', g.coeff (k + 2) * h ^ k, ?_⟩
  rw [hval, hg_sum, hsplit, h0, h1]

/-- Division-free simultaneous recurrence for `(y^{\underline r}, (y^{\underline r})')`
from `proof.md`: starting at `(1, 0)`, step `j` sends `(u, v) ↦ ((y - j) u, (y - j) v + u)`. -/
def binomRec (y : R) : ℕ → R × R
  | 0 => (1, 0)
  | r + 1 =>
    let p := binomRec y r
    ((y - (r : R)) * p.1, (y - (r : R)) * p.2 + p.1)

/-- Correctness of the division-free recurrence:
`binomRec y r = ((descPochhammer R r).eval y, (descPochhammer R r).derivative.eval y)`. -/
theorem binomRec_spec (y : R) (r : ℕ) :
    binomRec y r =
      ((descPochhammer R r).eval y, (descPochhammer R r).derivative.eval y) := by
  induction r with
  | zero =>
    simp [binomRec]
  | succ r ih =>
    simp only [binomRec, ih, descPochhammer_succ_right, derivative_mul, derivative_sub,
      derivative_X, derivative_natCast, sub_zero, mul_one, eval_mul, eval_add, eval_sub,
      eval_X, eval_natCast]
    ext <;> ring

end CommRingTaylor

section PadicDepthReduction

variable {p : ℕ} [hp : Fact p.Prime]

/-- For prime `p` and `r < p`, `r!` is a unit in `ℤ_[p]`. -/
theorem isUnit_factorial_padicInt {r : ℕ} (hr : r < p) : IsUnit (r.factorial : ℤ_[p]) := by
  rw [PadicInt.isUnit_iff]
  apply le_antisymm (r.factorial : ℤ_[p]).2
  rw [← not_lt]
  intro hlt
  rw [PadicInt.norm_lt_one_iff_dvd] at hlt
  have hdvd_z : (p : ℤ) ∣ (r.factorial : ℤ) := by
    have h1 := (PadicInt.pow_p_dvd_int_iff (p := p) 1 (r.factorial : ℤ)).mp (by simpa using hlt)
    simpa using h1
  have hdvd : p ∣ r.factorial := Int.ofNat_dvd.mp hdvd_z
  have hle : p ≤ r := by
    have haux : ∀ k : ℕ, p ∣ k.factorial → p ≤ k := by
      intro k
      induction k with
      | zero =>
        intro h0
        exact absurd h0 hp.out.not_dvd_one
      | succ k ih =>
        intro hk
        rw [Nat.factorial_succ] at hk
        rcases hp.out.dvd_mul.mp hk with h1 | h2
        · exact Nat.le_of_dvd (Nat.succ_pos k) h1
        · exact le_trans (ih h2) (Nat.le_succ k)
    exact haux r hdvd
  omega

/-- The integral binomial polynomial `F_r(Y) = Y^{\underline r} / r! ∈ ℤ_[p][X]` for `r < p`. -/
noncomputable def binomPoly (p : ℕ) [Fact p.Prime] (r : ℕ) (hr : r < p) : ℤ_[p][X] :=
  Polynomial.C (((isUnit_factorial_padicInt (p := p) hr).unit⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
    descPochhammer ℤ_[p] r

lemma factorial_mul_binomPoly {r : ℕ} (hr : r < p) :
    Polynomial.C (r.factorial : ℤ_[p]) * binomPoly p r hr = descPochhammer ℤ_[p] r := by
  unfold binomPoly
  rw [← mul_assoc, ← map_mul]
  have hunit : (r.factorial : ℤ_[p]) * (((isUnit_factorial_padicInt (p := p) hr).unit⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) = 1 := by
    let u : ℤ_[p]ˣ := (isUnit_factorial_padicInt (p := p) hr).unit
    have hspec : (u : ℤ_[p]) = (r.factorial : ℤ_[p]) := (isUnit_factorial_padicInt (p := p) hr).unit_spec
    change (r.factorial : ℤ_[p]) * ((u⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) = 1
    rw [← hspec]
    exact u.mul_inv
  rw [hunit, map_one, one_mul]

/-- For an odd prime `p`, `p ∣ ∑_{t : Fin p} t` in `ℤ_[p]`. -/
lemma p_dvd_sum_fin_odd (hp_odd : p ≠ 2) :
    (p : ℤ_[p]) ∣ ∑ t : Fin p, (t.val : ℤ_[p]) := by
  have h2sum : 2 * ∑ t : Fin p, t.val = p * (p - 1) := by
    rw [Fin.sum_univ_eq_sum_range (fun n => n), mul_comm 2, Finset.sum_range_id_mul_two]
  have hp_odd_nat : Odd p := hp.out.odd_of_ne_two hp_odd
  obtain ⟨k, hk⟩ := hp_odd_nat
  have hsum_nat : ∑ t : Fin p, t.val = p * k := by
    have hsub : p - 1 = 2 * k := by omega
    have hmul : 2 * ∑ t : Fin p, t.val = 2 * (p * k) := by
      rw [h2sum, hsub]
      ring
    exact Nat.eq_of_mul_eq_mul_left (by decide : 0 < 2) hmul
  refine ⟨(k : ℤ_[p]), ?_⟩
  have hcast : (∑ t : Fin p, (t.val : ℤ_[p])) = ((∑ t : Fin p, t.val : ℕ) : ℤ_[p]) := by
    push_cast
    rfl
  rw [hcast, hsum_nat, Nat.cast_mul]

/-- Helper: if `x - y = p² * q` in `ℤ_[p]`, then `toZModPow 2 x = toZModPow 2 y`. -/
lemma toZModPow_two_eq_of_sub_dvd {x y : ℤ_[p]} (h : (p : ℤ_[p]) ^ 2 ∣ x - y) :
    PadicInt.toZModPow 2 x = PadicInt.toZModPow 2 y := by
  have hker : x - y ∈ RingHom.ker (PadicInt.toZModPow (p := p) 2) := by
    rw [PadicInt.ker_toZModPow, Ideal.mem_span_singleton]
    exact h
  rw [RingHom.mem_ker, map_sub, sub_eq_zero] at hker
  exact hker

/-- **Hecke additivity of the depth-3 measure (`proof.md`):**
From `∑_{t < p} s₃(t) = a_p s₂ - s₁` and `α² - a_p α + p = 0` (`α ∈ ℤ_[p]ˣ`),
the child masses `μ₃(t) = c_∞⁻¹ (α⁻³ s₃(t) - α⁻⁴ s₂)` sum to the parent mass
`μ₂ = c_∞⁻¹ (α⁻² s₂ - α⁻³ s₁)`. -/
theorem measure_additivity (α cInf : ℤ_[p]ˣ) (ap s1 s2 : ℤ_[p]) (s3 : Fin p → ℤ_[p])
    (hHecke : ∑ t : Fin p, s3 t = ap * s2 - s1)
    (hEuler : (α : ℤ_[p]) ^ 2 - ap * (α : ℤ_[p]) + (p : ℤ_[p]) = 0) :
    ∑ t : Fin p, ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
        (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s3 t - ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2) =
      ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
        (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 - ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s1) := by
  rw [← Finset.mul_sum]
  congr 1
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul, hHecke]
  have hα : (α : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) = 1 := α.mul_inv
  have hrel : ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * (ap * s2) -
      (p : ℤ_[p]) * (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2) =
      ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 := by
    have hmul := congrArg (fun z : ℤ_[p] => z * (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2)) hEuler
    simp only [zero_mul] at hmul
    linear_combination -hmul +
      (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 * ((α : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) + 1) -
        ap * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s2) * hα
  linear_combination hrel

/-- Bundled parent-level inputs for the depth-3 to depth-2 Hecke-row collapse at an odd prime `p`. -/
structure ParentDepthData (p : ℕ) [Fact p.Prime] where
  /-- `p` is an odd prime (`p ≠ 2`). -/
  hp_odd : p ≠ 2
  /-- Unit root `α ∈ ℤ_[p]ˣ` of `X² - a_p X + p`. -/
  α : ℤ_[p]ˣ
  /-- Real component count `c_∞ ∈ ℤ_[p]ˣ`. -/
  cInf : ℤ_[p]ˣ
  /-- Parent residue `b ∈ ℤ_[p]ˣ` (`p ∤ b`). -/
  b : ℤ_[p]ˣ
  /-- Hecke trace `a_p ∈ ℤ_[p]`. -/
  ap : ℤ_[p]
  /-- Euler relation `α² - a_p α + p = 0`. -/
  hEuler : (α : ℤ_[p]) ^ 2 - ap * (α : ℤ_[p]) + (p : ℤ_[p]) = 0
  /-- Parent symbols `s₁ = s(b/p)`, `s₂ = s(b/p²)` and child symbols `s₃(t) = s((b + p² t)/p³)`. -/
  s1 : ℤ_[p]
  s2 : ℤ_[p]
  s3 : Fin p → ℤ_[p]
  /-- Hecke relation `∑_{t < p} s₃(t) = a_p s₂ - s₁`. -/
  hHecke : ∑ t : Fin p, s3 t = ap * s2 - s1
  /-- Parent logarithm coordinate `y = η(b) ∈ ℤ_[p]`. -/
  y : ℤ_[p]
  /-- Depth-3 child logarithm coordinates `η(b + p² t) ∈ ℤ_[p]`. -/
  η : Fin p → ℤ_[p]
  /-- Depth-3 logarithm linearization: `η(t) = y + p t b⁻¹ + p² err(t)`. -/
  err : Fin p → ℤ_[p]
  hη_lin : ∀ t : Fin p,
    η t = y + (p : ℤ_[p]) * (t.val : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) + (p : ℤ_[p]) ^ 2 * err t

namespace ParentDepthData

variable {p : ℕ} [Fact p.Prime] (D : ParentDepthData p)

/-- Depth-2 parent mass `μ₂(b) = c_∞⁻¹ (α⁻² s₂ - α⁻³ s₁)`. -/
noncomputable def μ₂ : ℤ_[p] :=
  ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
    (((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * D.s2 - ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * D.s1)

/-- Depth-3 child mass `μ₃(b + p² t) = c_∞⁻¹ (α⁻³ s₃(t) - α⁻⁴ s₂)`. -/
noncomputable def μ₃ (t : Fin p) : ℤ_[p] :=
  ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
    (((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * D.s3 t - ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * D.s2)

/-- Weighted first-moment Hecke-row sum `S_{b,2} = ∑_{t < p} t * s₃(t)`. -/
noncomputable def S_b : ℤ_[p] :=
  ∑ t : Fin p, (t.val : ℤ_[p]) * D.s3 t

lemma sum_μ₃_eq_μ₂ : ∑ t : Fin p, D.μ₃ t = D.μ₂ :=
  measure_additivity D.α D.cInf D.ap D.s1 D.s2 D.s3 D.hHecke D.hEuler

/-- **General Depth-3 to Depth-2 Polynomial Collapse (`proof.md`):**
For ANY integral polynomial `f : ℤ_[p][X]` and any odd prime `p`,
`∑_{t < p} f(η(t)) μ₃(t) ≡ f(y) μ₂ + (p α⁻³ c_∞⁻¹ b⁻¹) f'(y) S_{b,2} (mod p²)`. -/
theorem parent_depth3_to_depth2_mod_p2 (f : ℤ_[p][X]) :
    PadicInt.toZModPow 2 (∑ t : Fin p, f.eval (D.η t) * D.μ₃ t) =
      PadicInt.toZModPow 2
        (f.eval D.y * D.μ₂ +
          (p : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval D.y * D.S_b) := by
  have hstep : ∀ t : Fin p, ∃ q : ℤ_[p],
      f.eval (D.η t) =
        f.eval D.y +
          (p : ℤ_[p]) * (t.val : ℤ_[p]) * ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval D.y +
          (p : ℤ_[p]) ^ 2 * q := by
    intro t
    let h : ℤ_[p] :=
      (p : ℤ_[p]) * ((t.val : ℤ_[p]) * ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) + (p : ℤ_[p]) * D.err t)
    have hη : D.η t = D.y + h := by
      rw [D.hη_lin t]
      dsimp [h]
      ring
    obtain ⟨q₀, hq₀⟩ := poly_taylor_quadratic_rem f D.y h
    refine ⟨f.derivative.eval D.y * D.err t +
        ((t.val : ℤ_[p]) * ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) + (p : ℤ_[p]) * D.err t) ^ 2 * q₀, ?_⟩
    rw [hη, hq₀]
    dsimp [h]
    ring
  choose q hq using hstep
  obtain ⟨kOdd, hkOdd⟩ := p_dvd_sum_fin_odd (p := p) D.hp_odd
  apply toZModPow_two_eq_of_sub_dvd
  have hsum_exp :
      ∑ t : Fin p, f.eval (D.η t) * D.μ₃ t =
        f.eval D.y * (∑ t : Fin p, D.μ₃ t) +
          (p : ℤ_[p]) * ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval D.y *
            (∑ t : Fin p, (t.val : ℤ_[p]) * D.μ₃ t) +
          (p : ℤ_[p]) ^ 2 * (∑ t : Fin p, q t * D.μ₃ t) := by
    simp_rw [hq, add_mul, Finset.sum_add_distrib, ← Finset.mul_sum]
    congr 1
    · congr 1
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun t _ => by ring
    · rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun t _ => by ring
  have hlin_mass :
      ∑ t : Fin p, (t.val : ℤ_[p]) * D.μ₃ t =
        ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * D.S_b -
          (p : ℤ_[p]) * (((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * D.s2 * kOdd) := by
    unfold μ₃ S_b
    have hterm : ∀ t : Fin p,
        (t.val : ℤ_[p]) *
            (((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
              (((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * D.s3 t - ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * D.s2)) =
          ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((t.val : ℤ_[p]) * D.s3 t) -
            ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * D.s2 * (t.val : ℤ_[p]) :=
      fun t => by ring
    simp_rw [hterm, Finset.sum_sub_distrib, ← Finset.mul_sum]
    rw [hkOdd]
    ring
  rw [hsum_exp, D.sum_μ₃_eq_μ₂, hlin_mass]
  refine ⟨∑ t : Fin p, q t * D.μ₃ t -
      ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval D.y *
        (((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * D.s2 * kOdd), ?_⟩
  ring

/-- **Depth-3 to Depth-2 Binomial Reduction (`1 ≤ r < p`, Theorem in `proof.md`):**
Specializes `parent_depth3_to_depth2_mod_p2` to `F_r = binomPoly p r hr`. -/
theorem parent_binom_depth3_to_depth2_mod_p2 {r : ℕ} (hr : r < p) :
    let F := binomPoly p r hr
    PadicInt.toZModPow 2 (∑ t : Fin p, F.eval (D.η t) * D.μ₃ t) =
      PadicInt.toZModPow 2
        (F.eval D.y * D.μ₂ +
          (p : ℤ_[p]) * ((D.α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((D.cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            ((D.b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * F.derivative.eval D.y * D.S_b) :=
  D.parent_depth3_to_depth2_mod_p2 (binomPoly p r hr)

end ParentDepthData

/-- **Negation pairing (`b` and `-b`, `proof.md`):**
If `η(-b) = η(b)`, `μ₂(-b) = μ₂(b)`, and `S_{-b,2} ≡ -S_{b,2} (mod p)`, then the
`-b` parent contributes the exact same residue modulo `p²` as the `+b` parent (so
summing over `1 ≤ b < p²/2` and doubling gives the full depth-2 sum). -/
theorem parent_pairing_neg_eq_mod_p2 (f : ℤ_[p][X]) (α cInf b : ℤ_[p]ˣ)
    (y μ₂ S_pos S_neg : ℤ_[p]) (hS : (p : ℤ_[p]) ∣ S_neg + S_pos) :
    PadicInt.toZModPow 2
        (f.eval y * μ₂ +
          (p : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            (((-b)⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y * S_neg) =
      PadicInt.toZModPow 2
        (f.eval y * μ₂ +
          (p : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y * S_pos) := by
  obtain ⟨q, hq⟩ := hS
  have hneg : (((-b)⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) = -((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) := by
    simp
  apply toZModPow_two_eq_of_sub_dvd
  rw [hneg]
  refine ⟨-((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
      ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y * q, ?_⟩
  have hSn : S_neg = -S_pos + (p : ℤ_[p]) * q := by linear_combination hq
  rw [hSn]
  ring

/-- **Lift invariance (`b ↦ b + k p²`, `proof.md`):**
Replacing `b` by `b + k p²` shifts `y ↦ y + k p b⁻¹ (mod p²)` and shifts
`S_{b,2} ↦ S_{b,2} - k (a_p s₂ - s₁) (mod p)`; the two shifts cancel identically modulo `p²`. -/
theorem parent_shift_invariance_mod_p2 (f : ℤ_[p][X]) (α cInf b : ℤ_[p]ˣ)
    (ap s1 s2 y S_b k : ℤ_[p])
    (hEuler : (α : ℤ_[p]) ^ 2 - ap * (α : ℤ_[p]) + (p : ℤ_[p]) = 0) :
    let μ₂ : ℤ_[p] := ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
      (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 - ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s1)
    let y' : ℤ_[p] := y + k * (p : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])
    let S' : ℤ_[p] := S_b - k * (ap * s2 - s1)
    PadicInt.toZModPow 2
        (f.eval y' * μ₂ +
          (p : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y' * S') =
      PadicInt.toZModPow 2
        (f.eval y * μ₂ +
          (p : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
            ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y * S_b) := by
  intro μ₂ y' S'
  obtain ⟨q1, hq1⟩ := poly_taylor_quadratic_rem f y (k * (p : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]))
  obtain ⟨q2, hq2⟩ := poly_taylor_quadratic_rem f.derivative y
    (k * (p : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]))
  have hα : (α : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) = 1 := α.mul_inv
  -- Key identity: `α⁻² s₂ - α⁻³ s₁ - α⁻³ (a_p s₂ - s₁) = -p α⁻⁴ s₂`.
  have hcancel :
      ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 - ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s1 -
        ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * (ap * s2 - s1) =
      -(p : ℤ_[p]) * (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2) := by
    have hmul := congrArg (fun z : ℤ_[p] => z * (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2)) hEuler
    simp only [zero_mul] at hmul
    linear_combination hmul -
      (((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 2 * s2 * ((α : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) + 1) -
        ap * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * s2) * hα
  apply toZModPow_two_eq_of_sub_dvd
  have hf : f.eval y' = f.eval y + f.derivative.eval y * (k * (p : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) +
      (p : ℤ_[p]) ^ 2 * ((k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) ^ 2 * q1) := by
    dsimp [y']
    rw [hq1]
    ring
  have hf' : f.derivative.eval y' = f.derivative.eval y +
      (p : ℤ_[p]) * (f.derivative.derivative.eval y * (k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) +
        (p : ℤ_[p]) * ((k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) ^ 2 * q2)) := by
    dsimp [y']
    rw [hq2]
    ring
  rw [hf, hf']
  let δf' : ℤ_[p] := f.derivative.derivative.eval y * (k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) +
      (p : ℤ_[p]) * ((k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) ^ 2 * q2)
  refine ⟨(k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) ^ 2 * q1 * μ₂ +
      ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 3 * ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) *
        ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * δf' * S' -
      k * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y *
        ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * ((α⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) ^ 4 * s2, ?_⟩
  dsimp [μ₂, S', δf']
  linear_combination
    (k * (p : ℤ_[p]) * ((b⁻¹ : ℤ_[p]ˣ) : ℤ_[p]) * f.derivative.eval y *
      ((cInf⁻¹ : ℤ_[p]ˣ) : ℤ_[p])) * hcancel

end PadicDepthReduction

end ArbitraryRankReduction
