module

public import Mathlib.RingTheory.Polynomial.Pochhammer
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/-!
# Stirling-Number Raw-Moment Conversion (Season 2 Experiment 5)

Exact algebraic identities relating the binomial-weight sums `c_r` and raw moments
`M_j = ∑ μ₀(x) η(x)^j` via signed Stirling numbers of the first kind `s(r, j)` and
Stirling numbers of the second kind `{j ⧸ i}` over any commutative ring `R`:

* `descPochhammer_eq_sum_stirling1`:
  `X^{\underline r} = ∑_{j=0}^r s(r, j) X^j` in `R[X]`.
* `X_pow_eq_sum_stirling2`:
  `X^j = ∑_{i=0}^j {j ⧸ i} X^{\underline i}` in `R[X]`.
* `factorial_mul_binomSum_eq_stirling1`:
  `c_∞ * r! * c_r = ∑_{j=1}^r s(r, j) M_j` (for `r ≥ 1`).
* `rawMoment_eq_sum_stirling2`:
  `M_j = c_∞ * ∑_{i=0}^j {j ⧸ i} * i! * c_i`.
* `lower_vanishing_imp_rawMoment_eq`:
  if `c_0 = ⋯ = c_{r-1} = 0`, then `M_0 = ⋯ = M_{r-1} = 0` and `M_r = c_∞ * r! * c_r`.
* `rank4_stirling_conversion`:
  explicit rank-4 specialization `24 * c_∞ * c_4 = M_4 - 6 M_3 + 11 M_2 - 6 M_1`.
-/

@[expose] public section

namespace ArbitraryRankReduction

open Polynomial

/-- Signed Stirling numbers of the first kind `s(r, j) ∈ ℤ`, defined by the recurrence
`s(r + 1, j + 1) = s(r, j) - r * s(r, j + 1)` so that `X^{\underline r} = ∑_j s(r, j) X^j`. -/
def stirling1 : ℕ → ℕ → ℤ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 0
  | r + 1, j + 1 => stirling1 r j - (r : ℤ) * stirling1 r (j + 1)

/-- Stirling numbers of the second kind `{j ⧸ i} ∈ ℕ`, defined by the recurrence
`{j + 1 ⧸ i + 1} = {j ⧸ i} + (i + 1) * {j ⧸ i + 1}` so that `X^j = ∑_i {j ⧸ i} X^{\underline i}`. -/
def stirling2 : ℕ → ℕ → ℕ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 0
  | j + 1, i + 1 => stirling2 j i + (i + 1) * stirling2 j (i + 1)

@[simp] lemma stirling1_zero_zero : stirling1 0 0 = 1 := rfl
@[simp] lemma stirling1_zero_succ (j : ℕ) : stirling1 0 (j + 1) = 0 := rfl
@[simp] lemma stirling1_succ_zero (r : ℕ) : stirling1 (r + 1) 0 = 0 := rfl

lemma stirling1_eq_zero_of_lt {r j : ℕ} (h : r < j) : stirling1 r j = 0 := by
  induction r generalizing j with
  | zero =>
    cases j with
    | zero => omega
    | succ j => rfl
  | succ r ih =>
    cases j with
    | zero => omega
    | succ j =>
      simp only [stirling1, ih (by omega : r < j), ih (by omega : r < j + 1), mul_zero, sub_self]

lemma stirling1_self (r : ℕ) : stirling1 r r = 1 := by
  induction r with
  | zero => rfl
  | succ r ih =>
    simp only [stirling1, ih, stirling1_eq_zero_of_lt (Nat.lt_succ_self r), mul_zero, sub_zero]

@[simp] lemma stirling2_zero_zero : stirling2 0 0 = 1 := rfl
@[simp] lemma stirling2_zero_succ (i : ℕ) : stirling2 0 (i + 1) = 0 := rfl
@[simp] lemma stirling2_succ_zero (j : ℕ) : stirling2 (j + 1) 0 = 0 := rfl

lemma stirling2_eq_zero_of_lt {j i : ℕ} (h : j < i) : stirling2 j i = 0 := by
  induction j generalizing i with
  | zero =>
    cases i with
    | zero => omega
    | succ i => rfl
  | succ j ih =>
    cases i with
    | zero => omega
    | succ i =>
      simp only [stirling2, ih (by omega : j < i), ih (by omega : j < i + 1), mul_zero, add_zero]

lemma stirling2_self (j : ℕ) : stirling2 j j = 1 := by
  induction j with
  | zero => rfl
  | succ j ih =>
    simp only [stirling2, ih, stirling2_eq_zero_of_lt (Nat.lt_succ_self j), mul_zero, add_zero]

section PolynomialIdentities

variable (R : Type*) [CommRing R]

/-- **Falling-factorial expansion via signed Stirling numbers of the first kind:**
`descPochhammer R r = ∑_{j=0}^r s(r, j) X^j`. -/
theorem descPochhammer_eq_sum_stirling1 (r : ℕ) :
    descPochhammer R r =
      ∑ j ∈ Finset.range (r + 1), Polynomial.C (stirling1 r j : R) * X ^ j := by
  induction r with
  | zero =>
    simp [stirling1]
  | succ r ih =>
    rw [descPochhammer_succ_right, ih]
    ext k
    have hcoeff_sum :
        ∀ (m : ℕ) (f : ℕ → R) (n : ℕ),
          (∑ j ∈ Finset.range m, Polynomial.C (f j) * (X : R[X]) ^ j).coeff n =
            if n < m then f n else 0 := by
      intro m f n
      change (Polynomial.lcoeff R n) (∑ j ∈ Finset.range m, Polynomial.C (f j) * (X : R[X]) ^ j) = _
      rw [map_sum]
      simp_rw [Polynomial.lcoeff_apply, coeff_C_mul_X_pow]
      rw [Finset.sum_ite_eq]
      simp [Finset.mem_range]
    have hmul :
        (∑ j ∈ Finset.range (r + 1), Polynomial.C (stirling1 r j : R) * (X : R[X]) ^ j) *
            (X - (r : R[X])) =
          (∑ j ∈ Finset.range (r + 1), Polynomial.C (stirling1 r j : R) * (X : R[X]) ^ j) * X -
            Polynomial.C (r : R) *
              (∑ j ∈ Finset.range (r + 1), Polynomial.C (stirling1 r j : R) * (X : R[X]) ^ j) := by
      rw [mul_sub, C_eq_natCast, mul_comm (r : R[X])]
    rw [hmul, coeff_sub, coeff_C_mul, hcoeff_sum, hcoeff_sum]
    cases k with
    | zero =>
      cases r with
      | zero => simp [stirling1]
      | succ r => simp [stirling1]
    | succ k =>
      rw [coeff_mul_X, hcoeff_sum]
      by_cases hkr : k < r + 1
      · have hkr2 : k + 1 < r + 1 + 1 := Nat.succ_lt_succ hkr
        simp only [hkr, hkr2, ↓reduceIte]
        by_cases hkr1 : k + 1 < r + 1
        · simp only [hkr1, ↓reduceIte, stirling1]
          push_cast
          ring
        · have heq : k = r := by omega
          subst heq
          simp only [lt_irrefl, ↓reduceIte, stirling1,
            stirling1_eq_zero_of_lt (Nat.lt_succ_self k), mul_zero, sub_zero]
      · have hkr1 : ¬ (k + 1 < r + 1) := by omega
        have hkr2 : ¬ (k + 1 < r + 1 + 1) := by omega
        simp [hkr, hkr1, hkr2]

/-- Pointwise evaluation of `descPochhammer R r` for `1 ≤ r` omits the `j = 0` term:
`y^{\underline r} = ∑_{j=1}^r s(r, j) y^j`. -/
theorem descPochhammer_eval_eq_sum_stirling1 {r : ℕ} (hr : 1 ≤ r) (y : R) :
    (descPochhammer R r).eval y = ∑ j ∈ Finset.Icc 1 r, (stirling1 r j : R) * y ^ j := by
  rw [descPochhammer_eq_sum_stirling1]
  change (Polynomial.evalRingHom y)
      (∑ j ∈ Finset.range (r + 1), Polynomial.C (stirling1 r j : R) * (X : R[X]) ^ j) = _
  rw [map_sum]
  simp_rw [Polynomial.coe_evalRingHom, eval_mul, eval_C, eval_pow, eval_X]
  obtain ⟨r', rfl⟩ := Nat.exists_eq_add_of_le' hr
  rw [Finset.sum_range_succ']
  simp only [stirling1_succ_zero, Int.cast_zero, pow_zero, mul_one, add_zero]
  refine Finset.sum_bij (fun j _ => j + 1) ?_ ?_ ?_ ?_
  · intro j hj
    rw [Finset.mem_range] at hj
    rw [Finset.mem_Icc]
    omega
  · intro j₁ _ j₂ _ h
    omega
  · intro j hj
    rw [Finset.mem_Icc] at hj
    refine ⟨j - 1, Finset.mem_range.mpr (by omega), by omega⟩
  · intro j _
    rfl

/-- **Inverse monomial expansion via Stirling numbers of the second kind:**
`X^j = ∑_{i=0}^j {j ⧸ i} X^{\underline i}`. -/
theorem X_pow_eq_sum_stirling2 (j : ℕ) :
    (X : R[X]) ^ j =
      ∑ i ∈ Finset.range (j + 1), Polynomial.C (stirling2 j i : R) * descPochhammer R i := by
  induction j with
  | zero =>
    simp [stirling2]
  | succ j ih =>
    rw [pow_succ, ih, Finset.sum_mul]
    have hstep : ∀ i : ℕ,
        Polynomial.C (stirling2 j i : R) * descPochhammer R i * X =
          Polynomial.C (stirling2 j i : R) * descPochhammer R (i + 1) +
            Polynomial.C ((i : R) * (stirling2 j i : R)) * descPochhammer R i := by
      intro i
      rw [descPochhammer_succ_right, C_mul, ← C_eq_natCast]
      ring
    simp_rw [hstep, Finset.sum_add_distrib]
    have hshift :
        ∑ i ∈ Finset.range (j + 1),
            Polynomial.C (stirling2 j i : R) * descPochhammer R (i + 1) =
          ∑ i ∈ Finset.range (j + 2),
            Polynomial.C (if i = 0 then (0 : R) else (stirling2 j (i - 1) : R)) *
              descPochhammer R i := by
      symm
      rw [Finset.sum_range_succ']
      simp
    have hextend :
        ∑ i ∈ Finset.range (j + 1),
            Polynomial.C ((i : R) * (stirling2 j i : R)) * descPochhammer R i =
          ∑ i ∈ Finset.range (j + 2),
            Polynomial.C ((i : R) * (stirling2 j i : R)) * descPochhammer R i := by
      symm
      rw [Finset.sum_range_succ]
      simp [stirling2_eq_zero_of_lt (Nat.lt_succ_self j)]
    rw [hshift, hextend, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    cases i with
    | zero =>
      simp [stirling2]
    | succ i =>
      simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_one_sub_one, stirling2]
      rw [← add_mul, ← map_add]
      congr 1
      push_cast
      ring

end PolynomialIdentities

section MeasureMoments

variable {R : Type*} [CommRing R] {ι : Type*}

/-- Raw `j`-th moment `M_j = ∑_{x ∈ s} μ₀(x) η(x)^j`. -/
def rawMoment (s : Finset ι) (μ₀ η : ι → R) (j : ℕ) : R :=
  ∑ x ∈ s, μ₀ x * (η x) ^ j

/-- Scaled falling-factorial moment `∑_{x ∈ s} μ(x) η(x)^{\underline r}`
(equal to `r! * c_r` whenever `c_r = ∑ μ(x) F_r(η(x))`). -/
noncomputable def descMoment (s : Finset ι) (μ η : ι → R) (r : ℕ) : R :=
  ∑ x ∈ s, μ x * (descPochhammer R r).eval (η x)

/-- **Stirling-number raw-moment conversion (Theorem in `proof.md`):**
For any `r ≥ 1`, if `c_r` satisfies `(r! : R) * c_r = ∑_{x ∈ s} μ(x) η(x)^{\underline r}`
(e.g. `c_r = ∑ μ(x) F_r(η(x))` with `F_r(y) = y^{\underline r} / r!`), then
`c_∞ * r! * c_r = ∑_{j=1}^r s(r, j) M_j`, where `M_j = ∑_{x ∈ s} (c_∞ * μ(x)) η(x)^j`. -/
theorem factorial_mul_binomSum_eq_stirling1 (s : Finset ι) (μ η : ι → R) (cInf : R)
    {r : ℕ} (hr : 1 ≤ r) (c_r : R)
    (hcr : (r.factorial : R) * c_r = descMoment s μ η r) :
    cInf * (r.factorial : R) * c_r =
      ∑ j ∈ Finset.Icc 1 r, (stirling1 r j : R) * rawMoment s (fun x => cInf * μ x) η j := by
  rw [mul_assoc, hcr, descMoment, Finset.mul_sum]
  simp_rw [descPochhammer_eval_eq_sum_stirling1 R hr, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [rawMoment, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => by ring

/-- **Inverse Stirling conversion (`proof.md`):**
If `r! * c_i = ∑_{x ∈ s} μ(x) η(x)^{\underline i}` for all `i ≤ j`, then
`M_j = c_∞ * ∑_{i=0}^j {j ⧸ i} * i! * c_i`. -/
theorem rawMoment_eq_sum_stirling2 (s : Finset ι) (μ η : ι → R) (cInf : R)
    (j : ℕ) (c : ℕ → R)
    (hc : ∀ i ≤ j, (i.factorial : R) * c i = descMoment s μ η i) :
    rawMoment s (fun x => cInf * μ x) η j =
      cInf * ∑ i ∈ Finset.range (j + 1), (stirling2 j i : R) * ((i.factorial : R) * c i) := by
  have hpow : ∀ x : ι, (η x) ^ j =
      ∑ i ∈ Finset.range (j + 1), (stirling2 j i : R) * (descPochhammer R i).eval (η x) := by
    intro x
    have h := congrArg (Polynomial.evalRingHom (η x)) (X_pow_eq_sum_stirling2 R j)
    simpa [map_sum, Polynomial.coe_evalRingHom] using h
  unfold rawMoment
  simp_rw [hpow, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i hi => ?_
  have hij : i ≤ j := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  rw [hc i hij, descMoment, ← mul_assoc, Finset.mul_sum]
  refine Finset.sum_congr rfl fun x _ => by ring

/-- **Lower-vanishing consequence (`proof.md`):**
If `c_i = 0` for all `i < r`, then `M_j = 0` for all `j < r` and `M_r = c_∞ * r! * c_r`. -/
theorem lower_vanishing_imp_rawMoment_eq (s : Finset ι) (μ η : ι → R) (cInf : R)
    (r : ℕ) (c : ℕ → R)
    (hc : ∀ i ≤ r, (i.factorial : R) * c i = descMoment s μ η i)
    (hvan : ∀ i < r, c i = 0) :
    (∀ j < r, rawMoment s (fun x => cInf * μ x) η j = 0) ∧
      rawMoment s (fun x => cInf * μ x) η r = cInf * ((r.factorial : R) * c r) := by
  constructor
  · intro j hj
    rw [rawMoment_eq_sum_stirling2 s μ η cInf j c (fun i hi => hc i (le_trans hi hj.le))]
    have hsum : ∑ i ∈ Finset.range (j + 1),
        (stirling2 j i : R) * ((i.factorial : R) * c i) = 0 := by
      apply Finset.sum_eq_zero
      intro i hi
      have hir : i < r := lt_of_le_of_lt (Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)) hj
      rw [hvan i hir, mul_zero, mul_zero]
    rw [hsum, mul_zero]
  · rw [rawMoment_eq_sum_stirling2 s μ η cInf r c hc, Finset.sum_range_succ]
    have hprev : ∑ i ∈ Finset.range r,
        (stirling2 r i : R) * ((i.factorial : R) * c i) = 0 := by
      apply Finset.sum_eq_zero
      intro i hi
      rw [hvan i (Finset.mem_range.mp hi), mul_zero, mul_zero]
    rw [hprev, zero_add, stirling2_self, Nat.cast_one, one_mul]

/-- Explicit rank-4 specialization (`proof.md`):
`24 * c_∞ * c_4 = M_4 - 6 M_3 + 11 M_2 - 6 M_1`. -/
theorem rank4_stirling_conversion (s : Finset ι) (μ η : ι → R) (cInf c4 : R)
    (hcr : (24 : R) * c4 = descMoment s μ η 4) :
    (24 : R) * cInf * c4 =
      rawMoment s (fun x => cInf * μ x) η 4 -
        6 * rawMoment s (fun x => cInf * μ x) η 3 +
        11 * rawMoment s (fun x => cInf * μ x) η 2 -
        6 * rawMoment s (fun x => cInf * μ x) η 1 := by
  have h := factorial_mul_binomSum_eq_stirling1 s μ η cInf (r := 4) (by decide) c4
    (by simpa [Nat.factorial] using hcr)
  have hIcc : Finset.Icc 1 4 = ({1, 2, 3, 4} : Finset ℕ) := by decide
  rw [hIcc] at h
  simp only [Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton, OfNat.one_ne_ofNat,
    Nat.reduceEqDiff, or_self, not_false_eq_true, Finset.sum_singleton] at h
  have hs1 : stirling1 4 1 = -6 := by decide
  have hs2 : stirling1 4 2 = 11 := by decide
  have hs3 : stirling1 4 3 = -6 := by decide
  have hs4 : stirling1 4 4 = 1 := by decide
  rw [hs1, hs2, hs3, hs4] at h
  have hfac : ((Nat.factorial 4 : ℕ) : R) = 24 := by norm_num [Nat.factorial]
  rw [hfac] at h
  push_cast at h
  calc
    (24 : R) * cInf * c4 = cInf * 24 * c4 := by ring
    _ = _ := by rw [h]; ring

end MeasureMoments

end ArbitraryRankReduction
