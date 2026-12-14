module

public import Mathlib.Data.Nat.Log
public import Mathlib.Data.Nat.Choose.Vandermonde
public import Mathlib.NumberTheory.Padics.PadicVal.Basic
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Linarith

/-!
# Sharp Freezing Depth `3 + ⌊log_p r⌋` for `binomial(y, r) mod p²`

Formalizes the exact uniform freezing depth of the binomial weight `y ↦ Nat.choose y r`
modulo `p²` from `experiments/arbitrary_rank_reduction/proof.md` (audited in
`synthesis/arbitrary_rank_reduction_claude_audit.md`) for every prime `p` and every
degree `r ≥ 1`:

* `multiplicity_choose_pow_succ_pow`:
  `multiplicity p (Nat.choose (p ^ (m + 1)) (p ^ m)) = 1` (proved directly via
  `multiplicity` cancellation on falling factorials, without needing Kummer carries).
* `choose_add_congr_mod_p_sq`:
  for any `y, h : ℕ` with `p ^ (Nat.log p r + 2) ∣ h`,
  `(Nat.choose (y + h) r : ZMod (p ^ 2)) = (Nat.choose y r : ZMod (p ^ 2))`.
  In the logarithm coordinate `η(b + p^d z) = η(b) + O(p^(d-1))`, this says
  `binomial(η, r) mod p²` is constant on balls of radius `p^(-(3 + ⌊log_p r⌋))`.
* `freezing_depth_sharp`:
  at one depth less (`h = p ^ (Nat.log p r + 1)`), there exists `y ≤ r - p ^ Nat.log p r`
  such that `(Nat.choose (y + h) r : ZMod (p ^ 2)) ≠ (Nat.choose y r : ZMod (p ^ 2))`.
* `sharp_freezing_depth_iff`:
  exact equivalence for every prime `p`, `1 ≤ r`, and `1 ≤ d`:
  `(∀ y : ℕ, (Nat.choose (y + p ^ (d - 1)) r : ZMod (p ^ 2)) = (Nat.choose y r : ZMod (p ^ 2))) ↔
     3 + Nat.log p r ≤ d`.
-/

@[expose] public section

namespace ArbitraryRankReduction

/-- The sharp uniform freezing depth `3 + ⌊log_p r⌋` for `binomial(y, r) mod p²`. -/
def freezingDepth (p r : ℕ) : ℕ := 3 + Nat.log p r

lemma freezingDepth_of_lt {p r : ℕ} (hr : r < p) : freezingDepth p r = 3 := by
  simp [freezingDepth, Nat.log_eq_zero_iff, hr]

section UpperBound

variable {p : ℕ} [hp : Fact p.Prime]

/-- For `1 ≤ j ≤ r`, `v_p(j) ≤ ⌊log_p r⌋`. -/
lemma multiplicity_le_log_of_le {r j : ℕ} (hj1 : 1 ≤ j) (hjr : j ≤ r) :
    multiplicity p j ≤ Nat.log p r := by
  have hj_lt : j < p ^ (Nat.log p r + 1) :=
    lt_of_le_of_lt hjr (Nat.lt_pow_succ_log_self hp.out.one_lt r)
  have hdvd : p ^ multiplicity p j ∣ j := pow_multiplicity_dvd p j
  have hle : p ^ multiplicity p j ≤ j := Nat.le_of_dvd (by omega) hdvd
  have hpow_lt : p ^ multiplicity p j < p ^ (Nat.log p r + 1) := lt_of_le_of_lt hle hj_lt
  have hlt : multiplicity p j < Nat.log p r + 1 :=
    (Nat.pow_lt_pow_iff_right hp.out.one_lt).mp hpow_lt
  omega

/-- Absorption identity: for `1 ≤ j` and `1 ≤ h`, `j * C(h, j) = h * C(h - 1, j - 1)`. -/
lemma mul_choose_eq_mul_choose_pred {h j : ℕ} (hh : 1 ≤ h) (hj : 1 ≤ j) :
    j * Nat.choose h j = h * Nat.choose (h - 1) (j - 1) := by
  obtain ⟨h', rfl⟩ := Nat.exists_eq_add_of_le' hh
  obtain ⟨j', rfl⟩ := Nat.exists_eq_add_of_le' hj
  simpa [mul_comm] using (Nat.add_one_mul_choose_eq h' j').symm

/-- Key binomial divisibility bound: if `1 ≤ j ≤ r` and `p ^ (⌊log_p r⌋ + 2) ∣ h`,
then `p² ∣ C(h, j)`. -/
theorem p_sq_dvd_choose_of_pow_dvd {r j h : ℕ} (hj1 : 1 ≤ j) (hjr : j ≤ r)
    (hdvd : p ^ (Nat.log p r + 2) ∣ h) :
    p ^ 2 ∣ Nat.choose h j := by
  by_cases hc : Nat.choose h j = 0
  · rw [hc]
    exact dvd_zero _
  · have hh_ne : h ≠ 0 := by
      intro h0
      subst h0
      obtain ⟨j', rfl⟩ := Nat.exists_eq_add_of_le' hj1
      exact hc (Nat.choose_zero_succ j')
    have hj_ne : j ≠ 0 := by omega
    have habs : j * Nat.choose h j = h * Nat.choose (h - 1) (j - 1) :=
      mul_choose_eq_mul_choose_pred (Nat.pos_of_ne_zero hh_ne) hj1
    have hc_pred_ne : Nat.choose (h - 1) (j - 1) ≠ 0 := by
      intro h0
      rw [h0, mul_zero] at habs
      exact mul_ne_zero hj_ne hc habs
    have hv_eq := congrArg (multiplicity p) habs
    rw [Nat.multiplicity_mul hj_ne hc,
      Nat.multiplicity_mul hh_ne hc_pred_ne] at hv_eq
    have hv_h : Nat.log p r + 2 ≤ multiplicity p h :=
      (multiplicity_dvd_iff_le hh_ne).mp hdvd
    have hv_j : multiplicity p j ≤ Nat.log p r :=
      multiplicity_le_log_of_le hj1 hjr
    have hv_c : 2 ≤ multiplicity p (Nat.choose h j) := by omega
    exact (multiplicity_dvd_iff_le hc).mpr hv_c

/-- **Freezing at depth `3 + ⌊log_p r⌋` (integer divisibility form):**
If `p ^ (Nat.log p r + 2) ∣ h`, then `p² ∣ (C(y + h, r) - C(y, r))` for every `y : ℕ`. -/
theorem p_sq_dvd_choose_add_sub {r y h : ℕ} (hdvd : p ^ (Nat.log p r + 2) ∣ h) :
    ((p ^ 2 : ℕ) : ℤ) ∣ ((Nat.choose (y + h) r : ℤ) - (Nat.choose y r : ℤ)) := by
  have hvand : Nat.choose (y + h) r =
      ∑ k ∈ Finset.range (r + 1), Nat.choose y k * Nat.choose h (r - k) := by
    rw [Nat.add_choose_eq, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
      (fun a b => Nat.choose y a * Nat.choose h b)]
  rw [hvand, Finset.sum_range_succ]
  simp only [Nat.sub_self, Nat.choose_zero_right, mul_one, Nat.cast_add, add_sub_cancel_right]
  rw [Nat.cast_sum]
  apply Finset.dvd_sum
  intro k hk
  have hkr : k < r := Finset.mem_range.mp hk
  have h1 : 1 ≤ r - k := by omega
  have h2 : r - k ≤ r := Nat.sub_le r k
  have hdiv : p ^ 2 ∣ Nat.choose h (r - k) := p_sq_dvd_choose_of_pow_dvd h1 h2 hdvd
  rw [Nat.cast_mul]
  exact dvd_mul_of_dvd_right (Int.natCast_dvd_natCast.mpr hdiv) _

/-- **Freezing at depth `3 + ⌊log_p r⌋` (`ZMod (p²)` form):**
If `p ^ (Nat.log p r + 2) ∣ h`, then `C(y + h, r) ≡ C(y, r) (mod p²)` for every `y : ℕ`. -/
theorem choose_add_congr_mod_p_sq {r y h : ℕ} (hdvd : p ^ (Nat.log p r + 2) ∣ h) :
    (Nat.choose (y + h) r : ZMod (p ^ 2)) = (Nat.choose y r : ZMod (p ^ 2)) := by
  have hsub : (((Nat.choose (y + h) r : ℤ) - (Nat.choose y r : ℤ) : ℤ) : ZMod (p ^ 2)) = 0 :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ (p ^ 2)).mpr (p_sq_dvd_choose_add_sub hdvd)
  have hcast :
      (((Nat.choose (y + h) r : ℤ) - (Nat.choose y r : ℤ) : ℤ) : ZMod (p ^ 2)) =
        (Nat.choose (y + h) r : ZMod (p ^ 2)) - (Nat.choose y r : ZMod (p ^ 2)) := by
    push_cast
    rfl
  exact sub_eq_zero.mp (hcast.symm.trans hsub)

end UpperBound

section Sharpness

variable {p : ℕ} [hp : Fact p.Prime]

/-- Additivity of `multiplicity p` on a finite product of nonzero naturals. -/
private lemma multiplicity_finset_prod {ι : Type*} [DecidableEq ι] (s : Finset ι) (f : ι → ℕ)
    (hf : ∀ i ∈ s, f i ≠ 0) :
    multiplicity p (∏ i ∈ s, f i) = ∑ i ∈ s, multiplicity p (f i) := by
  induction s using Finset.induction_on with
  | empty =>
    simp [multiplicity_eq_zero_of_not_dvd hp.out.not_dvd_one]
  | @insert a t hat ih =>
    have ha : f a ≠ 0 := hf a (Finset.mem_insert_self a t)
    have ht : ∀ i ∈ t, f i ≠ 0 := fun i hi => hf i (Finset.mem_insert_of_mem hi)
    have hprod_ne : ∏ i ∈ t, f i ≠ 0 := Finset.prod_ne_zero_iff.mpr ht
    rw [Finset.prod_insert hat, Finset.sum_insert hat,
      Nat.multiplicity_mul ha hprod_ne, ih ht]

/-- For `1 ≤ a < p ^ (m + 1)`, `v_p(p ^ (m + 1) - a) = v_p(a)`. -/
lemma multiplicity_pow_sub {m a : ℕ} (ha1 : 1 ≤ a) (ha_lt : a < p ^ (m + 1)) :
    multiplicity p (p ^ (m + 1) - a) = multiplicity p a := by
  have ha_ne : a ≠ 0 := by omega
  have hsub_ne : p ^ (m + 1) - a ≠ 0 := by omega
  have hdvd_iff : ∀ k ≤ m + 1, p ^ k ∣ (p ^ (m + 1) - a) ↔ p ^ k ∣ a := by
    intro k hk
    have hpk_pow : p ^ k ∣ p ^ (m + 1) := Nat.pow_dvd_pow p hk
    constructor
    · intro hsub
      have hadd : p ^ (m + 1) - a + a = p ^ (m + 1) := Nat.sub_add_cancel (le_of_lt ha_lt)
      exact (Nat.dvd_add_right hsub).mp (hadd.symm ▸ hpk_pow)
    · intro ha_dvd
      exact Nat.dvd_sub hpk_pow ha_dvd
  have hva_lt : multiplicity p a < m + 1 := by
    by_contra hge
    push Not at hge
    have hp_dvd : p ^ (m + 1) ∣ a := dvd_trans (Nat.pow_dvd_pow p hge) (pow_multiplicity_dvd p a)
    have : p ^ (m + 1) ≤ a := Nat.le_of_dvd (by omega) hp_dvd
    omega
  have hvsub_lt : multiplicity p (p ^ (m + 1) - a) < m + 1 := by
    by_contra hge
    push Not at hge
    have hp_dvd : p ^ (m + 1) ∣ (p ^ (m + 1) - a) :=
      dvd_trans (Nat.pow_dvd_pow p hge) (pow_multiplicity_dvd p _)
    have : p ^ (m + 1) ≤ p ^ (m + 1) - a := Nat.le_of_dvd (by omega) hp_dvd
    omega
  apply le_antisymm
  · have h1 : p ^ multiplicity p (p ^ (m + 1) - a) ∣ (p ^ (m + 1) - a) := pow_multiplicity_dvd p _
    have h2 : p ^ multiplicity p (p ^ (m + 1) - a) ∣ a :=
      (hdvd_iff _ hvsub_lt.le).mp h1
    exact (multiplicity_dvd_iff_le ha_ne).mp h2
  · have h1 : p ^ multiplicity p a ∣ a := pow_multiplicity_dvd p _
    have h2 : p ^ multiplicity p a ∣ (p ^ (m + 1) - a) :=
      (hdvd_iff _ hva_lt.le).mpr h1
    exact (multiplicity_dvd_iff_le hsub_ne).mp h2

/-- `v_p(C(p^(m+1) - 1, p^m - 1)) = 0` for every prime `p` and `m : ℕ`. -/
lemma multiplicity_choose_pow_sub_one (m : ℕ) :
    multiplicity p (Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1)) = 0 := by
  have hpm_pos : 1 ≤ p ^ m := Nat.one_le_pow m p hp.out.pos
  have hpm_lt : p ^ m < p ^ (m + 1) := Nat.pow_lt_pow_right hp.out.one_lt (Nat.lt_succ_self m)
  have hdesc :
      (p ^ (m + 1) - 1).descFactorial (p ^ m - 1) =
        (p ^ m - 1).factorial * Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1) :=
    Nat.descFactorial_eq_factorial_mul_choose (p ^ (m + 1) - 1) (p ^ m - 1)
  have hfac_ne : (p ^ m - 1).factorial ≠ 0 := Nat.factorial_ne_zero _
  have hch_ne : Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1) ≠ 0 :=
    (Nat.choose_pos (by omega)).ne'
  have hprod_desc :
      (p ^ (m + 1) - 1).descFactorial (p ^ m - 1) =
        ∏ i ∈ Finset.range (p ^ m - 1), (p ^ (m + 1) - (i + 1)) := by
    have hrec : ∀ (n k : ℕ), n.descFactorial k = ∏ i ∈ Finset.range k, (n - i) := by
      intro n k
      induction k with
      | zero => simp
      | succ k ih =>
        rw [Nat.descFactorial_succ, Finset.prod_range_succ, ih, mul_comm]
    rw [hrec]
    refine Finset.prod_congr rfl fun i _ => by omega
  have hprod_fac :
      (p ^ m - 1).factorial = ∏ i ∈ Finset.range (p ^ m - 1), (i + 1) := by
    have hrec : ∀ k : ℕ, k.factorial = ∏ i ∈ Finset.range k, (i + 1) := by
      intro k
      induction k with
      | zero => simp
      | succ k ih =>
        rw [Nat.factorial_succ, Finset.prod_range_succ, ih, mul_comm]
    exact hrec (p ^ m - 1)
  have hv_desc := congrArg (multiplicity p) hdesc
  rw [Nat.multiplicity_mul hfac_ne hch_ne, hprod_desc, hprod_fac] at hv_desc
  have hne_lhs : ∀ i ∈ Finset.range (p ^ m - 1), p ^ (m + 1) - (i + 1) ≠ 0 := by
    intro i hi
    have := Finset.mem_range.mp hi
    omega
  have hne_rhs : ∀ i ∈ Finset.range (p ^ m - 1), i + 1 ≠ 0 := fun _ _ => Nat.succ_ne_zero _
  rw [multiplicity_finset_prod _ _ hne_lhs, multiplicity_finset_prod _ _ hne_rhs] at hv_desc
  have hsum_eq :
      ∑ i ∈ Finset.range (p ^ m - 1), multiplicity p (p ^ (m + 1) - (i + 1)) =
        ∑ i ∈ Finset.range (p ^ m - 1), multiplicity p (i + 1) := by
    refine Finset.sum_congr rfl fun i hi => ?_
    have := Finset.mem_range.mp hi
    exact multiplicity_pow_sub (by omega) (by omega)
  rw [hsum_eq] at hv_desc
  omega

/-- **Exact valuation `v_p(C(p^(m+1), p^m)) = 1`** for every prime `p` and `m : ℕ`. -/
theorem multiplicity_choose_pow_succ_pow (m : ℕ) :
    multiplicity p (Nat.choose (p ^ (m + 1)) (p ^ m)) = 1 := by
  have hpm_pos : 1 ≤ p ^ m := Nat.one_le_pow m p hp.out.pos
  have hpm1_pos : 1 ≤ p ^ (m + 1) := Nat.one_le_pow (m + 1) p hp.out.pos
  have habs :
      p ^ m * Nat.choose (p ^ (m + 1)) (p ^ m) =
        p ^ (m + 1) * Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1) :=
    mul_choose_eq_mul_choose_pred hpm1_pos hpm_pos
  have hch_eq :
      Nat.choose (p ^ (m + 1)) (p ^ m) = p * Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1) := by
    have hpow : p ^ (m + 1) = p ^ m * p := by rw [pow_succ]
    rw [hpow, mul_assoc] at habs
    exact Nat.eq_of_mul_eq_mul_left (by omega : 0 < p ^ m) habs
  have hpm_lt : p ^ m < p ^ (m + 1) := Nat.pow_lt_pow_right hp.out.one_lt (Nat.lt_succ_self m)
  have hch_pred_ne : Nat.choose (p ^ (m + 1) - 1) (p ^ m - 1) ≠ 0 :=
    (Nat.choose_pos (by omega)).ne'
  rw [hch_eq, Nat.multiplicity_mul hp.out.ne_zero hch_pred_ne,
    Nat.multiplicity_self hp.out.one_lt, multiplicity_choose_pow_sub_one m, add_zero]

/-- Iterated forward difference `(Δ^k f)(y)` on `ℕ → ℤ`. -/
def iterDelta : ℕ → (ℕ → ℤ) → ℕ → ℤ
  | 0, f, y => f y
  | k + 1, f, y => iterDelta k f (y + 1) - iterDelta k f y

lemma iterDelta_const_mul (k : ℕ) (c : ℤ) (f : ℕ → ℤ) (y : ℕ) :
    iterDelta k (fun x => c * f x) y = c * iterDelta k f y := by
  induction k generalizing y with
  | zero => rfl
  | succ k ih =>
    simp only [iterDelta, ih]
    ring

lemma iterDelta_finset_sum {ι : Type*} (s : Finset ι) (k : ℕ) (F : ι → ℕ → ℤ) (y : ℕ) :
    iterDelta k (fun x => ∑ j ∈ s, F j x) y = ∑ j ∈ s, iterDelta k (F j) y := by
  induction k generalizing y with
  | zero => rfl
  | succ k ih =>
    simp only [iterDelta, ih, Finset.sum_sub_distrib]

lemma iterDelta_choose (k d y : ℕ) :
    iterDelta k (fun x => (Nat.choose x d : ℤ)) y =
      if k ≤ d then (Nat.choose y (d - k) : ℤ) else 0 := by
  induction k generalizing d y with
  | zero =>
    simp [iterDelta]
  | succ k ih =>
    simp only [iterDelta, ih]
    by_cases hkd : k + 1 ≤ d
    · have hk : k ≤ d := by omega
      simp only [hk, hkd, ↓reduceIte]
      have hdk : d - k = (d - (k + 1)) + 1 := by omega
      rw [hdk, Nat.choose_succ_succ]
      push_cast
      ring
    · by_cases hk : k ≤ d
      · have heq : d = k := by omega
        subst heq
        simp [hkd]
      · simp [hk, hkd]

lemma iterDelta_choose_zero (k d : ℕ) :
    iterDelta k (fun x => (Nat.choose x d : ℤ)) 0 = if d = k then 1 else 0 := by
  rw [iterDelta_choose]
  by_cases hdk : d = k
  · subst hdk
    simp
  · by_cases hle : k ≤ d
    · have hpos : 0 < d - k := by omega
      obtain ⟨m, hm⟩ := Nat.exists_eq_add_of_le' hpos
      simp [hle, hdk, hm]
    · simp [hle, hdk]

lemma dvd_iterDelta_of_dvd_range {d : ℤ} {f : ℕ → ℤ} (k y : ℕ)
    (h : ∀ z, y ≤ z → z ≤ y + k → d ∣ f z) :
    d ∣ iterDelta k f y := by
  induction k generalizing y with
  | zero =>
    exact h y le_rfl (by omega)
  | succ k ih =>
    simp only [iterDelta]
    apply dvd_sub
    · exact ih (y + 1) (fun z h1 h2 => h z (by omega) (by omega))
    · exact ih y (fun z h1 h2 => h z h1 (by omega))

/-- **Sharpness at depth `2 + ⌊log_p r⌋` (`proof.md`):**
For every prime `p` and `1 ≤ r`, shifting by `h = p ^ (Nat.log p r + 1)` fails to
preserve `Nat.choose y r mod p²` uniformly: there exists `y ≤ r - p ^ Nat.log p r`
such that `C(y + p^(⌊log_p r⌋ + 1), r) ≢ C(y, r) (mod p²)`. -/
theorem freezing_depth_sharp {r : ℕ} (hr : 1 ≤ r) :
    ∃ y ≤ r - p ^ Nat.log p r,
      (Nat.choose (y + p ^ (Nat.log p r + 1)) r : ZMod (p ^ 2)) ≠
        (Nat.choose y r : ZMod (p ^ 2)) := by
  let m : ℕ := Nat.log p r
  let h : ℕ := p ^ (m + 1)
  have hpm_le : p ^ m ≤ r := Nat.pow_log_le_self p (by omega)
  let g : ℕ → ℤ := fun y => (Nat.choose (y + h) r : ℤ) - (Nat.choose y r : ℤ)
  by_contra hall
  push Not at hall
  have hdvd_y : ∀ y ≤ r - p ^ m, ((p ^ 2 : ℕ) : ℤ) ∣ g y := by
    intro y hy
    have hmod := hall y hy
    have hsub : (g y : ZMod (p ^ 2)) = 0 := by
      dsimp [g]
      push_cast
      rw [hmod, sub_self]
    exact (ZMod.intCast_zmod_eq_zero_iff_dvd (g y) (p ^ 2)).mp hsub
  have hdvd_delta : ((p ^ 2 : ℕ) : ℤ) ∣ iterDelta (r - p ^ m) g 0 :=
    dvd_iterDelta_of_dvd_range (r - p ^ m) 0 (fun z _ hz => hdvd_y z (by omega))
  -- Compute `iterDelta (r - p^m) g 0 = C(p^(m+1), p^m)` via Vandermonde.
  have hg_eq : g = fun y =>
      ∑ k ∈ Finset.range r, (Nat.choose h (r - k) : ℤ) * (Nat.choose y k : ℤ) := by
    funext y
    dsimp [g]
    have hvand : Nat.choose (y + h) r =
        ∑ k ∈ Finset.range (r + 1), Nat.choose y k * Nat.choose h (r - k) := by
      rw [Nat.add_choose_eq, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
        (fun a b => Nat.choose y a * Nat.choose h b)]
    rw [hvand, Finset.sum_range_succ]
    simp only [Nat.sub_self, Nat.choose_zero_right, mul_one, Nat.cast_add, add_sub_cancel_right,
      Nat.cast_sum, Nat.cast_mul]
    refine Finset.sum_congr rfl fun k _ => by ring
  have hdelta_val : iterDelta (r - p ^ m) g 0 = (Nat.choose h (p ^ m) : ℤ) := by
    rw [hg_eq, iterDelta_finset_sum]
    simp_rw [iterDelta_const_mul, iterDelta_choose_zero]
    have hmem : r - p ^ m ∈ Finset.range r := by
      rw [Finset.mem_range]
      have hpm_pos : 0 < p ^ m := pow_pos hp.out.pos m
      omega
    rw [Finset.sum_eq_single (r - p ^ m)]
    · simp only [↓reduceIte, mul_one]
      have hsub : r - (r - p ^ m) = p ^ m := by omega
      rw [hsub]
    · intro k _ hne
      simp [hne]
    · intro hnot
      exact absurd hmem hnot
  rw [hdelta_val] at hdvd_delta
  have hdvd_nat : p ^ 2 ∣ Nat.choose (p ^ (m + 1)) (p ^ m) :=
    Int.natCast_dvd_natCast.mp hdvd_delta
  have hpm_lt : p ^ m < p ^ (m + 1) := Nat.pow_lt_pow_right hp.out.one_lt (Nat.lt_succ_self m)
  have hch_ne : Nat.choose (p ^ (m + 1)) (p ^ m) ≠ 0 :=
    (Nat.choose_pos (le_of_lt hpm_lt)).ne'
  have h2le : 2 ≤ multiplicity p (Nat.choose (p ^ (m + 1)) (p ^ m)) :=
    (multiplicity_dvd_iff_le hch_ne).mp hdvd_nat
  rw [multiplicity_choose_pow_succ_pow m] at h2le
  omega

/-- **Exact Sharp Freezing-Depth Theorem:**
For every prime `p`, every degree `r ≥ 1`, and every depth `d ≥ 1`,
`y ↦ Nat.choose y r mod p²` is invariant under shifts by `p ^ (d - 1)` for all `y : ℕ`
if and only if `3 + Nat.log p r ≤ d`. -/
theorem sharp_freezing_depth_iff {r d : ℕ} (hr : 1 ≤ r) (hd : 1 ≤ d) :
    (∀ y : ℕ, (Nat.choose (y + p ^ (d - 1)) r : ZMod (p ^ 2)) =
        (Nat.choose y r : ZMod (p ^ 2))) ↔
      freezingDepth p r ≤ d := by
  unfold freezingDepth
  constructor
  · intro hall
    by_contra hlt
    push Not at hlt
    have hle : d - 1 ≤ Nat.log p r + 1 := by omega
    obtain ⟨k, hk⟩ := Nat.pow_dvd_pow p hle
    have hiter : ∀ (n y : ℕ),
        (Nat.choose (y + n * p ^ (d - 1)) r : ZMod (p ^ 2)) =
          (Nat.choose y r : ZMod (p ^ 2)) := by
      intro n
      induction n with
      | zero =>
        intro y
        simp
      | succ n ih =>
        intro y
        rw [Nat.succ_mul, ← Nat.add_assoc, hall (y + n * p ^ (d - 1)), ih y]
    obtain ⟨y, _, hy_ne⟩ := freezing_depth_sharp (p := p) hr
    have heq := hiter k y
    rw [mul_comm, ← hk] at heq
    exact hy_ne heq
  · intro hge y
    have hpow_dvd : p ^ (Nat.log p r + 2) ∣ p ^ (d - 1) := Nat.pow_dvd_pow p (by omega)
    exact choose_add_congr_mod_p_sq hpow_dvd

end Sharpness

end ArbitraryRankReduction
