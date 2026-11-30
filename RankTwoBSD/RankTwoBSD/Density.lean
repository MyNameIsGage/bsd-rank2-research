module

public import Mathlib.Data.Nat.Count
public import Mathlib.Topology.MetricSpace.Pseudo.Lemmas
public import Mathlib.Topology.Order.LiminfLimsup

/-!
# Relative lower natural density at eligible primes

Prime sets are sets of natural numbers. At cutoff `N` both counts use the
ordinary ordering `p < N`. An arithmetic application takes `eligible` to be
the eligible split primes. The asserted limiting frequency of the
zero-localization set is an input to the threshold theorem.
-/

@[expose] public section

namespace RankTwoBSD

open Filter
open scoped Topology

/-- The number of elements of `s` strictly below `N`. -/
noncomputable def countBelow (s : Set ℕ) (N : ℕ) : ℕ := by
  classical
  exact Nat.count (· ∈ s) N

theorem countBelow_mono {s t : Set ℕ} (h : s ⊆ t) (N : ℕ) :
    countBelow s N ≤ countBelow t N := by
  classical
  exact Nat.count_mono_left (fun _ _ hk => h hk)

/-- Fraction of the eligible primes below `N` belonging to `event`.
Lean's real division gives zero before the first eligible prime. -/
noncomputable def relativeFrequency (eligible event : Set ℕ) (N : ℕ) : ℝ :=
  (countBelow (eligible ∩ event) N : ℝ) / (countBelow eligible N : ℝ)

theorem relativeFrequency_nonneg (eligible event : Set ℕ) (N : ℕ) :
    0 ≤ relativeFrequency eligible event N :=
  div_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _)

theorem relativeFrequency_le_one (eligible event : Set ℕ) (N : ℕ) :
    relativeFrequency eligible event N ≤ 1 := by
  apply div_le_one_of_le₀ _ (Nat.cast_nonneg _)
  exact Nat.cast_le.mpr (countBelow_mono Set.inter_subset_left N)

theorem relativeFrequency_mono {eligible s t : Set ℕ} (h : eligible ∩ s ⊆ t) (N : ℕ) :
    relativeFrequency eligible s N ≤ relativeFrequency eligible t N := by
  apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
  have h' : eligible ∩ s ⊆ eligible ∩ t := fun _ hx => ⟨hx.1, h hx⟩
  exact Nat.cast_le.mpr (countBelow_mono h' N)

/-- Liminf of the ordinary relative counting frequencies. -/
noncomputable def relativeLowerNaturalDensity (eligible event : Set ℕ) : ℝ :=
  liminf (relativeFrequency eligible event) atTop

/-- For a relative density, inclusion only needs to hold at eligible primes. -/
theorem relativeLowerNaturalDensity_mono {eligible s t : Set ℕ} (h : eligible ∩ s ⊆ t) :
    relativeLowerNaturalDensity eligible s ≤ relativeLowerNaturalDensity eligible t :=
  liminf_le_liminf (.of_forall (relativeFrequency_mono h))
    (isBoundedUnder_of_eventually_ge (.of_forall (relativeFrequency_nonneg eligible s)))
    (isCoboundedUnder_ge_of_le atTop (relativeFrequency_le_one eligible t))

/-- A witness can occur only at zero-localization primes. If the latter have
relative natural density `1 / q^(2*d)`, then a relative lower natural density
of witnesses strictly above `1 / q²` forces dimension zero. -/
theorem dimension_zero_of_density_gt {q d : ℕ} (hq : 2 ≤ q)
    {eligible witnesses zeroPlaces : Set ℕ} (hsub : eligible ∩ witnesses ⊆ zeroPlaces)
    (hlimit : Tendsto (relativeFrequency eligible zeroPlaces) atTop
      (𝓝 (1 / (q : ℝ) ^ (2 * d))))
    (hgt : 1 / (q : ℝ) ^ 2 < relativeLowerNaturalDensity eligible witnesses) : d = 0 := by
  have hbound := relativeLowerNaturalDensity_mono hsub
  change relativeLowerNaturalDensity eligible witnesses ≤
    liminf (relativeFrequency eligible zeroPlaces) atTop at hbound
  rw [hlimit.liminf_eq] at hbound
  by_contra hd
  have hdpos : 2 ≤ 2 * d := by omega
  have hqOne : (1 : ℝ) ≤ q := by exact_mod_cast (show 1 ≤ q by omega)
  have hqPos : (0 : ℝ) < q := lt_of_lt_of_le zero_lt_one hqOne
  exact (not_lt_of_ge (one_div_le_one_div_of_le (pow_pos hqPos 2)
    (pow_le_pow_right₀ hqOne hdpos))) (hgt.trans_le hbound)

end RankTwoBSD
