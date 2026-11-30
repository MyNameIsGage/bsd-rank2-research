module

public import Mathlib.Data.Nat.Factorization.Induction
public import Mathlib.GroupTheory.Torsion
public import Mathlib.RingTheory.Coprime.Lemmas

/-!
# Finiteness of a torsion abelian group from its primary parts

The arithmetic application takes `A` to be the Tate–Shafarevich group. The
proof uses an annihilator chosen separately for each element. It therefore
requires neither finite generation nor a common bound on the exponent.
-/

@[expose] public section

namespace RankTwoBSD

variable {A : Type*} [AddCommGroup A]

/-- Injectivity at zero for multiplication by `p` propagates to every power. -/
theorem eq_zero_of_prime_power_nsmul {p : ℕ}
    (hp : ∀ x : A, p • x = 0 → x = 0) (k : ℕ) (x : A)
    (hx : p ^ k • x = 0) : x = 0 := by
  induction k with
  | zero => simpa using hx
  | succ k ih =>
    apply ih
    apply hp
    simpa only [pow_succ', mul_smul] using hx

/-- A subgroup containing every primary component contains every torsion element.
The coprime induction step splits a single element by Bézout's identity. -/
theorem mem_of_primary_le (H : AddSubgroup A)
    (hPrimary : ∀ p : ℕ, p.Prime → AddCommGroup.primaryComponent A p ≤ H)
    (x : A) (hTor : ∃ n : ℕ, 0 < n ∧ n • x = 0) : x ∈ H := by
  obtain ⟨n, hn, hx⟩ := hTor
  suffices h : ∀ m : ℕ, 0 < m → ∀ y : A, m • y = 0 → y ∈ H from h n hn x hx
  refine Nat.recOnPrimeCoprime ?_ ?_ ?_
  · intro h
    exact (Nat.lt_irrefl _ h).elim
  · intro p k hp _ y hy
    exact hPrimary p hp (AddCommGroup.mem_primaryComponent.mpr ⟨k, hy⟩)
  · intro a b ha hb hab ihA ihB _ y hy
    have hby : b • y ∈ H := ihA (Nat.zero_lt_one.trans ha) _ (by rwa [← mul_smul])
    have hay : a • y ∈ H := ihB (Nat.zero_lt_one.trans hb) _ (by rwa [← mul_smul, Nat.mul_comm])
    obtain ⟨u, v, huv⟩ := hab.isCoprime
    have hsum := H.add_mem (H.zsmul_mem hay u) (H.zsmul_mem hby v)
    have hsplit : u • (a • y) + v • (b • y) = y := by
      calc
        _ = (u * (a : ℤ) + v * (b : ℤ)) • y := by
          rw [add_smul, mul_smul, mul_smul, natCast_zsmul, natCast_zsmul]
        _ = y := by rw [huv, one_smul]
    exact hsplit ▸ hsum

/-- Vanishing of `A[p]` off a finite set and finiteness of the full primary
components on that set imply finiteness of a torsion abelian group. -/
theorem finite_of_primary_control (S : Finset ℕ)
    (hTor : ∀ x : A, ∃ n : ℕ, 0 < n ∧ n • x = 0)
    (hAway : ∀ p : ℕ, p.Prime → p ∉ S → ∀ x : A, p • x = 0 → x = 0)
    (hExceptional : ∀ p ∈ S, Finite (AddCommGroup.primaryComponent A p)) :
    Finite A := by
  classical
  let C (p : S) := AddCommGroup.primaryComponent A p.val
  let (p : S) : Finite (C p) := hExceptional p.val p.property
  let total : ((p : S) → C p) →+ A :=
    { toFun := fun z => ∑ p, (z p : A)
      map_zero' := by simp
      map_add' := by intros; simp [Finset.sum_add_distrib] }
  apply Finite.of_surjective total
  intro x
  refine mem_of_primary_le total.range ?_ x (hTor x)
  intro p hp y hy
  by_cases hs : p ∈ S
  · let i : S := ⟨p, hs⟩
    let t : C i := ⟨y, hy⟩
    refine ⟨Pi.single i t, ?_⟩
    change (∑ j, (((Pi.single i t : (r : S) → C r) j) : A)) = y
    rw [Finset.sum_eq_single i]
    · simp [t]
    · intro j _ hji
      simp [Pi.single_eq_of_ne hji]
    · simp
  · obtain ⟨k, hk⟩ := AddCommGroup.mem_primaryComponent.mp hy
    rw [eq_zero_of_prime_power_nsmul (hAway p hp hs) k y hk]
    exact total.range.zero_mem

end RankTwoBSD
