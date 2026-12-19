module

public import RankTwoBSD.Finiteness
public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

/-! A fixed-prime Ota–Rubin implication on the arithmetic carriers of this package.
The ray symbols, descent, local duality and mixed derivative comparison are inputs. -/

@[expose] public section

noncomputable section
namespace RankTwoBSD.TameWitness

open Arithmetic
variable {E : WeierstrassCurve ℚ} {q : ℕ} [Fact q.Prime]

/-- At good reduction away from q, splitting on E[q] means that the entire
local decomposition group acts trivially. -/
structure SplitPrime (T : ResidualCoefficients E q) where
  prime : Nat.Primes
  large : 3 < q
  away : prime.val ≠ q
  goodQ : goodModelAt E q
  goodR : goodModelAt E prime.val
  ray : q ^ 2 ∣ prime.val - 1
  split (σ : Field.absoluteGaloisGroup (Completion (some prime))) (x : T.rep) :
    T.rep.ρ (decompositionMap (some prime) σ) x = x

/-- The inverse-log quadratic Mazur–Tate digit of the supplied symbol table.
A Fin q value specifies the representative between 0 and q − 1. -/
def quadraticMoment {r : ℕ} [NeZero r] (inverseLog : (ZMod r)ˣ → Fin q)
    (symbol : (ZMod r)ˣ → ZMod q) : ZMod q :=
  ∑ a, ((inverseLog a).val.choose 2 : ZMod q) * symbol a

abbrev atPrime (q : ℕ) [h : Fact q.Prime] : RationalPlace := some ⟨q, h.out⟩

local instance (r : Nat.Primes) : NeZero r.val := ⟨r.property.ne_zero⟩

/-- The local comparisons at a single eligible r. The only use of auxiliary primes
in the formal argument is through mixedComparison: a nonzero strict class with
Selmer excess would produce a global pairing with exactly one nonzero local term. -/
structure Comparisons (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps)
    (r : SplitPrime T) where
  inverseLog : (ZMod r.prime.val)ˣ → Fin q
  symbol : (ZMod r.prime.val)ˣ → ZMod q
  derivedClass : continuousCohomology 1 T.rep
  atQ : continuousCohomology 1 (T.LocalRep (atPrime q)) →ₗ[ZMod q] ZMod q
  otaMoment : quadraticMoment inverseLog symbol =
    -atQ (T.localization (atPrime q) derivedClass)
  finiteLine : (δ (atPrime q)).range ≃ₗ[ZMod q] ZMod q
  finitePlane : (δ (some r.prime)).range ≃ₗ[ZMod q] (Fin 2 → ZMod q)
  pairAtR : (δ (some r.prime)).range →ₗ[ZMod q] ZMod q
  pointReciprocity (x : T.selmer δ) :
    pairAtR (T.selmerLocalization δ (some r.prime) x) =
      finiteLine (T.selmerLocalization δ (atPrime q) x) * quadraticMoment inverseLog symbol
  localTerms : continuousCohomology 1 T.rep → T.selmer δ → RationalPlace →₀ ZMod q
  globalReciprocity (c : continuousCohomology 1 T.rep) (x : T.selmer δ) :
    (localTerms c x).sum (fun _ a => a) = 0
  mixedComparison (excess : 3 ≤ Module.finrank (ZMod q) (T.selmer δ))
      (hc : derivedClass ≠ 0) (x : T.selmer δ) (hx : x ≠ 0)
      (hq : T.selmerLocalization δ (atPrime q) x = 0)
      (hr : T.selmerLocalization δ (some r.prime) x = 0) :
    ∃ (c : continuousCohomology 1 T.rep) (t : Nat.Primes) (a : ZMod q),
      a ≠ 0 ∧ localTerms c x = Finsupp.single (some t) a

variable {T : ResidualCoefficients E q} {δ : T.LocalKummerMaps} {r : SplitPrime T}
variable (b : Comparisons T δ r)

/-- Excess dimension would force an injection into the two-dimensional finite
condition at r. Global reciprocity rules out a nonzero element in its kernel. -/
theorem selmer_finrank_le_two (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) :
    Module.finrank (ZMod q) (T.selmer δ) ≤ 2 := by
  by_contra! excess
  have hc : b.derivedClass ≠ 0 := by
    intro h
    exact witness (by rw [b.otaMoment, h, map_zero, map_zero, neg_zero])
  let loc := b.finitePlane.toLinearMap.comp (T.selmerLocalization δ (some r.prime))
  have hinj : Function.Injective loc := by
    apply LinearMap.ker_eq_bot.mp
    apply LinearMap.ker_eq_bot'.mpr
    intro x hx
    have hr := b.finitePlane.map_eq_zero_iff.mp hx
    have pairing := b.pointReciprocity x
    rw [hr, map_zero] at pairing
    have hq := b.finiteLine.map_eq_zero_iff.mp ((mul_eq_zero.mp pairing.symm).resolve_right witness)
    by_contra h
    obtain ⟨c, t, a, ha, hs⟩ := b.mixedComparison excess hc x h hq hr
    have total := b.globalReciprocity c x
    rw [hs, Finsupp.sum_single_index (by rfl)] at total
    exact ha total
  have upper := LinearMap.finrank_le_finrank_of_injective hinj
  rw [Module.finrank_fin_fun] at upper
  omega

variable [E.IsElliptic] {D : FullPointLocalization E}
variable [FiniteDimensional (ZMod q) (T.selmer δ)]

/-- The rational Kummer image exhausts the residual Selmer group. -/
theorem kummer_surjective_of_finrank_le_two (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod q) (RationalPointQuotient E q) = 2)
    (upper : Module.finrank (ZMod q) (T.selmer δ) ≤ 2) : Function.Surjective seq.kummer := by
  apply LinearMap.range_eq_top.mp
  apply Submodule.eq_top_of_finrank_eq
  rw [LinearMap.finrank_range_of_inj seq.kummer_injective]
  have lower := LinearMap.finrank_le_finrank_of_injective seq.kummer_injective
  omega

omit [FiniteDimensional (ZMod q) (T.selmer δ)] in
/-- Exactness kills Sha[q]. Injectivity at zero of multiplication by q then
kills each element annihilated by a power of q, with no common exponent bound. -/
theorem sha_primary_eq_bot_of_kummer_surjective (seq : ArithmeticKummerSequence T δ D)
    (surj : Function.Surjective seq.kummer) :
    AddCommGroup.primaryComponent D.sha q = ⊥ := by
  have kills : ∀ x : D.sha, q • x = 0 → x = 0 := by
    intro x hx
    let y : PrimeTorsion D.sha q := ⟨x, by
      change (q : ℤ) • x = 0
      simpa using hx⟩
    obtain ⟨s, hs⟩ := seq.quotient_surjective y
    obtain ⟨m, hm⟩ := surj s
    have hy : y = 0 := by rw [← hs, ← hm, seq.quotient_kummer]
    exact congrArg Subtype.val hy
  apply le_antisymm _ bot_le
  intro x hx
  obtain ⟨n, hn⟩ := AddCommGroup.mem_primaryComponent.mp hx
  exact AddSubgroup.mem_bot.mpr (eq_zero_of_prime_power_nsmul kills n x hn)

/-- The rational Kummer image exhausts the residual Selmer group. -/
theorem kummer_surjective (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod q) (RationalPointQuotient E q) = 2)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) : Function.Surjective seq.kummer := by
  exact kummer_surjective_of_finrank_le_two seq rankTwo (selmer_finrank_le_two b witness)

/-- Exactness kills Sha[q]. Injectivity at zero of multiplication by q then
kills each element annihilated by a power of q, with no common exponent bound. -/
theorem sha_primary_eq_bot (seq : ArithmeticKummerSequence T δ D)
    (rankTwo : Module.finrank (ZMod q) (RationalPointQuotient E q) = 2)
    (witness : quadraticMoment b.inverseLog b.symbol ≠ 0) :
    AddCommGroup.primaryComponent D.sha q = ⊥ := by
  exact sha_primary_eq_bot_of_kummer_surjective seq (kummer_surjective b seq rankTwo witness)

end RankTwoBSD.TameWitness
