module

public import RankTwoBSD.LocalMaps
public import RankTwoBSD.FixedPrime
public import RankTwoBSD.Tower
public import RankTwoBSD.Primary
public import Mathlib.NumberTheory.NumberField.Basic
public import Mathlib.RingTheory.Ideal.Over
public import Mathlib.Data.Set.Card

/-! Conditional finiteness over ℚ. The certificate records arithmetic hypotheses,
not a claim that certificates exist. Its conclusion concerns the classical Sha
carrier with local change of point coefficients from `Arithmetic`. -/

@[expose] public section

noncomputable section
namespace RankTwoBSD
open Arithmetic Filter
open scoped Topology

/-- Rational primes outside a finite exclusion set with [K:ℚ] distinct primes above them. -/
def completelySplit (K : Type) [Field K] [NumberField K] (excluded : Finset ℕ) : Set ℕ :=
  {r | r.Prime ∧ r ∉ excluded ∧
    ((Ideal.span ({(r : ℤ)} : Set ℤ)).primesOver (NumberField.RingOfIntegers K)).ncard =
      Module.finrank ℚ K}

abbrev rationalPrimes : Set ℕ := {r | r.Prime}

/-- The displayed equation is integral and has unit discriminant at a prime.
Using the given model can exclude finitely many extra places. -/
def goodModelAt (E : WeierstrassCurve ℚ) (r : ℕ) : Prop :=
  (∀ a ∈ [E.a₁, E.a₂, E.a₃, E.a₄, E.a₆], ¬ r ∣ a.den) ∧ ¬ (r : ℤ) ∣ E.Δ.num

/-- Arithmetic fields and inputs used at one nonexceptional prime. -/
structure PrimeTest {E : WeierstrassCurve ℚ} [E.IsElliptic] (D : FullPointLocalization E)
    (q : ℕ) [Fact q.Prime] where
  T : ResidualCoefficients E q
  localKummer : T.LocalKummerMaps
  exactKummer : ArithmeticKummerSequence T localKummer D
  aux : AuxiliaryPair
  auxAway : aux.first.val ≠ q ∧ aux.second.val ≠ q
  auxGood : goodModelAt E aux.first.val ∧ goodModelAt E aux.second.val
  localLines : Module.finrank (ZMod q) (localKummer (some aux.first)).range = 1 ∧
    Module.finrank (ZMod q) (localKummer (some aux.second)).range = 1
  onPoints : RationalPointQuotient E q ≃ₗ[ZMod q]
    (localKummer (some aux.first)).range × (localKummer (some aux.second)).range
  commute : (T.auxiliaryEval localKummer aux).comp exactKummer.kummer = onPoints.toLinearMap
  finiteKernel : FiniteDimensional (ZMod q) (T.auxiliaryEval localKummer aux).ker
  K : Type
  [fieldK : Field K]
  [numberK : NumberField K]
  M : Type
  [fieldM : Field M]
  [numberM : NumberField M]
  [algebraKM : Algebra K M]
  [tower : IsScalarTower ℚ K M]
  [finiteKM : FiniteDimensional K M]
  [galoisK : IsGalois ℚ K]
  [galoisM : IsGalois ℚ M]
  [galoisKM : IsGalois K M]
  kEmbedding : K →ₐ[ℚ] AlgebraicClosure ℚ
  fixesDivisionField : ∀ σ : Field.absoluteGaloisGroup ℚ,
    (∀ x : T.rep, T.rep.ρ σ x = x) ↔ ∀ a : K,
      (σ : AlgebraicClosure ℚ ≃ₐ[ℚ] AlgebraicClosure ℚ).toAlgHom (kEmbedding a) = kEmbedding a
  translations : (M ≃ₐ[K] M) ≃
    (Fin (Module.finrank (ZMod q) (T.auxiliaryEval localKummer aux).ker) → Fin 2 → ZMod q)
  excluded : Finset ℕ
  omitAux : q ∈ excluded ∧ aux.first.val ∈ excluded ∧ aux.second.val ∈ excluded
  omitBad : ∀ r, r.Prime → ¬ goodModelAt E r → r ∈ excluded
  nested : completelySplit M excluded ⊆ completelySplit K excluded
  baseChebotarev : Tendsto (relativeFrequency rationalPrimes (completelySplit K excluded)) atTop
    (𝓝 (1 / (Module.finrank ℚ K : ℝ)))
  topChebotarev : Tendsto (relativeFrequency rationalPrimes (completelySplit M excluded)) atTop
    (𝓝 (1 / (Module.finrank ℚ M : ℝ)))
  frobenius : ∀ r ∈ completelySplit K excluded, r ∈ completelySplit M excluded ↔
    T.kernelLocalization localKummer aux (primeIndex r) = 0
  comparison : ∀ r ∈ completelySplit K excluded,
    T.LocalComparison localKummer aux (primeIndex r)
  witnesses : Set ℕ
  onto : ∀ r ∈ completelySplit K excluded ∩ witnesses,
    Function.Surjective (T.localBoundary localKummer aux (primeIndex r))
  enough : 1 / (q : ℝ)^2 < relativeLowerNaturalDensity (completelySplit K excluded) witnesses

attribute [local instance] PrimeTest.fieldK PrimeTest.numberK PrimeTest.fieldM PrimeTest.numberM
  PrimeTest.algebraKM PrimeTest.tower PrimeTest.finiteKM PrimeTest.galoisKM

/-- The input does not contain `Sha[q] = 0`. It is deduced from the two
ordinary Chebotarev limits, the local comparison, and the witness density.
Note: given the other fields, the `enough` field is *equivalent* to
`Sha[q] = 0`: the surjective primes are exactly the primes split in `M`, of
relative density `q^(-2 dim Sha[q])` (synthesis/obligation1_uniformity.md,
Theorem A; formal core `enough_iff_auxiliaryKernel_trivial` in EnoughIff.lean,
not yet compiled as of 15 Dec 2026). -/
theorem PrimeTest.killsTorsion {E : WeierstrassCurve ℚ} [E.IsElliptic]
    {D : FullPointLocalization E} {q : ℕ} [Fact q.Prime] (b : PrimeTest D q) :
    Subsingleton (PrimeTorsion D.sha q) := by
  let := b.finiteKernel
  have density := translation_split_frequency ℚ b.K b.M b.translations
    (show completelySplit b.K b.excluded ⊆ rationalPrimes from fun _ hr => hr.1)
    b.nested b.baseChebotarev b.topChebotarev
  have vanishes := auxiliaryKernel_subsingleton_of_density
    (b.T.auxiliaryEval b.localKummer b.aux)
    (fun r => b.T.localBoundary b.localKummer b.aux (primeIndex r))
    (fun r => b.T.kernelLocalization b.localKummer b.aux (primeIndex r))
    _ _ _ b.comparison b.frobenius b.onto density b.enough
  exact residualSha_subsingleton b.exactKummer _ b.onPoints b.commute vanishes

local instance (p : Nat.Primes) : Fact p.val.Prime := ⟨p.property⟩

/-- Rational Kummer dimension formula and the finite-corank implication at an
exceptional prime. The intended spaces are H¹_f(ℚ,V_pE) and V_p Sha. -/
structure ExceptionalTest (H : Type*) [AddCommGroup H] (p : Nat.Primes) where
  SelV : Type
  [selAdd : AddCommGroup SelV]
  [selMod : Module ℚ_[p.val] SelV]
  [selFinite : FiniteDimensional ℚ_[p.val] SelV]
  ShaV : Type
  [shaAdd : AddCommGroup ShaV]
  [shaMod : Module ℚ_[p.val] ShaV]
  [shaFinite : FiniteDimensional ℚ_[p.val] ShaV]
  rankFormula : Module.finrank ℚ_[p.val] SelV = 2 + Module.finrank ℚ_[p.val] ShaV
  selmerRankTwo : Module.finrank ℚ_[p.val] SelV = 2
  finiteCorankControl : Subsingleton ShaV → Finite (AddCommGroup.primaryComponent H p.val)

theorem ExceptionalTest.finitePrimary {H : Type*} [AddCommGroup H] {p : Nat.Primes}
    (e : ExceptionalTest H p) : Finite (AddCommGroup.primaryComponent H p.val) := by
  let := e.shaAdd
  let := e.shaMod
  let := e.shaFinite
  have hg := e.rankFormula
  rw [e.selmerRankTwo] at hg
  apply e.finiteCorankControl
  exact (Module.finrank_zero_iff (R := ℚ_[p.val]) (M := e.ShaV)).mp (by omega)

/-- Conditional full finiteness for rank two. A certificate is required at every
prime outside a *single* finite exceptional set. -/
theorem finite_classicalSha {E : WeierstrassCurve ℚ} [E.IsElliptic]
    (D : FullPointLocalization E) (S : Finset ℕ) (onlyPrimes : ∀ p ∈ S, p.Prime)
    (torsion : ∀ x : D.sha, ∃ n : ℕ, 0 < n ∧ n • x = 0)
    (good : ∀ p : Nat.Primes, p.val ∉ S → Nonempty (PrimeTest D p.val))
    (exceptional : ∀ p : Nat.Primes, p.val ∈ S → Nonempty (ExceptionalTest D.sha p)) :
    Finite D.sha := by
  apply finite_of_primary_control S torsion
  · intro p hp hs x hx
    let : Fact p.Prime := ⟨hp⟩
    obtain ⟨b⟩ := good ⟨p, hp⟩ hs
    have hsub := b.killsTorsion
    let y : PrimeTorsion D.sha p := ⟨x, by
      change (p : ℤ) • x = 0
      simpa using hx⟩
    exact congrArg Subtype.val (hsub.elim y 0)
  · intro p hs
    obtain ⟨e⟩ := exceptional ⟨p, onlyPrimes p hs⟩ hs
    exact e.finitePrimary

end RankTwoBSD
