module

public import RankTwoBSD.Arithmetic
public import RankTwoBSD.PoitouTate

/-!
# Arithmetic local maps in the fixed-prime comparison

The finite local condition is the range of the supplied local Kummer map.
All localizations below are restrictions in continuous cohomology. The
Poitou–Tate isomorphism remains an arithmetic input.
-/

@[expose] public section

noncomputable section

namespace RankTwoBSD.Arithmetic

/-- Two distinct finite places at which the global Selmer group is evaluated. -/
structure AuxiliaryPair where
  first : Nat.Primes
  second : Nat.Primes
  distinct : first ≠ second

/-- Total index for natural-number density statements restricted to primes.
Composite numbers and 0, 1 are sent to 2. -/
def primeIndex (n : ℕ) : Nat.Primes :=
  if h : n.Prime then ⟨n, h⟩ else ⟨2, Nat.prime_two⟩

theorem primeIndex_of_prime (n : ℕ) (hn : n.Prime) : primeIndex n = ⟨n, hn⟩ := by
  apply Subtype.ext
  simp [primeIndex, hn]

namespace ResidualCoefficients

variable {E : WeierstrassCurve ℚ} {q : ℕ} [Fact q.Prime]
variable (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps)

/-- Localization from the classical residual Selmer group to the finite condition. -/
def selmerLocalization (v : RationalPlace) :
    T.selmer δ →ₗ[ZMod q] (δ v).range :=
  ((T.localization v).comp (T.selmer δ).subtype).codRestrict _ fun c =>
    (T.mem_selmer δ c.1).mp c.2 v

/-- Joint localization at the two auxiliary primes. -/
def auxiliaryEval (A : AuxiliaryPair) :
    T.selmer δ →ₗ[ZMod q] (δ (some A.first)).range × (δ (some A.second)).range :=
  (T.selmerLocalization δ (some A.first)).prod (T.selmerLocalization δ (some A.second))

theorem mem_auxiliaryKernel (A : AuxiliaryPair) (c : T.selmer δ) :
    c ∈ (T.auxiliaryEval δ A).ker ↔
      T.localization (some A.first) c.1 = 0 ∧ T.localization (some A.second) c.1 = 0 := by
  change (T.selmerLocalization δ (some A.first) c, T.selmerLocalization δ (some A.second) c) =
    (0, 0) ↔ _
  constructor
  · intro h
    exact ⟨congrArg Subtype.val (congrArg Prod.fst h),
      congrArg Subtype.val (congrArg Prod.snd h)⟩
  · rintro ⟨h₁, h₂⟩
    exact Prod.ext (Subtype.ext h₁) (Subtype.ext h₂)

/-- Allow unrestricted local classes at both auxiliary places and at `r`.
The intersection includes the real local condition and all remaining finite ones. -/
def relaxedAt (A : AuxiliaryPair) (r : Nat.Primes) :
    Submodule (ZMod q) (continuousCohomology 1 T.rep) :=
  ⨅ (v : {w : RationalPlace // w ≠ some A.first ∧ w ≠ some A.second ∧ w ≠ some r}),
    (δ v.1).range.comap (T.localization v.1)

theorem mem_relaxedAt (A : AuxiliaryPair) (r : Nat.Primes) (c : continuousCohomology 1 T.rep) :
    c ∈ T.relaxedAt δ A r ↔ ∀ v : RationalPlace, v ≠ some A.first → v ≠ some A.second →
      v ≠ some r → T.localization v c ∈ (δ v).range := by
  change c ∈ (⨅ (v : {w : RationalPlace // w ≠ some A.first ∧ w ≠ some A.second ∧ w ≠ some r}),
    (δ v.1).range.comap (T.localization v.1)) ↔ _
  rw [Submodule.mem_iInf]
  constructor
  · intro h v h₁ h₂ h₃
    exact h ⟨v, h₁, h₂, h₃⟩
  · intro h v
    exact h v.1 v.2.1 v.2.2.1 v.2.2.2

/-- The singular boundary is localization at `r` followed by the quotient by the finite condition. -/
def localBoundary (A : AuxiliaryPair) (r : Nat.Primes) :
    T.relaxedAt δ A r →ₗ[ZMod q] continuousCohomology 1 (T.LocalRep (some r)) ⧸ (δ (some r)).range :=
  singularBoundary (δ (some r)).range ((T.localization (some r)).comp (T.relaxedAt δ A r).subtype)

/-- Restrict localization at `r` to the global kernel of the two auxiliary evaluations. -/
def kernelLocalization (A : AuxiliaryPair) (r : Nat.Primes) :
    (T.auxiliaryEval δ A).ker →ₗ[ZMod q] (δ (some r)).range :=
  (T.selmerLocalization δ (some r)).comp (T.auxiliaryEval δ A).ker.subtype

/-- Poitou–Tate identifies the dual of the actual boundary cokernel with the local image of C. -/
abbrev LocalComparison (A : AuxiliaryPair) (r : Nat.Primes) :=
  PoitouTateComparison (T.localBoundary δ A r) (T.kernelLocalization δ A r)

/-- Pull evaluation on the cokernel back to global classes through their local image. -/
def kernelCokernelPairing (A : AuxiliaryPair) (r : Nat.Primes) (pt : T.LocalComparison δ A r) :
    (T.auxiliaryEval δ A).ker →ₗ[ZMod q]
      Module.Dual (ZMod q) ((continuousCohomology 1 (T.LocalRep (some r)) ⧸
        (δ (some r)).range) ⧸ (T.localBoundary δ A r).range) :=
  pt.symm.toLinearMap.comp (T.kernelLocalization δ A r).rangeRestrict

/-- A global class annihilates the cokernel precisely when its localization at `r` vanishes. -/
theorem kernelCokernelPairing_eq_zero_iff (A : AuxiliaryPair) (r : Nat.Primes)
    (pt : T.LocalComparison δ A r) (c : (T.auxiliaryEval δ A).ker) :
    T.kernelCokernelPairing δ A r pt c = 0 ↔ T.kernelLocalization δ A r c = 0 := by
  change pt.symm ((T.kernelLocalization δ A r).rangeRestrict c) = 0 ↔ _
  rw [pt.symm.map_eq_zero_iff]
  exact ⟨fun h => congrArg Subtype.val h, fun h => Subtype.ext h⟩

end ResidualCoefficients

end RankTwoBSD.Arithmetic
