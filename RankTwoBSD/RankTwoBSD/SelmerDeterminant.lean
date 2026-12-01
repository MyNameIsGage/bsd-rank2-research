module

public import RankTwoBSD.Arithmetic
public import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
# Calibrated Selmer determinants and the first nonzero residual digit

The matrices below use one basis of the whole classical Selmer group. The
finite–singular comparison, singular reciprocity and modular primitivity are
arithmetic inputs. The path comparison, cancellation of normalization factors,
determinant criterion, minimization and Kummer dimension calculation are proved here.
-/

@[expose] public section

namespace RankTwoBSD.SelmerDeterminant

open RankTwoBSD.Arithmetic

variable {F : Type*} [Field F] {k : ℕ}

abbrev LocalMatrix (F : Type*) (k : ℕ) := Matrix (Fin k) (Fin k) F

/-- Pull the local diagonal Tate pairing back along the localization matrix. -/
def pairingMatrix (U : LocalMatrix F k) (b : Fin k → Fˣ) : LocalMatrix F k :=
  U.transpose * Matrix.diagonal (fun i ↦ (b i : F)) * U

theorem pairingMatrix_det (U : LocalMatrix F k) (b : Fin k → Fˣ) :
    (pairingMatrix U b).det = U.det ^ 2 * ∏ i, (b i : F) := by
  rw [pairingMatrix, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose,
    Matrix.det_diagonal, pow_two]
  ac_rfl

theorem pairingMatrix_det_ne_zero_iff (U : LocalMatrix F k) (b : Fin k → Fˣ) :
    (pairingMatrix U b).det ≠ 0 ↔ Function.Injective U.mulVec := by
  rw [pairingMatrix_det, Matrix.mulVec_injective_iff_isUnit, U.isUnit_iff_isUnit_det,
    isUnit_iff_ne_zero]
  have hb : ∏ i, (b i : F) ≠ 0 := Finset.prod_ne_zero_iff.mpr fun i _ ↦ (b i).ne_zero
  simp [hb]

/-- In coordinates on a core line, the strict localization kernel embeds into
the line and has zero singular projection at q. The projected Kato element is
the residual digit up to the fixed reciprocity unit. -/
structure CoreProjection (U : LocalMatrix F k) (digit : F) where
  strict : LinearMap.ker U.mulVecLin →ₗ[F] F
  strict_injective : Function.Injective strict
  singular : F
  strict_killed : ∀ x, singular * strict x = 0
  kato : F
  reciprocityUnit : Fˣ
  reciprocity : singular * kato = (reciprocityUnit : F) * digit

theorem CoreProjection.injective_of_nonzero {U : LocalMatrix F k} {digit : F}
    (P : CoreProjection U digit) (hd : digit ≠ 0) : Function.Injective U.mulVec := by
  have hs : P.singular ≠ 0 := fun h ↦ by
    have he := P.reciprocity
    rw [h, zero_mul] at he
    exact (mul_ne_zero P.reciprocityUnit.ne_zero hd) he.symm
  apply (LinearMap.ker_eq_bot (f := U.mulVecLin)).mp
  apply LinearMap.ker_eq_bot'.mpr
  intro x hx
  let v : LinearMap.ker U.mulVecLin := ⟨x, hx⟩
  have hv : v = 0 := P.strict_injective (by
    rw [map_zero]
    exact (mul_eq_zero.mp (P.strict_killed v)).resolve_left hs)
  exact congrArg Subtype.val hv

/-- A finite core path comparing two transverse endpoints. All scalars are in
chosen vertex-line coordinates. Both sections satisfy the same edge law. The
cofactor endpoint identities are the arithmetic complementary-minor comparison
in Tate-dual coordinates. The two units allow independent common normalizations
of modular reciprocity and of the chosen cofactor volume along this path. -/
structure CorePath (digit₀ digit D₀ D : F) where
  Vertex : Type*
  edge : Vertex → Vertex → Prop
  first : Vertex
  last : Vertex
  path : Relation.ReflTransGen edge first last
  kato : Vertex → F
  cofactor : Vertex → F
  transport : ∀ {v w}, edge v w → ∃ t : Fˣ,
    kato w = (t : F) * kato v ∧ cofactor w = (t : F) * cofactor v
  projection₀ : F
  projection : F
  reciprocityUnit : Fˣ
  volumeUnit : Fˣ
  kato_first : projection₀ * kato first = (reciprocityUnit : F) * digit₀
  kato_last : projection * kato last = (reciprocityUnit : F) * digit
  cofactor_first : projection₀ * cofactor first = (volumeUnit : F) * D₀
  cofactor_last : projection * cofactor last = (volumeUnit : F) * D

theorem CorePath.cross_mul {digit₀ digit D₀ D : F} (P : CorePath digit₀ digit D₀ D) :
    digit * D₀ = digit₀ * D := by
  have invariant {v} (h : Relation.ReflTransGen P.edge P.first v) :
      P.kato v * P.cofactor P.first = P.kato P.first * P.cofactor v := by
    induction h with
    | refl => rfl
    | tail _ hedge ih =>
      obtain ⟨t, ha, hb⟩ := P.transport hedge
      rw [ha, hb, mul_assoc, ih]
      ac_rfl
  apply mul_left_cancel₀ (mul_ne_zero P.reciprocityUnit.ne_zero P.volumeUnit.ne_zero)
  calc
    _ = ((P.reciprocityUnit : F) * digit) * ((P.volumeUnit : F) * D₀) := by ac_rfl
    _ = (P.projection * P.projection₀) * (P.kato P.last * P.cofactor P.first) := by
      rw [← P.kato_last, ← P.cofactor_first]
      ac_rfl
    _ = (P.projection * P.projection₀) * (P.kato P.first * P.cofactor P.last) := by
      rw [invariant P.path]
    _ = ((P.reciprocityUnit : F) * digit₀) * ((P.volumeUnit : F) * D) := by
      rw [← P.kato_first, ← P.cofactor_last]
      ac_rfl
    _ = _ := by ac_rfl

/-- Calibration against a single transverse unit reference. The residual stub
theorem gives zero at a non-core support; at a core support use `CoreProjection`.
Graph connectivity and the cofactor and reciprocity comparisons provide the
path when localization is injective. No digit ratio is assumed. -/
theorem calibrated_det_nonvanishing
    (U₀ U : LocalMatrix F k) (b₀ b : Fin k → Fˣ) (digit₀ digit : F)
    (reference_full : Function.Injective U₀.mulVec) (reference_unit : digit₀ ≠ 0)
    (stub_or_core : digit = 0 ∨ Nonempty (CoreProjection U digit))
    (comparison : Function.Injective U.mulVec →
      Nonempty (CorePath digit₀ digit (pairingMatrix U₀ b₀).det (pairingMatrix U b).det)) :
    digit = digit₀ / (pairingMatrix U₀ b₀).det * (pairingMatrix U b).det ∧
      (digit ≠ 0 ↔ Function.Injective U.mulVec) := by
  have h₀ := (pairingMatrix_det_ne_zero_iff U₀ b₀).mpr reference_full
  have formula : digit = digit₀ / (pairingMatrix U₀ b₀).det * (pairingMatrix U b).det := by
    by_cases h : Function.Injective U.mulVec
    · obtain ⟨P⟩ := comparison h
      rw [div_mul_eq_mul_div, eq_div_iff h₀]
      exact P.cross_mul
    · have hd : digit = 0 := by
        rcases stub_or_core with hz | hP
        · exact hz
        · obtain ⟨P⟩ := hP
          exact by_contra fun hn ↦ h (P.injective_of_nonzero hn)
      have hD := not_ne_iff.mp (mt (pairingMatrix_det_ne_zero_iff U b).mp h)
      rw [hd, hD, mul_zero]
  refine ⟨formula, ?_⟩
  rw [formula, mul_ne_zero_iff, pairingMatrix_det_ne_zero_iff]
  simp [reference_unit, h₀]

variable {Prime : Type*} {q : ℕ} [Fact q.Prime]

/-- The entries are the local coordinates of one fixed global Selmer basis. -/
noncomputable def localizationMatrix {Sel : Type*} [AddCommGroup Sel] [Module F Sel]
    (basis : Module.Basis (Fin k) F Sel) (loc : Sel →ₗ[F] (Fin k → F)) : LocalMatrix F k :=
  LinearMap.toMatrix' (loc.comp basis.equivFun.symm.toLinearMap)

theorem localizationMatrix_injective_iff {Sel : Type*} [AddCommGroup Sel] [Module F Sel]
    (basis : Module.Basis (Fin k) F Sel) (loc : Sel →ₗ[F] (Fin k → F)) :
    Function.Injective (localizationMatrix basis loc).mulVec ↔ Function.Injective loc := by
  have h : (localizationMatrix basis loc).mulVec = loc ∘ basis.equivFun.symm := by
    funext x
    exact LinearMap.toMatrix'_mulVec _ x
  rw [h, Function.Injective.of_comp_iff' _ basis.equivFun.symm.bijective]

/-- Apply the matrix comparison to the supplied localizations on the actual
classical Selmer group, with one common basis for both supports. -/
theorem calibrated_selmer_localization {E : WeierstrassCurve ℚ}
    (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps)
    (basis : Module.Basis (Fin k) (ZMod q) (T.selmer δ))
    (loc₀ loc : T.selmer δ →ₗ[ZMod q] (Fin k → ZMod q)) (b₀ b : Fin k → (ZMod q)ˣ)
    (digit₀ digit : ZMod q) (reference_full : Function.Injective loc₀)
    (reference_unit : digit₀ ≠ 0)
    (stub_or_core : digit = 0 ∨ Nonempty (CoreProjection (localizationMatrix basis loc) digit))
    (comparison : Function.Injective loc → Nonempty (CorePath digit₀ digit
      (pairingMatrix (localizationMatrix basis loc₀) b₀).det
      (pairingMatrix (localizationMatrix basis loc) b).det)) :
    digit = digit₀ / (pairingMatrix (localizationMatrix basis loc₀) b₀).det *
      (pairingMatrix (localizationMatrix basis loc) b).det ∧
      (digit ≠ 0 ↔ Function.Injective loc) := by
  have H := calibrated_det_nonvanishing _ _ b₀ b digit₀ digit
    ((localizationMatrix_injective_iff basis loc₀).mpr reference_full) reference_unit stub_or_core
    (fun h ↦ comparison ((localizationMatrix_injective_iff basis loc).mp h))
  exact ⟨H.1, H.2.trans (localizationMatrix_injective_iff basis loc)⟩

/-- The ideal-content input can come from a primitive modular system or an
applicable Tamagawa defect theorem. Reduction of the integral content identity
puts the Tamagawa product in the ideal of all digits, without choosing a support. -/
theorem exists_unit_digit_of_content (digit : Finset Prime → ZMod q) (tamagawa : ℕ)
    (content : (tamagawa : ZMod q) ∈ Ideal.span (Set.range digit))
    (good : ¬ q ∣ tamagawa) : ∃ I, digit I ≠ 0 := by
  by_contra! h
  have hz : Ideal.span (Set.range digit) ≤ ⊥ := by
    apply Ideal.span_le.mpr
    rintro _ ⟨I, rfl⟩
    exact h I
  exact good ((ZMod.natCast_eq_zero_iff _ _).mp (hz content))

/-- The reverse content inclusion is a separate arithmetic assumption. When
q divides the Tamagawa product it forces every residual digit to vanish. -/
theorem no_unit_digit_of_tamagawa_defect (digit : Finset Prime → ZMod q) (tamagawa : ℕ)
    (content : Ideal.span (Set.range digit) ≤ Ideal.span {(tamagawa : ZMod q)})
    (bad : q ∣ tamagawa) : ∀ I, digit I = 0 := by
  rw [(ZMod.natCast_eq_zero_iff _ _).mpr bad, Ideal.span_singleton_zero] at content
  intro I
  exact content (Ideal.subset_span (Set.mem_range_self I))

/-- All finsets of the specified eligible primes are allowed, including the
empty support. The value is used only with an existence proof. -/
noncomputable def minimalLength (digit : Finset Prime → ZMod q) (existsUnit : ∃ I, digit I ≠ 0) :
    ℕ := by
  classical
  exact Nat.find (show ∃ n, ∃ I, I.card = n ∧ digit I ≠ 0 from
    existsUnit.elim fun I h ↦ ⟨I.card, I, rfl, h⟩)

/-- A cardinality-minimizing unit support is divisibility-minimal. Sakamoto's
localization isomorphism at such a support (Theorem 1.5 in the ordinary setting)
therefore computes the minimum, even when the empty support attains it. -/
theorem minimalLength_eq_selmer_finrank {Sel : Type*} [AddCommGroup Sel] [Module (ZMod q) Sel]
    (digit : Finset Prime → ZMod q) (existsUnit : ∃ I, digit I ≠ 0)
    (loc : (I : Finset Prime) → Sel →ₗ[ZMod q] (I → ZMod q))
    (minimal_iso : ∀ I, digit I ≠ 0 → (∀ J ⊂ I, digit J = 0) → Function.Bijective (loc I)) :
    minimalLength digit existsUnit = Module.finrank (ZMod q) Sel := by
  classical
  let witness : ∃ n, ∃ I, I.card = n ∧ digit I ≠ 0 :=
    existsUnit.elim fun I h ↦ ⟨I.card, I, rfl, h⟩
  change Nat.find witness = _
  obtain ⟨I, hcard, hunit⟩ := Nat.find_spec witness
  have hmin (J : Finset Prime) (hJ : J ⊂ I) : digit J = 0 := by
    by_contra hn
    have le := Nat.find_min' witness (show ∃ S, S.card = J.card ∧ digit S ≠ 0 from ⟨J, rfl, hn⟩)
    exact (not_lt_of_ge le) (hcard ▸ Finset.card_lt_card hJ)
  let e := LinearEquiv.ofBijective (loc I) (minimal_iso I hunit hmin)
  rw [← hcard, e.finrank_eq]
  simp

/-- Rank-nullity in the residual Kummer sequence. -/
theorem kummer_finrank {MW Sel Sha : Type*} [AddCommGroup MW] [Module F MW]
    [AddCommGroup Sel] [Module F Sel] [Module.Finite F Sel]
    [AddCommGroup Sha] [Module F Sha] (D : KummerSequence F MW Sel Sha) :
    Module.finrank F Sel = Module.finrank F MW + Module.finrank F Sha := by
  have h := D.quotient.finrank_range_add_finrank_ker
  rw [LinearMap.range_eq_top.mpr D.quotient_surjective, finrank_top,
    ← D.range_eq_ker, LinearMap.finrank_range_of_inj D.kummer_injective, add_comm] at h
  exact h.symm

/-- The minimal-length law for the classical residual Selmer group and actual
Sha[q]. The rational-point basis dimension is the Mordell–Weil rank when
E(ℚ)[q] = 0. The content and minimal-localization inputs retain their own
arithmetic range (e.g. ordinary, nonanomalous, large image and modular
primitivity). The full Tate–Shafarevich group need not be finite. -/
theorem minimal_length_law {E : WeierstrassCurve ℚ} [E.IsElliptic]
    (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps) (D : FullPointLocalization E)
    [Module.Finite (ZMod q) (T.selmer δ)] (K : ArithmeticKummerSequence T δ D)
    (rank : ℕ) (rank_points : Module.finrank (ZMod q) (RationalPointQuotient E q) = rank)
    (digit : Finset Prime → ZMod q) (tamagawa : ℕ)
    (content : (tamagawa : ZMod q) ∈ Ideal.span (Set.range digit)) (good : ¬ q ∣ tamagawa)
    (loc : (I : Finset Prime) → T.selmer δ →ₗ[ZMod q] (I → ZMod q))
    (minimal_iso : ∀ I, digit I ≠ 0 → (∀ J ⊂ I, digit J = 0) → Function.Bijective (loc I)) :
    minimalLength digit (exists_unit_digit_of_content digit tamagawa content good) =
      rank + Module.finrank (ZMod q) (PrimeTorsion D.sha q) := by
  rw [minimalLength_eq_selmer_finrank digit _ loc minimal_iso, kummer_finrank K, rank_points]

private theorem modN_mk_zero {n : ℕ} {A : Type*} [AddCommGroup A] (x : A) :
    ModN.mkQ n x = 0 ↔ ∃ y : A, n • y = x := by
  change (Submodule.Quotient.mk x : ModN A n) = 0 ↔ _
  rw [Submodule.Quotient.mk_eq_zero]
  change (∃ y : A, (n : ℤ) • y = x) ↔ _
  simp only [natCast_zsmul]

/-- Dividing a finitely generated Mordell–Weil group by q removes its finite
kernel when it has no q-torsion. The integral free quotient supplies the rank. -/
theorem modN_finrank_of_free_quotient {G H : Type*} [AddCommGroup G] [AddCommGroup H] {r : ℕ}
    (basis : Module.Basis (Fin r) ℤ H)
    (π : G →+ H) (onto : Function.Surjective π) [Finite π.ker]
    (torsion_free_at_q : ∀ x : G, q • x = 0 → x = 0) :
    Module.finrank (ZMod q) (ModN G q) = r := by
  let scaled : π.ker → π.ker := fun t ↦ q • t
  have hinj : Function.Injective scaled := by
    intro a b h
    apply Subtype.ext
    apply sub_eq_zero.mp
    apply torsion_free_at_q
    rw [nsmul_sub]
    exact sub_eq_zero.mpr (congrArg Subtype.val h)
  have divisible := Finite.surjective_of_injective hinj
  let f : ModN G q →ₗ[ZMod q] ModN H q :=
    ModN.liftEquiv'.symm ⟨(ModN.mkQ q).comp π, fun x ↦ by
      simp [← Nat.cast_smul_eq_nsmul (ZMod q)]⟩
  have f_mk (x : G) : f (ModN.mkQ q x) = ModN.mkQ q (π x) := rfl
  have f_inj : Function.Injective f := by
    apply LinearMap.ker_eq_bot.mp
    apply LinearMap.ker_eq_bot'.mpr
    intro x
    induction x using QuotientAddGroup.induction_on with
    | _ x =>
      change f (ModN.mkQ q x) = 0 → ModN.mkQ q x = 0
      rw [f_mk, modN_mk_zero, modN_mk_zero]
      rintro ⟨y, hy⟩
      obtain ⟨z, rfl⟩ := onto y
      let t : π.ker := ⟨x - q • z, by
        change π (x - q • z) = 0
        rw [map_sub, map_nsmul, hy, sub_self]⟩
      obtain ⟨t', ht⟩ := divisible t
      refine ⟨(t' : G) + z, ?_⟩
      have eq : q • (t' : G) = x - q • z := congrArg Subtype.val ht
      rw [nsmul_add, eq, sub_add_cancel]
  have f_surj : Function.Surjective f := by
    intro x
    induction x using QuotientAddGroup.induction_on with
    | _ x =>
      obtain ⟨y, rfl⟩ := onto x
      exact ⟨ModN.mkQ q y, f_mk y⟩
  have dim := (LinearEquiv.ofBijective f ⟨f_inj, f_surj⟩).finrank_eq
  simpa [Module.finrank_eq_card_basis (ModN.basis basis)] using dim

/-- With an integral Mordell–Weil free quotient, the residual rank comparison
is a consequence of absence of rational q-torsion. The free rank is the size
of the displayed integral basis; the projection is onto and its kernel finite. -/
theorem minimal_length_law_of_mordell_weil {E : WeierstrassCurve ℚ} [E.IsElliptic]
    (T : ResidualCoefficients E q) (δ : T.LocalKummerMaps) (D : FullPointLocalization E)
    [Module.Finite (ZMod q) (T.selmer δ)] (K : ArithmeticKummerSequence T δ D)
    {H : Type*} [AddCommGroup H] {rank : ℕ} (basis : Module.Basis (Fin rank) ℤ H)
    (π : E.toAffine.Point →+ H) (onto : Function.Surjective π) [Finite π.ker]
    (no_rational_q_torsion : ∀ P : E.toAffine.Point, q • P = 0 → P = 0)
    (digit : Finset Prime → ZMod q) (tamagawa : ℕ)
    (content : (tamagawa : ZMod q) ∈ Ideal.span (Set.range digit)) (good : ¬ q ∣ tamagawa)
    (loc : (I : Finset Prime) → T.selmer δ →ₗ[ZMod q] (I → ZMod q))
    (minimal_iso : ∀ I, digit I ≠ 0 → (∀ J ⊂ I, digit J = 0) → Function.Bijective (loc I)) :
    minimalLength digit (exists_unit_digit_of_content digit tamagawa content good) =
      rank + Module.finrank (ZMod q) (PrimeTorsion D.sha q) :=
  minimal_length_law T δ D K rank (modN_finrank_of_free_quotient basis π onto no_rational_q_torsion)
    digit tamagawa content good loc minimal_iso

end RankTwoBSD.SelmerDeterminant
