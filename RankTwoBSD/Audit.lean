import RankTwoBSD
import RankTwoBSD.Examples

/-! Recheck exported types and display the logical axioms used by the main proofs.
Run with `lake env lean Audit.lean` after building the library and examples. -/

#check RankTwoBSD.Arithmetic.ArithmeticKummerSequence
#check RankTwoBSD.KummerDiagram.selmerSequence
#check RankTwoBSD.Arithmetic.arithmeticKummerSequenceOfDiagram
#check RankTwoBSD.KummerSequence.kernelEquivSha
#check RankTwoBSD.Arithmetic.ResidualCoefficients.kernelCokernelPairing_eq_zero_iff
#check RankTwoBSD.finrank_cokernel_eq_finrank_localization_range
#check RankTwoBSD.quotientLocalizationEquivDual
#check RankTwoBSD.surjectiveFrequency_eq_splitFrequency
#check RankTwoBSD.translation_split_frequency
#check RankTwoBSD.dimension_zero_of_density_gt
#check RankTwoBSD.PrimeTest.killsTorsion
#check RankTwoBSD.finite_classicalSha
#check RankTwoBSD.Examples.finite_389a1_of_certificates

#print axioms RankTwoBSD.KummerSequence.kernelEquivSha
#print axioms RankTwoBSD.KummerDiagram.selmerSequence
#print axioms RankTwoBSD.Arithmetic.arithmeticKummerSequenceOfDiagram
#print axioms RankTwoBSD.Arithmetic.ResidualCoefficients.kernelCokernelPairing_eq_zero_iff
#print axioms RankTwoBSD.translation_split_frequency
#print axioms RankTwoBSD.dimension_zero_of_density_gt
#print axioms RankTwoBSD.translationQuotientEquiv
#print axioms RankTwoBSD.properStableScalarRelation_of_plane_generators
#print axioms RankTwoBSD.finite_classicalSha
#print axioms RankTwoBSD.Examples.E389_isElliptic
#print axioms RankTwoBSD.Examples.SinglePlace.singlePlaceCounterexample

-- The hypotheses are fields and arguments. Print them alongside proof dependencies.
#print RankTwoBSD.TameWitness.SplitPrime
#print RankTwoBSD.TameWitness.Comparisons
#check RankTwoBSD.TameWitness.selmer_finrank_le_two
#check RankTwoBSD.TameWitness.kummer_surjective
#check RankTwoBSD.TameWitness.sha_primary_eq_bot
#print axioms RankTwoBSD.TameWitness.selmer_finrank_le_two
#print axioms RankTwoBSD.TameWitness.kummer_surjective
#print axioms RankTwoBSD.TameWitness.sha_primary_eq_bot

#print RankTwoBSD.SplitHeight.LatticePresentation
#print RankTwoBSD.SplitHeight.ReductionImage
#check RankTwoBSD.SplitHeight.LatticePresentation.index_mul_det
#check RankTwoBSD.SplitHeight.LatticePresentation.height_det
#check RankTwoBSD.SplitHeight.ReductionImage.dvd_index_of_dependent
#check RankTwoBSD.SplitHeight.splitPrime_height_det
#print axioms RankTwoBSD.SplitHeight.LatticePresentation.index_mul_det
#print axioms RankTwoBSD.SplitHeight.kummerWedge_eq_det
#print axioms RankTwoBSD.SplitHeight.mixedPairing_det
#print axioms RankTwoBSD.SplitHeight.LatticePresentation.height_det
#print axioms RankTwoBSD.SplitHeight.ReductionImage.dvd_index_of_dependent
#print axioms RankTwoBSD.SplitHeight.splitPrime_height_det

-- Recorded 389a1 rows at q = 5. These checks start from the supplied H, J and w.
-- r = 303551, J = 2; r = 762901, v₅(#E(𝔽ᵣ)) = 5.
example : (2 : ZMod 5) * Matrix.det !![4, 2; 4, 4] = 1 ^ 2 := by
  rw [Matrix.det_fin_two_of]
  decide

example : (1 : ZMod 5) * Matrix.det !![3, 4; 1, 1] = 2 ^ 2 := by
  rw [Matrix.det_fin_two_of]
  decide

#print RankTwoBSD.SelmerDeterminant.CoreProjection
#print RankTwoBSD.SelmerDeterminant.CorePath
#check RankTwoBSD.SelmerDeterminant.calibrated_det_nonvanishing
#check RankTwoBSD.SelmerDeterminant.calibrated_selmer_localization
#check RankTwoBSD.SelmerDeterminant.minimal_length_law
#check RankTwoBSD.SelmerDeterminant.no_unit_digit_of_tamagawa_defect
#print axioms RankTwoBSD.SelmerDeterminant.pairingMatrix_det
#print axioms RankTwoBSD.SelmerDeterminant.CorePath.cross_mul
#print axioms RankTwoBSD.SelmerDeterminant.calibrated_det_nonvanishing
#print axioms RankTwoBSD.SelmerDeterminant.calibrated_selmer_localization
#print axioms RankTwoBSD.SelmerDeterminant.minimalLength_eq_selmer_finrank
#print axioms RankTwoBSD.SelmerDeterminant.minimal_length_law
#check RankTwoBSD.SelmerDeterminant.minimal_length_law_of_mordell_weil
#print axioms RankTwoBSD.SelmerDeterminant.modN_finrank_of_free_quotient
#print axioms RankTwoBSD.SelmerDeterminant.minimal_length_law_of_mordell_weil
#print axioms RankTwoBSD.SelmerDeterminant.no_unit_digit_of_tamagawa_defect

-- The weak ray path has its own explicit arithmetic inputs. No Ota comparisons.
open RankTwoBSD.TameWitness
#print RankTwoBSD.TameWitness.RayPrime
#check RankTwoBSD.TameWitness.SplitPrime.toRayPrime
#print RankTwoBSD.TameWitness.BullachHonnor.fullTateImage
#print RankTwoBSD.TameWitness.BullachHonnor.Hypotheses
#print RankTwoBSD.TameWitness.BullachHonnor.Inputs
#print axioms RankTwoBSD.TameWitness.kummer_surjective_of_finrank_le_two
#print axioms RankTwoBSD.TameWitness.sha_primary_eq_bot_of_kummer_surjective
#check RankTwoBSD.TameWitness.BullachHonnor.invVar_inverse
#print axioms RankTwoBSD.TameWitness.BullachHonnor.invVar_inverse
#check RankTwoBSD.TameWitness.BullachHonnor.cube_dvd_inversion
#print axioms RankTwoBSD.TameWitness.BullachHonnor.cube_dvd_inversion
#check RankTwoBSD.TameWitness.BullachHonnor.minor_dvd
#print axioms RankTwoBSD.TameWitness.BullachHonnor.minor_dvd
#check RankTwoBSD.TameWitness.BullachHonnor.fitting_le_cube
#print axioms RankTwoBSD.TameWitness.BullachHonnor.fitting_le_cube
#check RankTwoBSD.TameWitness.BullachHonnor.projected_coeff_two
#print axioms RankTwoBSD.TameWitness.BullachHonnor.projected_coeff_two
#check RankTwoBSD.TameWitness.BullachHonnor.quadraticMoment_eq_bins
#print axioms RankTwoBSD.TameWitness.BullachHonnor.quadraticMoment_eq_bins
#check RankTwoBSD.TameWitness.BullachHonnor.ray_relation
#print axioms RankTwoBSD.TameWitness.BullachHonnor.ray_relation
#check RankTwoBSD.TameWitness.BullachHonnor.vanishing_of_three
#print axioms RankTwoBSD.TameWitness.BullachHonnor.vanishing_of_three
#check RankTwoBSD.TameWitness.BullachHonnor.generators_le_two
#print axioms RankTwoBSD.TameWitness.BullachHonnor.generators_le_two
#check RankTwoBSD.TameWitness.BullachHonnor.selmer_finrank_le_two
#print axioms RankTwoBSD.TameWitness.BullachHonnor.selmer_finrank_le_two
#check RankTwoBSD.TameWitness.BullachHonnor.kummer_surjective
#print axioms RankTwoBSD.TameWitness.BullachHonnor.kummer_surjective
#check RankTwoBSD.TameWitness.BullachHonnor.sha_primary_eq_bot
#print axioms RankTwoBSD.TameWitness.BullachHonnor.sha_primary_eq_bot

section DepthOneControls
open RankTwoBSD.TameWitness.BullachHonnor Polynomial

local instance : Fact (Nat.Prime 5) := ⟨by decide⟩
local instance : Fact (Nat.Prime 7) := ⟨by decide⟩

-- The 389a1 ray prime 11 can be constructed for every residual model at 5.
-- Only the good models and first ray digit are supplied. The count below
-- includes the point at infinity and rules out even a subgroup of order 5.
open RankTwoBSD RankTwoBSD.Examples in
example (T : Arithmetic.ResidualCoefficients E389 5) :
    ∃ r : TameWitness.RayPrime T, r.prime.val = 11 := by
  refine ⟨⟨⟨11, by decide⟩, by decide, by decide, ?_, ?_, by decide⟩, rfl⟩
  all_goals
    unfold goodModelAt
    rw [E389_discriminant]
    simp [E389]

example : 1 + ((List.range 11).flatMap fun x => (List.range 11).filter fun y =>
    (y^2 + y + 2*x) % 11 == (x^3 + x^2) % 11).length = 16 ∧ ¬ 5 ∣ 16 ∧ ¬ 5 ^ 2 ∣ 11 - 1 := by
  decide

-- These are inverse-log bins, with the 433a1 symbol numerator divided by two.
-- Bin inputs and eligibility are checked separately by the PARI replay.
example : 7 ∣ 281 - 1 ∧ ¬ 7 ^ 2 ∣ 281 - 1 ∧
    binMoment (q := 7) ![0, -2, 2, 2, -2, 0, 0] = 3 := by
  simp only [binMoment, Fin.sum_univ_succ, Fin.sum_univ_zero]
  decide

example : 5 ∣ 1171 - 1 ∧ ¬ 5 ^ 2 ∣ 1171 - 1 ∧
    binMoment (q := 5) ![-8, 8, -8, 4, 4] = 3 := by
  simp only [binMoment, Fin.sum_univ_succ, Fin.sum_univ_zero]
  decide

example : 5 ∣ 10711 - 1 ∧ ¬ 5 ^ 2 ∣ 10711 - 1 ∧
    binMoment (q := 5) ![12, -29, 34, -29, 12] = 4 := by
  simp only [binMoment, Fin.sum_univ_succ, Fin.sum_univ_zero]
  decide

example : 5 ∣ 1831 - 1 ∧ ¬ 5 ^ 2 ∣ 1831 - 1 ∧
    binMoment (q := 5) ![2, -8, -8, 2, 12] = 0 := by
  simp only [binMoment, Fin.sum_univ_succ, Fin.sum_univ_zero]
  decide

-- A two-generator minimal matrix can retain a quadratic term.
example : ¬ (X : (ZMod 5)[X]) ^ 3 ∣
    Matrix.det !![X, 0; 0, X] := by
  rw [Matrix.det_fin_two_of, mul_zero, sub_zero, ← pow_two]
  intro h
  have h2 := X_pow_dvd_iff.mp h 2 (by decide)
  simp at h2

end DepthOneControls
