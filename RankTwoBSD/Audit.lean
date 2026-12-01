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
