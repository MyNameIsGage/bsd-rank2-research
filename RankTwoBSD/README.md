# A conditional finiteness theorem for rank-two elliptic curves

The main Lean theorem is `RankTwoBSD.finite_classicalSha`. For an elliptic curve over ℚ, it concludes `Finite D.sha` from torsion of classical Sha, a density certificate at every prime outside one finite set, and rational Selmer control at the exceptional primes. The conclusion is conditional. The package does not construct the certificates for 389a1.

## Build and inspect

The fixed-prime upgrade adds the Ota–Rubin witness implication and the mixed height determinant. The audit lists their arithmetic hypotheses and checks the residual height arithmetic on two recorded rows. [Fixed-prime proof and replay](../synthesis/lean_witness_audit.md)

**[PROVED] [CITED]** The separate [Bullach–Honnor path](RankTwoBSD/BullachHonnor.lean) accepts good auxiliary primes r with q dividing r − 1, including exact depth one, whether or not r splits on E[q]. Its conditional conclusion is `RankTwoBSD.TameWitness.BullachHonnor.sha_primary_eq_bot`. The arithmetic restriction and projected Fitting inclusion remain inputs. The original Ota–Rubin theorem still requires splitting and q² dividing r − 1. [Earlier split specialization and replay](../synthesis/depth_one_tame_lean.md)

Use Lean 4.36.0 and its bundled Lake. The toolchain file and Lake manifest pin the compiler and all dependencies. From the package directory run

```sh
lake exe cache get
lake build
lake build RankTwoBSD.Examples
lake env lean Audit.lean
```

The first command retrieves upstream compiled Mathlib artifacts. The last command displays the theorem signatures and prints their logical axiom dependencies. The arithmetic assumptions occur in the theorem arguments and certificate fields, so they can be inspected separately from Lean's foundational axioms.

## Reading the formalization

Three types distinguish the arithmetic assumptions from their consequences.

```lean
-- KummerSequence.kernelEquivSha
LinearMap.ker eval ≃ₗ[F] Sha

-- quotientLocalizationEquivDual, with C = ker eval
(C ⧸ localization.ker) ≃ₗ[F] Module.Dual F (S ⧸ boundary.range)

-- PrimeTest.killsTorsion
(b : PrimeTest D q) → Subsingleton (PrimeTorsion D.sha q)
```

Here `Sha` in the first signature denotes the residual group Sha[q], `S` in the second denotes the local singular space, and `D.sha` in the third denotes the full classical Sha group for the supplied geometric point modules.

| Mathematical statement | Lean declaration and evidence |
|---|---|
| The rational Kummer sequence is short exact. | `ArithmeticKummerSequence` specifies the three arithmetic carriers. The diagram chase derives the Selmer sequence from unrestricted field-level Kummer exactness, the kernels of the local forgetful maps, and compatibility of localization. Any global lift of a locally trivial Weil–Châtelet class satisfies the local Selmer conditions. The Selmer group uses the local Kummer images at every place. Classical Sha uses full geometric-point coefficients over each completion. [Arithmetic carriers](RankTwoBSD/Arithmetic.lean) · [Diagram chase](RankTwoBSD/KummerDiagram.lean) · [Arithmetic specialization](RankTwoBSD/ArithmeticKummer.lean) |
| The auxiliary evaluation splits off rational points. | `KummerSequence.kernelEquivSha` proves that projection identifies its evaluation kernel with Sha[q]. The inverse subtracts the unique rational Kummer class with the same two evaluations. [Splitting proof](RankTwoBSD/Kummer.lean) |
| The missed singular values pair with the image of the auxiliary kernel. | `LocalComparison` takes the arithmetic Poitou–Tate equivalence as input. Lean derives equality of dimensions, the criterion for surjectivity, and the left radical of the pairing on global classes. [Local maps](RankTwoBSD/LocalMaps.lean) · [Duality consequences](RankTwoBSD/PoitouTate.lean) |
| The relative splitting density is 1/q^(2d). | `finrank_eq_translation_card` counts the relative Galois group from its translation coordinates. `translation_split_frequency` divides the two absolute prime-counting limits and applies the field-tower degree law. `surjectiveFrequency_eq_splitFrequency` identifies the events at every cutoff once the Frobenius identification is supplied. [Tower](RankTwoBSD/Tower.lean) · [Local event](RankTwoBSD/FixedPrime.lean) |
| Relative lower density strictly above 1/q² forces C = 0. | `dimension_zero_of_density_gt` uses the liminf of ratios of actual counts of rational primes below the same cutoff. For d ≥ 1, the successful subset has lower density at most 1/q². Finite-dimensionality converts d = 0 to `Subsingleton C`. [Density](RankTwoBSD/Density.lean) |
| Control at all primes gives full finiteness. | `PrimeTest.killsTorsion` composes the preceding results. `ExceptionalTest.finitePrimary` uses the rank-two rational Kummer dimension formula and finite-corank input. The last step proves finiteness of a torsion group supported on finitely many finite primary components. [Conditional theorem](RankTwoBSD/Finiteness.lean) · [Primary decomposition argument](RankTwoBSD/Primary.lean) |

## Two checks on the interpretation

The example module proves that the displayed Weierstrass equation for 389a1 has discriminant 389. A separate finite-dimensional example over 𝔽₅ has a surjective boundary at one place and a one-dimensional nonzero global evaluation kernel. It verifies the distinction between that kernel and its local image. [Compiled examples](RankTwoBSD/Examples.lean)

The dependency ledger names the interfaces available in the pinned release and the arithmetic results needed to instantiate each certificate, including the comparison between zero localization and complete splitting and the independent source of sufficiently many witnesses. [Dependency ledger](DEPENDENCIES.md)
