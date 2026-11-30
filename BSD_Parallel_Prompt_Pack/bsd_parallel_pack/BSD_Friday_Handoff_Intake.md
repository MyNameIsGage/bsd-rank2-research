# Friday handoff: research intake and open checks

Prepared 30 November 2026 from Gage's pasted Gemini handoff and the later project-review screenshots.

## Evidence status and chronology

This document records reported results and research questions. It is not a verification of the Windows blackboard, its scripts, Lean files, or certificates. The Friday handoff predates the later review and active p = 16231 task. Use completed original artifacts and independently checked theorems to establish status; preserve differences between reports.

The benchmark is E = 389a1, y^2 + y = x^3 + x^2 - 2x. The reported Mordell-Weil basis is P = (0,0), Q = (1,0), with rank two and trivial torsion. The handoff's assertion |Sha| = 1 conflicts with the later review's statement that full finiteness and triviality remain unresolved in the project. Record the former as a claim requiring evidence.

## Reported arithmetic

The Friday summary reports regulator approximately 0.15246017794314375, full real Neron period approximately 4.98042512171011015, and L''(E,1)/2 approximately 0.75931650028842677. It reports a saturated basis, 5,000 verified coefficients, Python interval calculations cross-checked with PARI/GP, and an analytic BSD quotient enclosed within 10^(-84) of one. Locate the complete certificate, including saturation, interval rounding, analytic tail bounds, and normalization.

It attributes L(E,1) = L'(E,1) = 0 to an exact plus modular symbol. Check the central-value argument separately from the functional equation and root number used for the derivative.

For p = 5,7,11,13,17, it reports a cyclotomic series beginning c_2 T^2 + c_3 T^3, displayed modulo p^4, v_p(c_2) = 0, v_p(R_p) = 2, and normalized leading quotients agreeing with one modulo p^8 or p^10. Find the actual higher-precision runs and all regulator/generator conventions. A displayed residue zero is not automatically an exact zero.

## Reported generalized Kato construction

The handoff identifies a root-number obstruction to using a classical split Heegner field with a nonzero central twist value in this setting. Its alternative uses K = Q(sqrt(-2)), discriminant -8, and a quartic ray character of conductor 17 O_K.

It claims that the hypotheses of Castella-Hsieh Theorem A hold, with nonzero central values for twists by -8, 17, and -136. It identifies the matched Kato line with the line through

Q - (log_11(Q)/log_11(P)) P,

where the logarithm ratio is congruent to 8 + 9*11 + 5*11^2 modulo 11^3. It explicitly invokes the independent Stein-Wuthrich 11-primary bound for one nonvanishing argument.

Check the exact character, psi versus chi = psi/psi^tau, conductor, coefficient field, p-stabilizations, residual hypotheses, and whether the theorem determines a line or a normalized class. Keep cyclotomic and anticyclotomic L-functions distinct. Identify which implications could generalize without assuming the desired Selmer bound.

## Reported localization criterion

For each odd q outside a finite exceptional set S, put M = E[q] and K_q = Q(E[q]). Choose A_q = {ell_1,ell_2} of good primes such that evaluations of P,Q give an invertible 2 by 2 matrix over F_q. The handoff defines

C_q = ker(Sel_q(E/Q) -> direct_sum_(ell in A_q) E(F_ell)/q)

and claims C_q is isomorphic to Sha(E/Q)[q]. The evaluation must split off the entire Mordell-Weil contribution, and its image must cover the relevant Selmer image; an invertible matrix of arbitrary projections is insufficient.

For r outside A_q, q, and bad primes, splitting completely in K_q, let H^1_(A_q,r)(Q,M) have Kummer local conditions away from A_q and r and relaxed conditions there. Let partial_r map this group into H^1(Q_r,M)/L_r, where L_r is the local Kummer image.

Writing d_q = dim_Fq C_q, the handoff claims that surjectivity onto this two-dimensional singular quotient has relative natural density q^(-2*d_q) among all K_q-split primes r. It proposes obtaining an independently constructed subset of such primes with relative lower density strictly greater than q^(-2), for every q outside S.

Together with dimension H^1_f(Q,V_q E) = 2 at all exceptional primes, including untreated small primes, this is intended to imply full Sha finiteness. The remaining construction, uniformity, and exceptional-prime bounds must be proved without using that conclusion.

## Reported examples and obstructions

For q = 7,11,13,17,19, the summary reports 55,778 candidate primes, residue dimension zero with strict conditions at A_q in 13 of 15 tests, and dimension two after relaxing there in all 15 tests, using 30 global ray characters. Recover the actual global modules, Galois descent, local conditions, and certificate maps.

Reported obstructions concern integral Tate-module tame residues, a first Kolyvagin derivative at completely split primes, and an equal-factor Gross-Schoen diagonal. Their precise constructions and hypotheses matter. A repeated characteristic polynomial is not enough to identify the Frobenius matrix. Do not broaden these claims to every derivative, admissible-prime choice, mixed projector, or level-raising construction.

The later review reports that nine level-raising tests give the expected congruences but the associated representation fields supply zero of the two required directions, independently of an assumption on Sha. Other arguments place the directions in a larger Selmer group. Locate the actual obstruction proof.

## Current computational ownership

The existing “Verify BSD at p 16231” chat owns that investigation. No second job should restart or compete with its active calculations or checkpoints. Its conclusion is not supplied here.

The earlier r = 214033 computation was reported paused at 326,264 of 5,220,214 steps. The later review says either counting outcome leaves the known obstruction intact. Preserve the checkpoint; resume only if a specific current mathematical decision depends on its result.

## Assignment map

- A: general BSD strategies, generalization, and uniform arguments.
- B: independent constructions or precisely justified repairs that yield missing local information.
- C: density, Galois, duality, obstruction, and circularity audits.
- D: p = 16231 and consequential computations/certificates.
- E: formal statements, assumptions, independent checking, and numerical certificate verification.
- F: primary literature, theorem applicability, later work, and novelty.

The accompanying DENSITY_REVIEW.md and ARITHMETIC_REVIEW.md are preliminary independent reviews. They do not replace the local evidence or close the general problem.
