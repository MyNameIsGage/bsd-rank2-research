# Release verification

Do the signed finite localizations reproduce all 38 bracket records and their reported multiplicities? Replay the existing PARI sweep and the independent point enumerator, then verify the class table.

For each of the 17 project additions, do the specified integral models have the listed conductor above 500,000, rank bounds [2,2], trivial rational torsion and a four-dimensional 2-Selmer group? Recompute these four quantities in PARI. On the p-adic controls, count the usable rank-zero rows directly, distinguish the finite-precision congruence from an exact rational identity, and retest the separate rank-one control at three primes. Do the two published-basis height determinants and their candidate conversion reproduce at both precisions on 1058c1? Compare the new height output with the archived transcript.

Limit each arithmetic subprocess to 75 seconds. The Lean library build and the typesetting and rendering checks verify separate release artifacts.
