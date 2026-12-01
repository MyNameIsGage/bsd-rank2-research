# Rank-zero p-adic BSD controls at full returned precision

## Registered question

For precisely the ten curve–prime rows singled out by the archival congruence B₂ = 2·Sha_an modulo p⁴, does fresh PARI computation give the same congruence modulo the whole returned power p^m? Use the original integral models and analytic comparison orders from the archived job arrays; run ellpadicbsd(E,p,8) at the original requested precision and record m=padicprec(B₂,p), the untruncated lift, the literal p-adic expansion, conductor, trace, valuation, and equality modulo p^m. Also test distinctness from the single-order comparator at p^m. Original errors and rows outside the ten are outside this replay. Run the ten cases sequentially with one 1,000 MB PARI stack and a 65-second hard wall limit per case. Record each failure and retain completed rows. A finite-precision congruence establishes no exact rational identity.

## Result

PARI/GP 2.19.1 reproduced all ten doubled residues with the original request n=8. Nine results retained absolute precision 8. The tenth, 384g2 at p=5, returned 2+O(5⁶). None matched one copy of the archived analytic order at its retained precision. The cases with positive valuation were 2768c1 and 2768c2 at 3, both 18+O(3⁸) for analytic order 9, and 3952c1 at 5, 50+O(5⁸) for analytic order 25. Each worker finished in less than three seconds on this run. The finite-precision result concerns the ten selected controls.

[Full output and models](padic_replay.json) · [Sequential replay](padic_replay.py)

From the repository root, run python -B verified_data/final_release_audit/padic_replay.py with BSD_GP set to the gp executable, or pass its path with --gp.
