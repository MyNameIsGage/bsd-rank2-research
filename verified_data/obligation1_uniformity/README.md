# Receipts for synthesis/obligation1_uniformity.md

PARI/GP 2.19.1 through cypari2 (Python 3). Run each script with `python3 -I <script>.py`; each prints the log next to it.

| File | Supports |
|---|---|
| check_13790a1.py / .log | §6: 13790a1 at l = 11 satisfies the hypotheses of Destrempes-Malinin Thm 5 (non-CM, short integral model with 11 not dividing 4A^3+27B^2 for both the c4/c6 model and the LMFDB short model, trivial isogeny class, good ordinary at 11 with a_11 = -1, ord_q(Delta) prime to 11 at every q || N), and has analytic Sha = 121. With Skinner-Urban Thm 2(a), #Sha[11^inf] = 121, contradicting the theorem. |
| zhang_setup_389a1.py / .log | §5(b) Prop. C: 389 splits in Q(sqrt(-7)) (N^- = 1), ord_389(Delta) = 1 (hypothesis spade for every p), trivial isogeny class, the -7 twist has conductor 19061 and analytic rank 1 (L'(1) ~ 4.4233), 389a1 has analytic rank 2. |

| find_kol.py / .log | §9: smallest Kolyvagin primes for 389a1 over Q(sqrt(-7)) at p = 5, 11, ..., 31 (l = 19 at p = 5; l = 593 at p = 11). |
| rerun_kolyvagin_p5.py / .log | §9: replay (same code, not independent) of kappa_19 != 0 mod 5: minimal polynomial agrees at 1500 and 2500 digits, P' not in 5E(F_r) at 6 of 8 split primes; 179 s. |

Theorem A (§2) and Proposition B (§3) are proofs, not computations. Surjectivity of the mod-l images is taken from LMFDB (13790.c1, 389.a1), not recomputed.
