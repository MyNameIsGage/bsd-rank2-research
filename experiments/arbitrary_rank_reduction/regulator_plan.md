# Regulator and curve questions, 2026-12-14

On the 234446a1 Cremona generators, do the model, minimality, bad-prime data, torsion, rank and bad traces agree with the published inputs, and can the residual images at 5, 7, 11 and 13 be witnessed by v2 Lemma 2.2? Where is the first good ordinary prime $p\ge5$ with $v_p(R_\gamma)\ge1$, and do the regulator and projected height matrix evaluations agree on the normalized product at that prime and at 5, 7, 11 and 13?

Use the pinned allgens data and installed PARI/GP. Start by scanning consecutive primes through 500, increasing the range in chunks if necessary. Cap each exploratory subprocess at 80 seconds. Record any exclusions, precision limits or failures. Independently verify the normalization by comparing two precisions and a direct matrix determinant on target rows. An anomalous prime with a negative valuation must retain the full cancellation with the Euler factor.

As a follow-up to the two nonunit positive valuations and the two anomalous primes found through 500, can one certify the four table generators are independent modulo each benchmark or nonunit prime without archimedean logs? For each p in 5, 7, 11, 13, 157 and 331, seek four independent order-p projections at good primes q no larger than 50000, and recompute each finite group witness independently in Python. Cap each process at 80 seconds.
