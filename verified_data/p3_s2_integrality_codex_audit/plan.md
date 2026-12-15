# Independent replay plan, 2026-12-15

Target 2a3a21acb4285e9c74cadefc00cb605625d9be32. Check the printed ODE by substitution. Integrate in t using PARI's formal point and formal logarithm, then polarize by differences. Test the stated models, ranks, shifts and lifts. Rebuild the global sample from Cremona allgens and PARI local factors. Use the published seed and acceptance rule for the 2,000 tuples but a separate tangent test for local torsion. Repeat on the 913 earlier Codex rows. Each GP invocation has an 85 s timeout.

Exploration before running (85 s per probe).

* Can the modular-curve argument be replaced by a tangent obstruction? Translate a residual flex to x=0. Is the difference between the discriminant and its signed unit modulo 9 exactly minus the translated b8, for **every** anomalous lift modulo 9, with zero precisely when doubling gives the negative modulo 9? Check both group sizes and repeat on the seeded and census families.
* Are all 73 bad-Tamagawa controls exhaustive, and do failure of log depth two and failure of contraction depth four coincide even outside this sample? Scan the whole positive-rank block at 3, 5 and 7, recording both failures jointly.
