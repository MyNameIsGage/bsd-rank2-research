# Questions before running the tests • 11 December 2026

Primary test. Does the exact Mazur–Tate calculation at denominators p, p² and p³ agree with the two components of mspadicseries after multiplying by p and dividing out p log± on rank-zero controls? Can PARI initialize at 389·107 under a 1.5 GB GP stack cap?

H1. At a_p=0, does the weighted Hecke row modulo p on the preceding denominator reproduce the minus quadratic digit without enumerating p³? Compare both the direct GP sums and the weighted packets, including the change under reflection.

H2. Does the same last-digit reduction at p⁴ and p⁵ recover both signed coefficients modulo p²? Check lower-layer projection, direct evaluation on a second curve at a small prime if available, the published repository plus residue at 107 and an independent height prediction there. Also test if omitting the lower-layer carry changes the result.

H3. Is the full-period vector obtained this way compatible with the two components of the de Rham regulator through two digits with hypothetical Sha order one? A match is a diagnostic only.

Limit individual exploratory processes to 85 seconds. Use bounded pieces for large sums. Record failures as well as matches.

H4. Will a full independent denominator-107^5 sum using a double generator step and nearest quotients return the same raw quadratic residue 67732284? Split by Teichmuller classes and cap each job at 85 s. The table and connected symbol normalization are shared with H2.

H5. Does the joint (+1 star, -2 Hecke-at-2) eigenspace at 389 have dimension one, with primitive integral Manin values and a positive twist at 5? The T2 eigenspace alone has dimension two, so use both equations. Bound the newform tail using |a_n| <= 2n and rational Taylor bounds, without trusting a decimal reconstruction for the sign.
