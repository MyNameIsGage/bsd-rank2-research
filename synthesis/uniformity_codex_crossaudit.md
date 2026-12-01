# Independent spot-check of two split-prime predictions

1 December 2026. Codex cross-audit of Part 2 of [Claude’s report](uniformity_claude_audit.md), at commit `6eb784bd0887212470a3f6add3d650f1307620a1`.

Both pre-registered constants passed at $q=7$. On 1325e1 all five independent primes gave $h_r/w_r^2=1$, and the dependent control gave $h_r=0$. On the conductor-13120 curve all five independent primes gave $h_r/w_r^2=3$, and all four dependent controls gave $h_r=0$. The sample consists of the first six and first nine eligible primes, respectively. These 15 rows are part of Claude’s original 51-row experiment.

## Inputs and independence

The models and ordered generators were $[0,1,1,-8,-6]$, $(-2,2),(8,22)$, and $[0,0,0,-7,36]$, $(0,6),(9/4,45/8)$. The reported invariants $(c_\infty,\prod c_\ell,T,\#\Sha_{\rm an})$ are $(2,3,1,1)$ and $(1,2,2,1)$. The resulting rational predictions are $-6$ and $-1/2$. The original pre-registration records SHA-256 `4abd982b95e22a5f6225388bdcd7f0d42713d6bea70fb4189d3eef9305d3f70a`. Its chronology is attested by the original report. This replay began with the predictions known.

A fresh GP program scans primes $r\equiv1\pmod{49}$ in increasing order, checks good reduction and $49\mid\#E(\mathbf F_r)$, and requires two group invariant factors divisible by seven. The division polynomial has all 24 distinct expected abscissas, and two rational 7-torsion points have nontrivial Weil pairing. The stopping rule uses only Kummer independence. It retains every eligible row through the fifth independent prime and at least one dependent prime. Neither prime lists nor symbol bins nor programs from Claude’s evidence directory entered the computation. [GP source and run instructions](../verified_data/uniformity_codex_crossaudit/README.md)

For the analytic digit, the script constructs the full table on $\mathbf P^1(\mathbf Z/N)$ from prime-power charts and the Chinese remainder theorem. PARI supplies a rational plus eigensymbol evaluated once on each of the 1,620 or 24,192 oriented Farey-edge representatives. A separate continued-fraction implementation then reconstructs $M^+(a/r)$ for the production sums. For each curve all 2,229 reduced fractions of denominator at most 85 agreed with direct PARI evaluation. Two nonzero closed paths per curve also agreed with independent Fourier integration in the positive identity-component period, including both signed half-period values at conductor 13120. These period calibrations use floating-point arithmetic.

The seven exact bins use $j=(-\log_g a)\bmod7$, the least nonnegative residue, for the least primitive root $g$. Pairing $a$ with $-a$ preserves both the even symbol and the bin. Their binomial moment is $H_r=\sum_j\binom j2 B_j$ and $h_r=H_r\bmod7$. For the arithmetic digit, let $A,B$ be the local torsion basis, set $\zeta=g^{(r-1)/7}$, and let $L$ be the matrix of logarithms of its reduced Tate pairings with $P,Q$. Squaring $\det L/\log_\zeta e_7(A,B)$ gives $w_r^2$. No division by $w_r^2$ is performed on dependent rows. The new code shares PARI's eigensymbol and pairing primitives with the earlier test. Its projective tables, path sums, binning and prime selection are its own.

## Exact rows

| Curve | $r$ | $g$ | $H_r$ | $h_r$ | $w_r^2$ | Ratio modulo 7 |
|---|---:|---:|---:|---:|---:|---:|
| 1325e1 | 78401 | 13 | -110 | 2 | 2 | 1 |
| 1325e1 | 235789 | 2 | -6824 | 1 | 1 | 1 |
| 1325e1 | 443941 | 6 | 8192 | 2 | 2 | 1 |
| 1325e1 | 715303 | 5 | -798 | 0 | 0 | — |
| 1325e1 | 948053 | 2 | 12720 | 1 | 1 | 1 |
| 1325e1 | 1315553 | 3 | -11976 | 1 | 1 | 1 |
| 13120 | 165523 | 3 | -294 | 0 | 0 | — |
| 13120 | 187573 | 2 | 2026 | 3 | 1 | 3 |
| 13120 | 463247 | 5 | 8015 | 0 | 0 | — |
| 13120 | 739117 | 5 | 1680 | 0 | 0 | — |
| 13120 | 949621 | 10 | -743 | 6 | 2 | 3 |
| 13120 | 1314377 | 3 | -728 | 0 | 0 | — |
| 13120 | 1367101 | 2 | -47132 | 6 | 2 | 3 |
| 13120 | 1684327 | 3 | -11992 | 6 | 2 | 3 |
| 13120 | 2274287 | 5 | 2007 | 5 | 4 | 3 |

The six sample rows also printed in Part 2 of Claude’s report agree in prime, generator, integer moment, residue and squared Weil logarithm. The companion CSV includes the group factors and all seven bins. Where a ratio is undefined, the table uses a dash. [Row data](../verified_data/uniformity_codex_crossaudit/rows.csv) · [1325 transcript](../verified_data/uniformity_codex_crossaudit/run_1325.txt) · [13120 transcript](../verified_data/uniformity_codex_crossaudit/run_13120.txt)

## Scope

The GP runs and transcript checks verify 10 nonzero ratios and five dependent controls afresh. Claude’s full experiment reported 26 independent plus two dependent primes on 1325e1 and 18 independent plus five dependent primes on conductor 13120. The remaining 36 rows and the separate deep-dive review in Part 1 were outside this replay. The analytic order $\#\Sha_{\rm an}=1$ is an input to each prediction. These finite congruences leave the algebraic orders and the two varying-prime obligations open. The first 13120 run exhausted a 2 GB GP stack before yielding rows. The successful run used 8 GB. Exact commands, the failed attempt and the arithmetic verifier are in the [receipt directory](../verified_data/uniformity_codex_crossaudit/).
