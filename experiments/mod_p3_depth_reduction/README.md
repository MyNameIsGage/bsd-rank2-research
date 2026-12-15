# Season 2 Experiment 7 · Ordinary Hecke rows modulo p³

**Ready for cross-audit, 15 December 2026.** Based on `6b35848`, which contains the requested `387b739`. The [proof](proof.md) gives sharp pointwise freezing at depth $4+\lfloor\log_p r\rfloor$, the depth-four to depth-three and depth-two formulas for $1\le r<p$, a shifted formula above this range, and both Stirling conversions. The reduction holds at odd ordinary primes with integral plus symbols. The [GP prototype](integrator.gp) uses prime level and computes the full coefficient vector through degree $p-1$.

**The third digit on 709a1 at 7 is 2.** The paired integral, two-way raw-moment conversion, direct sum and numerical BSD prediction give $c_2=98\bmod343$. This recovers the [earlier high-valuation case](../../verified_data/sw_exclusions/arithmetic.json) by a new reduced computation. The valuation comes from the regulator. All four curves have numerical analytic Sha order 1.

## Rank-two benchmarks

Residues use the full real period for $c_2$ and the connected period for $M_j$. Each row passed $M_0=M_1=c_0=c_1=0$ modulo $p^3$ before the BSD calculation. The raw column for $c_2$ is $(M_2-M_1)/(2c_\infty)$. The last three columns are wall times in milliseconds.

| Curve | p | p³ | $v_p(R_\gamma)$ | $M_2$ | Reduced | Raw | Direct | BSD | Setup ms | Warm ms | Direct ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 389a1 | 5 | 125 | 0 | 71 | 49 | 49 | 49 | 49 | 144 | 1.05 | 2 |
| 389a1 | 7 | 343 | 0 | 83 | 278 | 278 | 278 | 278 | 186 | 3.20 | 9 |
| 389a1 | 11 | 1331 | 0 | 1015 | 1252 | 1252 | 1252 | 1252 | 284 | 14.75 | 62 |
| 709a1 | 5 | 125 | 1 | 115 | 60 | 60 | 60 | 60 | 543 | 1.10 | 4 |
| 709a1 | 7 | 343 | 2 | 49 | 98 | 98 | 98 | 98 | 980 | 4.15 | 15 |
| 389a1 | 3 | 27 | −2 | 23 | 26 | 26 | 26 | 26 | 93 | 0.20 | <1 |
| 709a1 | 3 | 27 | 0 | 11 | 23 | 23 | 23 | 23 | 349 | 0.15 | <1 |
| 571b1 | 5 | 125 | 0 | 62 | 31 | 31 | 31 | 31 | 424 | 1.40 | 4 |
| 433a1 | 5 | 125 | −2 | 16 | 8 | 8 | 8 | 8 | 263 | 1.15 | 4 |

[Timings](timings_ms.json) are a local sample. Warm time averages 20 evaluations after building the rows. Direct time covers one unpaired pass including the parent and row controls. Zero clock ticks are shown as <1 ms. Row setup dominates a one-off run at these small primes. No large-prime speedup is inferred.

## Independent checks and normalization

* [Models and points](../../verified_data/sw_exclusions/curves.json) match the repository's [Cremona generator catalog](../../verified_data/sw_exclusions/scan/README.md). GP checked minimality, point membership, rank bounds [2,2], unchanged saturation through 14, trivial torsion and good ordinary reduction. Full generation relies on the catalog. The finite Tamagawa product is 1 throughout. The first two curves have two real components and the last two have one.
* [PARI modular symbols](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell) use the connected period. We divide by $c_\infty$ once in the analytic coefficient. The Manin denominators are 1 or 2. GP checks the central symbol is zero and tests all 4,696 exact Hecke traces. The reduced path evaluates 143 paired parents. The unpaired monomial path uses 2,234 depth-three first moments and (2) in the proof. The direct path enumerates 19,534 units as Teichmüller lifts times powers of $1+p$, using GP cusp evaluation, ordinary integer binomials and an independently lifted unit root. All paths share the same plus symbol. They check 286 parents, 2,234 parent-degree pairs and 51 aggregate entries including degree zero.
* The independent height comparison uses [PARI elliptic-curve routines](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator). At 60 decimal digits we computed $L''(E,1)/(2\,\mathrm{ellbsd}(E)\det H_\infty)$, with $H_\infty$ the real height matrix. The quotient was within $10^{-35}$ of 1. We used this rounded analytic order only in the comparison.
In the convention of [Stein–Wuthrich, §4.4 and Conjecture 5.1](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf), compare with
$$
\mathrm{Tam}_{\rm fin}\,(1-\alpha^{-1})^2\,\#\mathrm{Sha}_{\rm an}\, R_\gamma/\#E(\mathbf Q)_{\rm tors}^2,
\qquad R_\gamma=\frac{\mathrm{ellpadicregulator}(E,p,n,B)}{\log_p(1+p)^2}.
$$

GP compared $n=10,14$ and the projected height determinant $\det((F-s_2G)/\log_p(1+p))$. The code checks absolute precision before reduction. In particular at 389a1/3 and 433a1/5 the Euler valuation is 2 and the regulator valuation is −2. Multiply before reducing, or combine valuations and units. At 709a1/7, $R_\gamma/49=36\bmod343$ and $\epsilon_7=310\bmod343$, so $49\cdot36\cdot310\equiv98\bmod343$. This is a numerical test of the conjectural leading term. It establishes neither the full order of Sha nor general BSD.

## Boundary and falsification tests

* Pairing does not remove the nested or quadratic term. On 709a1/7 omitting either with standard digits gives 147 instead of 98. Replacing $p/\log_p(1+p)$ by 1 gives 245. At 3 the old square term was nonzero on all 12 parents but summed to zero for each curve. The [proof](proof.md) explains the cancellation.
* A first centered implementation missed the carry when a negative child was reduced modulo $p^3$. The corrected code passes both centered and shifted-lift checks on every parent. Suppressing the carry again changes 16 of 21 half-parents on 709a1/7 and gives 196. It changes 7 of 10 on 389a1/5 even though the total stays 49.
* Both 389a1 and 709a1 gave $M_4=0\bmod125$ at 5. The same rank at 571b1 and 433a1 gave 36 and 9, ruling out a general rank-two vanishing law.
* [Atomic tests](boundary.json) cover 26 degree-prime pairs at 3, 5 and 7, including 12,765 scaled Taylor evaluations, explicit witnesses one depth short and the factorial precision loss. The two higher coefficients below also passed on 236 depth-three parents against 5,324 actual depth-five units. Six of eight canonical depth-four results fail. These coefficients have degrees above the rank.

| Curve | p | Shifted $(c_p,c_{p+1})$ | Direct depth five | Canonical depth four |
|---|---:|---|---|---|
| 389a1 | 3 | (2,25) | (2,25) | (20,7) |
| 709a1 | 3 | (2,7) | (2,7) | (20,7) |
| 389a1 | 5 | (111,80) | (111,80) | (61,30) |
| 709a1 | 5 | (85,117) | (85,117) | (10,117) |

## Reproduction

Run from this directory with Python 3.13 and PARI/GP 2.19.1. Set `BSD_GP` to the GP executable or pass `--gp` when GP is outside PATH. Each curve-prime subprocess has an 80-second timeout.

~~~text
python -B verify.py --offline
python -B verify.py
~~~

The first command checks saved integer arithmetic, both Stirling maps, parent expansions, normalized products and the [finite-measure tests](boundary.py). The second reruns [check.gp](check.gp) and compares the untimed receipts. Use `--write` only to regenerate them. [Pre-run questions](plan.md) and [Python checker](verify.py) are included.

[Results](results.json) store degree vectors in ascending order. The `bsd` unit fields have three relative digits. `parts` and `centered` give the full-period contributions to $c_2$ in the order constant, first new, first old, nested first, square new, square old. Each [parent record](parents.json) contains $[b,P,\mathbf c_b,P_{\rm centered},\mathbf M_b]$ for a positive half-parent. Each $P$ starts with $\eta(b)$, then the six terms before multiplication by the Taylor coefficients or division by $c_\infty$. Parent vectors are for one disc. Double their sums to reproduce totals.
