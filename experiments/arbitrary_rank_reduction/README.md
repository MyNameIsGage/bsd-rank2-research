# Arbitrary-rank Hecke rows and the first rank-four benchmark

Season 2 experiment 3 · 14 December 2026 · Ready for cross-audit

**The first exceptional ordinary prime on 234446a1 is 7.** At this prime $v_7(R_\gamma)=1$ and the three integrators give $c_4\equiv21=3\cdot7\bmod49$, exactly the requested $p$-adic BSD product. The quartic derivative contributes the last 7. Omitting it gives 14.

[General proof](proof.md) · [Arithmetic receipts](audit.json) · [Symbol construction and error bounds](symbols.md) · [Regulator and basis checks](regulator_notes.md) · [Boundary tests](boundary.json)

## Rank-four results

The [Cremona basis](regulator_notes.md) on $y^2+xy=x^3-x^2-79x+289$ is $(6,-1),(4,3),(5,-2),(8,7)$. The conductor is $2\cdot117223$, the discriminant is $468892$, $c_\infty=2$, the Tamagawa product is 2 and the rational torsion group is trivial. Rank bounds $[4,4]$ and independent finite reduction witnesses check rank and local saturation at the audit primes.

All entries from the constant term onward in this table are residues modulo $p^2$. The constant and correction columns include both signs and the full-period normalization.

| $p$ | $a_p$ | $v_p(R_\gamma)$ | Constant | Correction | Paired $c_4$ | Raw $c_4$ | Direct $c_4$ | $2\varepsilon_pR_\gamma$ | $M_4$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | −4 | −2 | 11 | 0 | 11 | 11 | 11 | 11 | 3 |
| 7 | −5 | 1 | 14 | 7 | 21 | 21 | 21 | 21 | 28 |
| 11 | −6 | 0 | 57 | 88 | 24 | 24 | 24 | 24 | 63 |
| 13 | −6 | 0 | 37 | 143 | 11 | 11 | 11 | 11 | 21 |

* **Lower coefficients.** At all four primes, $M_0=M_1=M_2=M_3=0\bmod p^2$ and $c_0,\ldots,c_3$ vanish separately. These were measured before comparing to the BSD product. The signed Stirling conversion gives $c_4=(M_4-6M_3+11M_2-6M_1)/48$ here.
* **Audit coverage.** [960 Hecke rows](rows.csv) pass the exact eigenvalue relation and the non-affine transport replay. The [328 parents](parents.csv) cover 3,632 depth-three unit classes. The code checks 3,304 parent/degree combinations, all $1\le r<p$, including negation and translation by $p^2$. For $p=5,7,11,13$ respectively, the rank-four correction is nonzero on 11, 29, 71 and 134 individual parents. Replacing $F'_4$ by $F'_3$ gives totals 11, 35, 24 and 37. It fails at 7 and 13 and is invisible in the other two totals.
* **Independent arithmetic.** The [scan through 500](regulator.csv) gives 90 good ordinary primes. The only positive valuations are one at 7 and 157. The latter is a regulator result only. The extra control at 5 is anomalous, so multiply the Euler factor of valuation two by $R_\gamma$ before reduction. The comparison uses the product specified in the question. Agreement alone does not establish the full BSD conjecture or the order of Sha.
* **Qualification.** The modular-symbol paths share the same plus symbols. [Wuthrich §9](https://arxiv.org/pdf/1608.06423#page=22) prints $[1/27]^+=1$. Our computations give zero, consistent with $T_3$ at $1/9$. Two twist controls fix the normalization. See the [separate check](symbols.md#independent-controls-and-a-printed-discrepancy). The paper's $c_4\bmod5$ is reproduced.

## What changes with the degree

Lemma 3.1 in the manuscript at cca8ef9 already states a general integral-weight result. The proof here gives an explicit recurrence in every degree, the signed Stirling transform and its inverse. If $m=\lfloor\log_p r\rfloor$, the sharp uniform depth for pointwise constancy modulo $p^2$ is $m+3$. The same Hecke rows reduce that sum to parents of depth $m+2$ using $p^m F'_r$. In particular $r<p$ gives precisely the original depths three and two.

At $r=p$ the exact Taylor remainder still vanishes modulo $p^2$, but the logarithm increment needs an extra digit. From $r=p+1$ even the exact linearization can fail. Correcting the projected series gives another option when higher-precision masses and lower coefficients are available. [boundary.py](boundary.py) verifies 41 finite-difference examples of exact order $r$ at 5, 7 and 11, including all lower moment tests. It also tests degrees $p,p+1,p+2$ of this rank-four curve.

| Prime | Naive depth three, integer lifts | Naive depth three, log lifts | Corrected depth three = shifted parents = direct depth four |
|---|---|---|---|
| 5 | 21, 19, 0 | 6, 14, 15 | 16, 9, 15 |
| 7 | 2, 31, 23 | 16, 3, 30 | 9, 24, 2 |

The corrected path uses masses modulo $p^3$ and the first four coefficients checked modulo $p^3$. The shifted path checks all 1,182 parent/degree cases separately.

## Replay

Run from this directory with Python and NumPy, PARI/GP and Clang on the path, or set BSD_GP and BSD_CC to their executable paths. Tested with Python 3.13.16, NumPy 2.5.5, GP 2.19.1 and Clang 23.1.1 on Windows x64.

~~~sh
python -B regulator.py
python -B audit.py
python -B boundary.py
~~~

Default runs are offline and compare the receipts. Each supports the optional flag `--write` to regenerate its own files. The regulator command also accepts `--source` to verify the pinned public table. GP text receipts include its version and last real digits. A different build can cause text mismatches.

[Kernel](kernel.c) evaluates paired weights without dividing by a root of the falling factorial. [Audit driver](audit.py) independently accumulates unpaired powers by explicit row permutation and evaluates direct binomial sums over every child. [Symbol driver](symbols.py) computes the sparse rows' endpoint data with a bounded Fourier tail. The small-prime implementation builds a fresh sparse cache, so the reported checks do not imply a speedup at this conductor. The general formula is independent of that implementation.

In [parents.csv](parents.csv), $S$ is the weighted connected-period row sum modulo $p$. The constant and linear terms are for one parent. Columns $M_j$ are that parent's connected-period contributions. In [rows.csv](rows.csv) the last entry of $B$ is the infinity label, and $H$ lists the finite convolution in order. The [research plan](plan.md) and [regulator questions](regulator_plan.md) distinguish the initial tests from later probes.
