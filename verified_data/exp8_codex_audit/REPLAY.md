# Independent replay

Run from this directory in a clone containing Git objects `aa6df4f` and `4f64329`. Use Python 3.10+ with assertions enabled, NumPy for the Taylor check, and GP on PATH or set `BSD_GP` to the executable. Tested with Python 3.13, NumPy 2.5.5 and PARI/GP 2.19.1. Each GP process has an 85-second limit.

```sh
python -B taylor.py
python -B census.py
```

Both runs work offline and regenerate the checked-in results. Git supplies data and comparators only. No peer scripts are run. The [audit](../../synthesis/exp6_fix_and_exp8_codex_audit.md) gives the verdicts.

## Inputs and outputs

* `taylor.py` uses the six models from Experiment 6. It computes Fourier coefficients with `ellan` and reevaluates the symbols at unequal Fricke split heights scaled by 9/8 and 8/9. It checks residuals below $10^{-6}$, evenness and integer Hecke relations with the rank-two value at cusp zero. This is numerical reconstruction with consistency checks. It does not certify Fourier roundoff. `taylor.json` retains all bins, coefficients, capped minima and file digests. A zero polynomial at the working precision has no detectable first minimum. The `all_zero` flag marks this situation, including the depth-three reduction of `2590c`.
* `inputs.json` is a filtered, reformatted extract of John Cremona's [ecdata](https://github.com/JohnCremona/ecdata/tree/6fedd3ab463a70e52061ebc0b04832ad19fd2e01) `allbsd` and `allgens` tables. The data retain the [Artistic License 2.0](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/LICENSE). `python -B select_pairs.py` optionally rebuilds it from 40 public files through conductor 199999, with SHA-256 checks against the snapshot. Each class member stores the model, torsion order, Tamagawa product, rounded analytic Sha and affine free generators. Ranks and generation are catalogue inputs. The selector uses member number 1 for the primary sample and counts points by enumeration.
* `pairs.csv` has one record per distinct curve and prime. Group 0 is the primary census, groups 1–4 are the four peer probes. The 30 overlaps carry both numbers. `summary.json` includes the exclusions and isogeny checks. Its translation grids index the nine pairs of coefficients 0–2 of a rational 3-torsion generator added to the two free lifts. `census.py` compares the primary inputs, GP input lines, every published CSV and JSON row, aggregate strata and the available probe subsets. The probe file contains summaries and selected rows only. Timings are excluded.
* In `pairs.csv`, `R_u2` and `K_u2` are unit parts modulo $p^2$. Auxiliary p-adic valuations cap at 12, and `v_c6=99` denotes exact zero. `smith` lists elementary-divisor valuations. `v_fc`, `v_chi` and `v_err` use −99 when $\iota=0$. `alternate_iota`, `cancellation` and `fq` use −1 for inapplicable checks. The peer's `tor_log_agree=1` at $\iota=0$ is a placeholder. Only $\iota=1$ admits this comparison.

## Independent arithmetic

The [PARI height convention](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadicheight) gives two components $F,H$. Polarize the heights of $P_i$ and $P_i+P_j$. For $m=\#E(\mathbf F_p)$ compute $z_i=\log_E(mP_i)/m$, check $H=-zz^t$ to 12 digits and put $L=\log_p(1+p)$, $G=(F-s_2H)/L$. Check $\det G$ against `ellpadicregulator` divided by $L^r$. Compute
$$
\kappa=-\det\begin{pmatrix}G&z\\z^t&0\end{pmatrix}
=L\left(\det((F-H)/L)-\det(F/L)\right).
$$
The second equality uses the affine rank-one dependence and evaluates at 0 and 1. Require at least six relative digits of agreement and repeat at 19 and 29 digits.

For the local test choose any nonzero $T\in E(\mathbf F_p)[p]$ and lift its ordinate modulo $p^2$ at fixed $x$. This works since $T$ is not 2-torsion. Change $a_6$ by a multiple of $p^2$ to make the lifted point exact over $\mathbf Q$ and multiply it by $p$. The models agree over $\mathbf Z/p^2$, including their group laws. Test whether the result is infinity modulo $p^2$ by checking $O$ or $v_p(x)\le-4$. Indeed $v_p(m)=1$, and for odd $p$ the formal log identifies $E_1,E_2$ with $p\mathbf Z_p,p^2\mathbf Z_p$. Thus $pE_1=E_2$, so exactly in this case a correction in $E_1$ kills the multiple. Any nonzero local $p$-torsion must reduce to a generator of this unique order-$p$ subgroup.

For the [adapted basis](../../experiments/anomalous_kappa_anomaly/proof.md) find the kernel by enumeration and the Miller coefficient by a balanced addition tree for $(p-1)T$ with the closing vertical line. Use the same first nonzero pivot and least positive residue for $c$ when comparing higher valuations. Compute Smith exponents on the integral matrix lifted modulo $p^{12}$ and check their sum against $v(d)$. For split unit $d$, choose the adjusted first point with log in $p^2\mathbf Z_p$, put $W=pM f'_1$ and record `fq` $=(\operatorname{num}(x(W))^{p-1}-1)/p\bmod p^2$. Test $\kappa\equiv d\,\mathrm{fq}/(Mc)^2\bmod p^2$ at 29 digits with exact rational point operations.

For each torsion-free target with $\iota=0$, `edge` quotients candidate sources by rational order-$p$ kernels, checks the reduced kernel order and minimal model, then expresses each image exactly in the target generators. The reported index is the absolute determinant of these columns. In five cases the final map starts at member 2. The indicated order-$p$ kernel survives reduction, so the finite image has size $m/p$. With index one this accounts for the zero reduction on the listed target generators.
