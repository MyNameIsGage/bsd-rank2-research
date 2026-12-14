# Why the three valuations in Remark 4.2(c) are one

**Season 2, experiment 1 · 14 December 2026 · Ready for cross-audit**

Under the hypotheses of Theorem 4.1 with $\iota=1$, the [first-column lemma](proof.md) gives
$$
v_p(\kappa)\ge1\quad\Longleftrightarrow\quad
v_p(R_\gamma)\ge-1\quad\text{or}\quad E(\mathbf Q_p)[p]\ne0.
$$
For $p=5,\ m=10$ the [order-ten calculation](order10.md) determines exactly when the valuation is one. On a minimal model,
$$
\min(2,v_5(\kappa))=\min(2,v_5(25R_\gamma)+v_5(c_6)-1).
$$

| Curve at 5 | $v_5(R_\gamma)$ | $v_5(c_6)$ | Smith exponents of $G_1$ | Rank of $25G_e$ mod 5 | $\kappa$ mod 25 | $v_5(\kappa)$ |
|---|---:|---:|---|---:|---:|---:|
| 433a1 | −2 | 1 | 0, 0 | 1 | 23 | 0 |
| 446d1 | −1 | 1 | 0, 1 | 1 | 15 | 1 |
| 563a1 | −1 | 1 | 0, 1 | 1 | 15 | 1 |
| 5077a1 | −2 | 2 | 0, 0, 0 | 0 | 15 | 1 |

**Hypothesis A holds in one direction.** On 446d1 and 563a1 the determinant of the integral matrix $G_1$ has valuation one. Its first column modulo $p$ is a nonzero scalar times the scaled logarithm vector $w=D\mathbf z_f/p$. Consequently the adjugate annihilates $w$ whenever $G_1$ is singular modulo $p$. In the nonsplit case the next digit is nonzero. Singularity of an arbitrary symmetric matrix alone would not suffice.

**The reverse fails.** On 5077a1 the matrix $G_1$ is invertible modulo 5. Local 5-torsion kills the leading contraction. The next digit is nonzero because $25\mid c_6$ but $125\nmid c_6$. A separate numerator calculation gives the same residue 15. On 794a1 the same mechanism gives valuation two.

**Hypothesis B fails.** The fourth order-ten pair in the earlier 12-pair verification, 433a1, already has unit $\kappa$. All order-ten reductions have a point of order two. Among 545 eligible order-ten curves in this experiment, 345 have unit $\kappa$. Local 5-torsion is detected by $25\mid c_6$ in this family.

## Sweep

| Sample | Rank 2 | Rank 3 | $v(R)=-2$, unit $\kappa$ | $v(R)=-2$, $p\mid\kappa$ | $v(R)\ge-1$, unit $\kappa$ | $v(R)\ge-1$, $p\mid\kappa$ |
|---|---:|---:|---:|---:|---:|---:|
| 5, order 10 | 70 | 32 | 71 | 19 | 0 | 12 |
| 5, order 5 | 76 | 29 | 75 | 17 | 0 | 13 |
| 7, order 7 | 79 | 32 | 82 | 18 | 0 | 11 |
| 11, order 11 | 77 | 32 | 82 | 16 | 0 | 11 |
| 13, order 13 | 80 | 32 | 99 | 6 | 0 | 7 |
| Additional 5, order 10 | 443 | 0 | 274 | 103 | 0 | 66 |
| **Total** | **825** | **157** | **683** | **179** | **0** | **120** |

The 982 pairs cover 942 distinct curves. The [summary CSV](summary.csv) covers the primary sample only. All 120 singular reductions of $G_1$ had corank one, rank-one adjugate and $\operatorname{adj}(G_1)w=0\bmod p$. Their last Smith exponents were 1, 2 and 3 in 91, 25 and 4 cases. The other 862 had full rank. The matrix $p^2G_e\bmod p$ had rank zero in all 184 local-torsion cases and rank one in the other 798. Five cases combined local torsion with singularity. Examples with $v(R)=-1$ outside order ten include 4963a1 at 5, 4255a1 at 7, 4858b1 at 11 and 3786a1 at 13.

**Where the formula stops.** The first 102 order-ten rows also fit an untruncated equality. It failed on 14 of the next 443 eligible curves. On 5678d1 the untruncated sum gives 3 and $v_5(\kappa)=2$. On 7566c1 it gives 2 and $v_5(\kappa)=5$. These failures leave the two-digit result intact.

## Reproduction and scope

From this directory, with Python 3.10+ and PARI/GP (tested on Python 3.13 and GP 2.19.1), run

~~~sh
python -B replay.py --gp /path/to/gp
~~~

The default replay compares the committed CSVs offline. Add `--write` to regenerate. [sweep.gp](sweep.gp) also runs directly with `gp -q -f -s 256M sweep.gp`. [replay.py](replay.py) checks valuation and unit precision, calls [fermat.gp](fermat.gp) in bounded batches and runs [order10.gp](order10.gp). The exact numerator replay checks $G_1\bmod p$ and $w\bmod p^2$ on every eligible row, plus $\kappa\bmod p^2$ for all 179 split unit determinants. No new conjectural assumption is used. The proof takes the manuscript's height setup as given. No claim of population frequency is made.

* [Sampling plan](plan.md) and [catalog.py](catalog.py). Source order in [Cremona allgens](https://github.com/JohnCremona/ecdata/tree/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allgens), first curve in each class. The [input format](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/docs/file-format.txt) lists the free generators before torsion. Ranks and bases are taken from those tables without a fresh descent. The extracted fields are converted to affine points and paired with $p,m$. Upstream [Artistic License 2.0](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/LICENSE) applies to the source data. Optional `python -B catalog.py` refetches 32 pinned files and compares [hashes](sources.sha256) and inputs. Use `--cache DIRECTORY` for local copies.
* [Primary input](candidates.txt) takes the first 80 rank-two and 32 rank-three candidates per stratum. [Additional input](holdout.txt) takes the next 500 rank-two order-ten candidates. The [78 exclusions](excluded.csv) all have $p\mid\prod c_\ell$, 21 primary and 57 additional. Every retained pair has $\iota=1$. Selection used no height values.
* [Primary data](sweep.csv), [summary](summary.csv), [additional data](holdout.csv) and [split checks](split.csv). In the summary “low” means valuation −2. In the tables, vR and vK are valuations, Runit and Kunit are their unit parts modulo $p^3$. The three rank fields are mod $p$. Arrays are space-separated and matrices in row-major order. $S$ has adapted basis columns, $\phi$ is the reduction row, $M$ clears the other components, $c$ is the Miller scalar. $z$, P2 and adjA are $\mathbf z_P,p^2G_e,\operatorname{adj}(G_1)$ modulo $p$. $A,w,\det A,\chi$ are stored modulo $p^2$ as defined in the proof. Split rows record the adjusting index $j$, coefficient $b$ and predicted residue.
* [PARI normalization](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadicheightmatrix). For the two height matrices $F,H$, form $G=(F-s_2H)/L$ with $L=\log_p(1+p)$. Check $H=-zz^t$ with $z_i=\log_E(mP_i)/m$, the determinant against the built-in regulator divided by $L^r$, and a unit change in $e$. GP precision parameters 14 and 22 agree on all recorded fields. The original 5077a1 basis is $P_2-P_1,-P_2-P_3,P_3$ in Cremona coordinates, an integral change of determinant one. The manuscript and earlier controls were read at main commit 5a251c4, in `paper/v2/sha_hecke_rows_v2.tex` and `verified_data/anomalous_e2_invariance/verify_lemma.log`.
