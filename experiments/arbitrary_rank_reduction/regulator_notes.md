# Independent regulator comparison on 234446a1

The [pinned Cremona allgens table](https://github.com/JohnCremona/ecdata/blob/6fedd3ab463a70e52061ebc0b04832ad19fd2e01/allgens/allgens.230000-239999) gives the minimal model
$$y^2+xy=x^3-x^2-79x+289$$
with free basis $(6,-1),(4,3),(5,-2),(8,7)$. This is the sole curve in class 234446a. [GP curve checks](regulator_curve.txt) give rank bounds $[4,4]$, trivial torsion, $\Delta=468892$, $N=2\cdot117223$, Tamagawa numbers $2,1$, bad traces $-1,1$, global sign $+1$ and $\Omega^+=1.486335923631667768\ldots$. The full period is $2\Omega^+$. The archimedean BSD quotient is numerically 1, which is a consistency check only.

## Regulator scan

The [complete table](regulator.csv) runs from $5$ through $500$. Of 93 primes, 59, 101 and 337 were supersingular. Among the 90 ordinary primes, the regulator was a unit at 86, had valuation $-2$ at 5 and 331, and had valuation $1$ at **7 and 157**. Thus 7 is the first exceptional prime on this curve in the requested range.

| $p$ | $a_p$ | $v_p(R_\gamma)$ | $\alpha\bmod p^2$ | $\varepsilon_p\bmod p^2$ | $2\varepsilon_p R_\gamma\bmod p^2$ |
|---:|---:|---:|---:|---:|---:|
| 5 | −4 | −2 | 16 | 0 | 11 |
| 7 | −5 | 1 | 16 | 16 | 21 |
| 11 | −6 | 0 | 16 | 42 | 24 |
| 13 | −6 | 0 | 137 | 92 | 11 |
| 157 | 9 | 1 | 19163 | 19525 | 5338 |
| 331 | 1 | −2 | 109231 | 0 | 16648 |

[regulator.gp](regulator.gp) uses $\alpha$ the unit root of $X^2-a_pX+p$, $\varepsilon_p=(1-\alpha^{-1})^2$, and PARI's cyclotomic regulator divided by $L^4$ with $L=\log_p(1+p)$. It multiplies by the Euler factor **before** taking residues, including the anomalous primes. The table gives $R_\gamma/p^{v_p(R_\gamma)}\bmod p^3$. Precision parameters 10 and 14 agree on every field. For the six rows above, the [projected height determinant](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadicheightmatrix) $\det((F-s_2H)/L)$ also agrees to three unit digits. This checks the projection and normalization within PARI. The regulator calculation uses no modular symbols or analytic $p$-adic coefficients.

## Exact index and image checks

For each of the six displayed $p$, [regulator_saturation.gp](regulator_saturation.gp) finds four good primes $q\ne p$ with $m_q=\#E(\mathbf F_q)$ exactly divisible by $p$ once. Each [witness row](regulator_saturation.csv) gives $T$ of order $p$ and $d_i$ with $(m_q/p)\bar P_i=d_iT$. This projection kills $pE(\mathbf Q)$, so any relation in $E(\mathbf Q)/pE(\mathbf Q)$ is in the kernel of the matrix of four rows. [regulator_saturation.py](regulator_saturation.py) independently counts points by completing the square, checks all group equations by chord and tangent, and expands the determinants. They are respectively $2,5,4,11,92,41$ modulo $5,7,11,13,157,331$. Hence the points are independent and the rank-four lattice has index prime to each of these primes. PARI's [saturation check](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellsaturation) at bound 14 also leaves this basis unchanged. Full global generation is taken from Cremona.

For v2 Lemma 2.2, reduction at 117223 is multiplicative with discriminant valuation 1. The final three columns of the table supply the auxiliary good prime, its trace and the discriminant $a_q^2-4q$ nonsquare modulo $p$. At $5,7,11,13$ the witnesses are $3,5,3,11$ respectively.

Run `python -B regulator.py --gp /path/to/gp` from this directory with PARI/GP 2.19.1 and Python 3.13 to compare all receipts. The optional `--source` flag refetches the public data and checks its SHA-256 and complete class entry. `--write` regenerates the three receipts. The [probe plan](regulator_plan.md) records questions and bounds.
