# Localizing four 3-Selmer classes of 53295337.a1

The [previous descent certificate](../../nontrivial_sha/q3/README.md) supplies four independent classical classes \(P,Q,A_1,A_2\). Its signed upper bound makes these four a basis. The two units are read from that certificate. For each of the 12 nonidentity-unipotent primes in [D1](../discovery/D1-result.json), a fresh PARI program finds the rational root \(X\) of the 3-division polynomial in \(\mathbf Q_\ell\) of the short equation \(Y^2=X^3+1501X+2078\). For both choices of \(Y\) it sets
\[
 w=(3X^2+1501)/(2Y),\qquad u=(1+w)/2 .
\]
It evaluates \(24-Y-w(-1-X)\), \(280-Y-w(31-X)\), and both unit representatives at \(u\). For each value \(t\), the code checks \(v_\ell(t)\in3\mathbf Z\) and reads the cubic character of the residue of its unit part. The generator is the smaller nontrivial cube root of unity in \(\mathbf F_\ell\). We choose the smaller ordered pair of reductions \((u,Y)\); reversing the flex negates all four characters. The computations agree at 24 and 43 digits of \(\ell\)-adic precision. The \(P,Q\) ratios agree with the group-theoretic localizations in every D1 row.

At \(\ell=19\) both branches give \(u=10\bmod19\) because 19 divides the index of the octic coordinate order. Their short-model \(Y\) coordinates are 8 and 11. Lifting the flex before evaluating the octic units distinguishes the two branches. The respective four rows are \((1,2,0,1)\) and \((2,1,0,2)\).

## The first full-rank quartet in the sample

| \(\ell\) | \(P\) | \(Q\) | \(A_1\) | \(A_2\) | \(D_1=A_1\) | \(D_2=A_2+2P\) |
|---:|---:|---:|---:|---:|---:|---:|
| 13 | 1 | 2 | 0 | 1 | 0 | 0 |
| 31 | 1 | 0 | 0 | 1 | 0 | 0 |
| 37 | 1 | 2 | 2 | 0 | 2 | 2 |
| 43 | 0 | 1 | 1 | 2 | 1 | 2 |

The \(P,Q\) minor at 13 and 31 is 1 modulo 3. The strict kernel there is spanned by \(D_1,D_2\); both rows kill those two independent classes. At 37 and 43 their \(2\times2\) determinant equals 2 modulo 3. Thus the four-prime evaluation of the full Selmer basis has determinant 2 and the strict group at all four primes is zero. By self-dual Poitou–Tate, relaxing at those four adds no new classes, since the finite localization is onto four lines. The Selmer group with transverse local conditions at all four then vanishes. This implication is finite-dimensional duality using the previously certified upper bound.

Of the 495 quartets drawn from these twelve primes, 281 have full rank. The smallest product with full rank is \(13\cdot31\cdot37\cdot43=641173\). This is a concrete conductor at which to test a length-four modular derivative. The calculation only evaluates descent classes, and the ordinary \(q>3\) comparison of the previous 389a1 analysis does not apply to the supersingular coefficient 3 here. No value of the modular derivative is inferred.

[GP source](flex.gp) · [All sign, precision and determinant checks](raw.txt) · [Preregistration](plan.md) · [Result](result.json)

From the worktree root with BSD_GP pointing to PARI/GP, replay with the following command. The timeout is 70 seconds.

~~~powershell
python -B verified_data/kurihara_length2_codex_audit/selmer4/run.py
~~~
