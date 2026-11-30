# Rank-two regulator exclusions through conductor 1000

30 November 2026. Among the **18** rational isomorphism classes of rank-two elliptic curves over \(\mathbf Q\) with conductor \(N\le1000\), exactly **24** good ordinary curve-prime pairs with \(p<50000\) have \(v_p(\operatorname{Reg}_\gamma)\ge1\). For every pair the calculation proves \(\Sha(E/\mathbf Q)[p^\infty]=0\). The unique valuation-two pair is **709a1 at 7**, where the quadratic coefficient is \(98=2\cdot7^2\bmod343\). [Compact certificate](../verified_data/sw_exclusions/certificate.json) · [All prime-by-prime regulator results](../verified_data/sw_exclusions/scan/regulators.csv)

## Catalog and coverage

The extraction tests rank and conductor on every curve in Cremona's first allgens block, with no filter on curve number. All 18 resulting models have Cremona number 1. The calculation uses their minimal integral equations and full rational bases, including nonintegral generator coordinates on 817a1 and 997b1. A separate descent gives rank bounds \([2,2]\) on every model entering the coefficient table. [Pinned catalog and extraction](../verified_data/sw_exclusions/catalog.py) · [Models and bases](../verified_data/sw_exclusions/curves.json)

All 5,133 primes below 50,000 were classified for each curve. The 92,394 pairs comprise 91,918 good ordinary, 448 good supersingular and 28 bad reductions. Among the 91,915 odd ordinary pairs the normalized regulator valuations are \(-2\) in 191 cases, \(-1\) in three, zero in 91,697, one in 23 and two in one. For the three good ordinary pairs at 2 the generator of the torsion-free cyclotomic quotient is 5. The valuations for 433a1, 563a1 and 643a1 are respectively \(-4,-3,-2\). The three curves with no positive valuation anywhere in the scan are **643a1, 681c1 and 997b1**. [Odd-prime precision proof](../verified_data/sw_exclusions/scan/README.md) · [Two-adic valuations and descent](../verified_data/sw_exclusions/two/README.md)

## Fixed-prime certificate table

Write \(c_2=[T^2]L_p(E,T)\) on the trivial cyclotomic branch, with \(T=(1+p)^{s-1}-1\) at odd \(p\), and use the full real Néron period. Each linked receipt reconstructs \(c_2\bmod p^2\) from its integration blocks. The last column is the first nonzero digit of \(c_2\), at exponent \(v=v_p(\operatorname{Reg}_\gamma)=v_p(c_2)\).

| Curve | \(p\) | \(a_p\) | \(v\) | \(c_2\bmod p^2\) | \(c_2/p^v\bmod p\) |
|---|---:|---:|---:|---:|---:|
| [389a1](../verified_data/sw_exclusions/evaluator/389a1_16231.json) | 16,231 | 128 | 1 | 154,746,354 | 9,534 |
| [433a1](../verified_data/sw_exclusions/evaluator/433a1_13.json) | 13 | -5 | 1 | 39 | 3 |
| [446d1](../verified_data/sw_exclusions/evaluator/446d1_7.json) | 7 | -4 | 1 | 7 | 1 |
| [446d1](../verified_data/sw_exclusions/evaluator/446d1_3001.json) | 3,001 | 38 | 1 | 2,388,796 | 796 |
| [563a1](../verified_data/sw_exclusions/evaluator/563a1_4723.json) | 4,723 | 70 | 1 | 22,117,809 | 4,683 |
| [563a1](../verified_data/sw_exclusions/evaluator/563a1_15773.json) | 15,773 | -113 | 1 | 43,596,572 | 2,764 |
| [571b1](../verified_data/sw_exclusions/evaluator/571b1_4211.json) | 4,211 | -105 | 1 | 15,509,113 | 3,683 |
| [655a1](../verified_data/sw_exclusions/evaluator/655a1_7.json) | 7 | -3 | 1 | 28 | 4 |
| [655a1](../verified_data/sw_exclusions/evaluator/655a1_31.json) | 31 | -2 | 1 | 403 | 13 |
| [655a1](../verified_data/sw_exclusions/evaluator/655a1_18013.json) | 18,013 | 22 | 1 | 130,215,977 | 7,229 |
| [655a1](../verified_data/sw_exclusions/evaluator/655a1_23819.json) | 23,819 | -53 | 1 | 494,101,336 | 20,744 |
| [664a1](../verified_data/sw_exclusions/evaluator/664a1_59.json) | 59 | 7 | 1 | 2,419 | 41 |
| [707a1](../verified_data/sw_exclusions/evaluator/707a1_29.json) | 29 | -4 | 1 | 406 | 14 |
| [709a1](../verified_data/sw_exclusions/evaluator/709a1_5.json) | 5 | -3 | 1 | 10 | 2 |
| [709a1](../verified_data/sw_exclusions/evaluator/709a1_7.json) | 7 | -4 | 2 | 0 | 2 |
| [718b1](../verified_data/sw_exclusions/evaluator/718b1_7.json) | 7 | -5 | 1 | 7 | 1 |
| [718b1](../verified_data/sw_exclusions/evaluator/718b1_307.json) | 307 | 16 | 1 | 38,068 | 124 |
| [794a1](../verified_data/sw_exclusions/evaluator/794a1_5437.json) | 5,437 | -3 | 1 | 7,791,221 | 1,433 |
| [817a1](../verified_data/sw_exclusions/evaluator/817a1_101.json) | 101 | -17 | 1 | 9,595 | 95 |
| [817a1](../verified_data/sw_exclusions/evaluator/817a1_4201.json) | 4,201 | -44 | 1 | 4,499,271 | 1,071 |
| [916c1](../verified_data/sw_exclusions/evaluator/916c1_5.json) | 5 | -3 | 1 | 20 | 4 |
| [944e1](../verified_data/sw_exclusions/evaluator/944e1_35393.json) | 35,393 | 246 | 1 | 677,563,592 | 19,144 |
| [997c1](../verified_data/sw_exclusions/evaluator/997c1_37.json) | 37 | 4 | 1 | 666 | 18 |
| [997c1](../verified_data/sw_exclusions/evaluator/997c1_811.json) | 811 | -8 | 1 | 637,446 | 786 |

For 709a1 at 7 the depth-two result is zero modulo 49. Direct integration over the \(6\cdot7^3=2058\) unit residue classes modulo \(7^4=2401\) gives \((c_0,c_1,c_2)\equiv(0,0,98)\bmod343\). The quadratic digit is therefore 2. The height calculation separately gives \(\operatorname{Reg}_\gamma/49\equiv1\bmod7\). [Higher-precision and local receipts](../verified_data/sw_exclusions/arithmetic.json)

## Hecke rows at prime and composite tame level

Let \(s\) denote the classical plus symbol for the positive real component and \(c_\infty=\#\pi_0(E(\mathbf R))\). For a unit \(b\) the full-period cylinder mass is
\[
\mu_n(b)=\frac{\alpha^{-n}s(b/p^n)-\alpha^{-n-1}s(b/p^{n-1})}{c_\infty},
\qquad \alpha^2-a_p\alpha+p=0,\quad v_p(\alpha)=0 .
\]
The symbol \(s(r)\) uses the oriented path from \(\infty\) to \(r\). Compute the common denominator \(d\) of all component-period Manin symbols. Every path is an integral sum of translates of these generators. The check \(p\nmid d c_\infty\) gives an integral measure at each of the 24 targets. [PARI period conventions](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell) · [Stein–Wuthrich, §3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=6)

Primitive bottom rows modulo \(N\), up to unit scaling, parametrize \(\Gamma_0(N)\backslash\mathrm{SL}_2(\mathbf Z)\). The driver enumerates these orbits and lifts each to an integral determinant-one representative \(v\). For every Farey edge \(gD_0\), with \(D_0\) the path from \(\infty\) to 0, the selected representative gives \(h=g v^{-1}\in\Gamma_0(N)\). Writing \(h=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\), the Hecke labels transform by \(t\mapsto (B+tD)/(A+tC)\) in the projective line modulo \(p\). The argument applies at every \(p\nmid N\), including levels divisible by prime powers. [Original derivation with the two pole cases](prime16231_certificate.md) · [General row builder](../verified_data/sw_exclusions/evaluator/rows.gp)

For each \(v\) compute \(B_u=d\,s(\gamma_u vD_0)\) for all \(u\in\mathbf P^1(\mathbf F_p)\), with \(\gamma_t=\left(\begin{smallmatrix}1&t\\0&p\end{smallmatrix}\right)\) and \(\gamma_\infty=\mathrm{diag}(p,1)\). Check the integer identity \(\sum_u B_u=a_p\,d\,s(vD_0)\). A cyclic product in \(\mathbf F_p[X]/(X^p-1)\) with kernel \(K(0)=0,\ K(j)=-j^{-1}\) gives all reciprocal sums \(H_x=\sum_{u\ne x,\infty} B_u/(u-x)\). The inverse fractional linear action recovers the first weighted child moment of each path from those sums and the finite row moments. Pairing complete parent discs with their negatives restores the full-period scaling by \(2/(d c_\infty)\). [Integration driver](../verified_data/sw_exclusions/evaluator/evaluate.py) · [Integer kernel](../verified_data/sw_exclusions/evaluator/integrate.c)

For precision put \(F(y)=y(y-1)/2\) and \(\ell(x)=\log_p(x/\omega(x))/\log_p(1+p)\). At \(x=b+p^2t\), one has \(\ell(x)\equiv\ell(b)+pt/b\bmod p^2\). Thus \(F(\ell(x))\) agrees modulo \(p^2\) with its constant and linear Taylor terms. The constant integrates against the exact parent mass by distribution. In the linear term the parent-symbol contribution sums to zero modulo \(p\), leaving the weighted child moment. The measure is integral, so the absolute error belongs to \(p^2\mathbf Z_p\). For direct integration at precision \(p^k\), the log index modulo \(p^k\) is constant on unit cylinders modulo \(p^{k+1}\). At odd \(p\) the polynomial \(F\) preserves this congruence, which gives the stated \(7^3\) precision for 709a1.

## Deduction for the Tate–Shafarevich group

For every positive row the local receipt records a good Frobenius with nonsquare characteristic discriminant modulo \(p\) and a multiplicative prime \(m\ne p\) with \(p\nmid v_m(\Delta_{\min})\). The first witness gives residual irreducibility. The second gives an inertia transvection. Irreducibility gives a conjugate with a distinct fixed line. In a basis of those two lines, powers generate the two elementary unipotent subgroups and hence \(\mathrm{SL}_2(\mathbf F_p)\). The cyclotomic determinant gives full residual image. Every target has \(p\ge5\), so Stein–Wuthrich Proposition 7.2 gives full \(p\)-adic image. The local receipts also check trivial rational torsion and \(p\)-unit Tamagawa product and ordinary multiplier \(\epsilon=(1-\alpha^{-1})^2\). [Local witnesses](../verified_data/sw_exclusions/arithmetic.json) · [Stein–Wuthrich, §§6–7](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20)

For the ordinary Selmer characteristic series \(f_E\), Theorem 6.1 gives \(\operatorname{ord}_T f_E\ge2\) from the rational rank. Theorem 7.3 gives \(L_p=f_E d_E\) with \(d_E\in\mathbf Z_p[[T]]\). Hence the analytic constant and linear terms vanish **exactly**. Each nonzero quadratic term forces \(\operatorname{ord}_T f_E=2\), so Theorem 6.1 gives finiteness of the primary group and the valuation of the algebraic leading term. Removing the checked unit local factors gives, in every row,
\[
0\ \le\ v_p\bigl(\#\Sha(E/\mathbf Q)[p^\infty]\bigr)\
\le\ v_p(c_2)-v_p(\operatorname{Reg}_\gamma)=0 .
\]
This proves the 24 fixed-prime assertions. The first nonzero digit of each analytic coefficient also agrees with that of the arithmetic expression for Sha order one. The proof of the order bound uses only the valuations. [Receipt verifier](../verified_data/sw_exclusions/verify.py)

## Verification and prior work

For 172 selected pairs, including all 24 positive rows, a higher-precision canonical regulator and a point count by a quadratic-character sum reproduce the census digits and traces. The two height methods share PARI's vector height implementation and the rational basis. [Control results](../verified_data/sw_exclusions/scan/checks.json)

The evaluator checks every row's Hecke identity, a direct Cauchy sum in every row, selected complete weighted child sums and coverage of every parent disc. A separate ungrouped integral computes all 12 positive cases with \(p\le101\), including the third digit at 7. The methods share PARI's elliptic-curve modular symbol, its period calibration and the measure definition. The height scan supplies the target list. Its digits enter the comparison after integration. The fresh 389a1 result also agrees with the archived certificate in its coarse contribution, correction and final residue. [Direct integral source](../verified_data/sw_exclusions/arithmetic.gp) · [Archived 16231 certificate](prime16231_certificate.md)

Stein–Wuthrich Theorem 12.3 treats 389a1 through \(p<48859\), with the single good ordinary exception 16231. Their Theorem 1.1 already proves the Sha conclusion for all 14 rows here with \(p<1000\). Remark 12.2 gives a valuation-two example at conductor 17856, outside this catalog. The six positive rows in Kundu–Ray's published first-ten-curve table through \(p=1000\) agree with this census. Nine of the ten rows above 1000 concern pairs beyond the archived 16231 certificate. Literature priority and external independent review of this release remain open. [Stein–Wuthrich](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf) · [Kundu–Ray, table following Theorem 3.13](https://arxiv.org/pdf/2102.02411#page=10)

## Replay

From the repository root use PARI/GP 2.19.1, Python 3.13.16 and Clang 23.1.1, or compatible installations. Set BSD_GP and BSD_CC to the executable paths. The catalog command alone uses the network. Its --allgens option accepts a local copy of the pinned data block. The final command reconciles the released receipts offline with Python alone.

~~~powershell
python -B verified_data/sw_exclusions/catalog.py
python -B verified_data/sw_exclusions/scan/run_scan.py
python -B verified_data/sw_exclusions/scan/check_scan.py
& $env:BSD_GP -fq verified_data/sw_exclusions/two/check.gp
python -B verified_data/sw_exclusions/evaluator/replay.py --jobs 2 --workers 6 --outdir verified_data/sw_exclusions/evaluator
python -B verified_data/sw_exclusions/check_arithmetic.py
python -B verified_data/sw_exclusions/verify.py
~~~
