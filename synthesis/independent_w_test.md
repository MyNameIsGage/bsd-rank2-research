# Independent test of the split-prime ratio h_r / w_r²

30 November 2026. This is an independent recomputation of the project's claimed identity \(h_r/w_r^2\equiv-2\pmod 7\) for \(E=389\mathrm a1\), with new code that shares no program with the project. It also includes one pre-registered test on a curve the project had never used for this identity.

**Result.** For 389a1 at \(q=7\), every eligible prime \(r\le 300{,}702{,}319\) satisfies the expected pattern. There are **1,189 eligible primes: 1,003 with \(P,Q\) independent mod 7, all with \(h_r/w_r^2\equiv5\equiv-2\), and 186 dependent, all with \(w_r=0\) and \(h_r=0\).** These include the project's 25 primes through 5,668,027 and 1,164 new ones above it. No ratio other than \(5\equiv-2\) occurs. On the new curve **2045c1**, the constant was written down before any \(h_r\) existed. It is \(-c_\infty\,\#\Sha_{\rm an}\,c/T^2=-1\cdot1\cdot3/1=-3\equiv4\pmod7\). All **31** independent eligible primes \(r\le 12{,}000{,}000\) gave exactly 4, and all 10 dependent ones gave \(w_r=h_r=0\). No ratio failed anywhere, so there is no failing \((q,r,g,w_r,h_r)\) to report.

These are finite congruence tests at a fixed coefficient prime. They prove nothing about other primes \(q\), about other conductors \(r\), or about the order of any Tate–Shafarevich group. [Result rows and scripts](../verified_data/independent_w_test/) · [Pre-registration](../verified_data/independent_w_test/PREDICTION.txt)

## What was computed

**Curve and points.** \(E:y^2+y=x^3+x^2-2x\), \([0,1,1,-2,0]\), \(P=(0,0)\), \(Q=(1,0)\). Coefficient prime \(q=7\).

**Eligibility.** We need \(r\) prime, \(r\nmid 389\cdot7\), \(49\mid r-1\), and both invariant factors of \(E(\mathbf F_r)\) divisible by 7. PARI's `ellap` and `ellgroup` decide this in the main run. A PARI-free test repeats it: \(E[7]\subset E(\mathbf F_r)\) holds exactly when the 7-division polynomial \(\psi_7\) splits into linear factors over \(\mathbf F_r\) and one 7-torsion point has a rational \(y\). Then Frobenius acts as a scalar on \(E[7]\), and that scalar is \(+1\).

**\(w_r\) from division points.** For \(R\in\{P,Q\}\) we factor \(\phi_7(X)-x_R\,\psi_7(X)^2\), of degree 49, over \(\mathbf F_r\). We take a root in \(\mathbf F_r\) if there is one; otherwise an irreducible factor of degree 7 defines \(\mathbf F_{r^7}\). We then solve for \(y\) and fix the sign so that \(7R'=R\) exactly. We put \(u_R=\mathrm{Frob}(R')-R'\), with Frobenius the coordinatewise \(r\)-th power, and check that \(u_R\in E(\mathbf F_r)[7]\). Finally \(w_r=\log_\zeta e_7(u_P,u_Q)\) with \(\zeta=g^{(r-1)/7}\), where \(g\) is the least primitive root. No Tate pairing or Miller-loop shortcut to the Kummer class is used; a Weil pairing is evaluated only on the two explicit 7-torsion points.

**Dependence, decided without pairings.** Using PARI's `ellgroup` generators \(G_1,G_2\) of \(E(\mathbf F_r)\), we multiply by the prime-to-7 part of \(\#E(\mathbf F_r)\) and solve the two-dimensional discrete logarithm on the 7-primary part by enumeration. \(P,Q\) are independent in \(E(\mathbf F_r)/7\) exactly when the \(2\times2\) determinant of the coordinates mod 7 is nonzero. This uses neither division points nor pairings.

**\(h_r\).** \(H_r=\sum_{a\in(\mathbf Z/r)^\times}\binom{j(a)}2M^+(a/r)\) with \(j(a)=(-\log_g a)\bmod 7\in[0,6]\), and \(h_r=H_r\bmod7\). \(H_r\) is an exact integer computed in integer arithmetic. A residue \(h_r=0\) is therefore an exact zero of a computed integer, not an error interval that happens to contain zero. In the dependent rows \(H_r\) itself is a nonzero multiple of 7; at \(r=1{,}692{,}167\), for example, \(H_r=12{,}460=7\cdot1780\).

### Normalization

\[
M^+(x)=\frac{\operatorname{Re}\,2\pi i\int_{i\infty}^{x}f(z)\,dz}{\Omega_0},
\]

where \(f\) is the newform with \(a_1=1\) and \(\Omega_0\) is the **real period of the identity component** of \(E(\mathbf R)\) for the minimal Néron differential \(dx/(2y+a_1x+a_3)\). For 389a1, \(\Omega_0=2.4902125608550550753\ldots\), which is half of the full real period \(4.98042512171011\ldots\) because \(E(\mathbf R)\) has two components. For 2045c1, \(\Omega_0=\Omega_{\rm full}=3.3244249310172747546\ldots\) (one component). We computed \(\Omega_0\) by our own quadrature and compared it with PARI's `E.omega[1]`. This matches the project's stated convention.

PARI's `msfromell(E,1)` symbol turns out to be in exactly these units for both curves. On six closed paths \(\{\infty\to a/N\}\) per curve, our numerically integrated q-expansion divided by `mseval` gave 1 to within \(10^{-34}\).

**The one calibration point.** At \((q,r)=(7,38711)\), \(g=7\), our sum gives \(H=90\), so \(h=6\), the project's value. It also gives \(w=5\) and ratio \(6/25\equiv5\). This was the only value we compared before the run. Everything else is a test.

## Task 1: \(q=7\) on 389a1

### The fifteen requested conductors

| r | g | w_r | H_r (integer) | h_r | h_r/w_r² | P,Q independent mod 7 |
|---:|---:|---:|---:|---:|---:|:---:|
| 38,711 | 7 | 5 | 90 | 6 | 5 | yes |
| 1,375,921 | 22 | 6 | −4,468 | 5 | 5 | yes |
| 1,655,123 | 2 | 1 | 2,798 | 5 | 5 | yes |
| 1,692,167 | 7 | 0 | 12,460 | 0 | — | no |
| 1,929,523 | 3 | 5 | −6,700 | 6 | 5 | yes |
| 1,947,653 | 2 | 2 | 426 | 6 | 5 | yes |
| 2,015,371 | 3 | 0 | 21,280 | 0 | — | no |
| 2,413,153 | 10 | 3 | −35,494 | 3 | 5 | yes |
| 2,724,401 | 12 | 2 | 13,922 | 6 | 5 | yes |
| 3,155,993 | 3 | 5 | −14,078 | 6 | 5 | yes |
| 3,316,517 | 2 | 0 | 14,616 | 0 | — | no |
| 3,348,563 | 2 | 3 | 5,400 | 3 | 5 | yes |
| 3,414,713 | 3 | 1 | −17,992 | 5 | 5 | yes |
| 3,673,727 | 5 | 4 | −13,010 | 3 | 5 | yes |
| 3,825,529 | 13 | 1 | 6,550 | 5 | 5 | yes |

Twelve rows are independent, all with ratio 5, and three are dependent with \(w_r=h_r=0\).

**The requested list is not the full eligible set.** Our scan finds 17 eligible primes below 4,000,000. The list omits **1,787,717** (\(g=2\), \(w=2\), ratio 5) and **2,381,107** (\(g=5\), \(w=3\), ratio 5), both eligible and independent. It also includes three dependent primes. The PARI-free eligibility test confirms all 17. Through the project's previous endpoint 5,668,027 we find **25 eligible primes: 20 independent, all with ratio 5, and 5 dependent with \(h=0\)**, matching the project's counts.

After our rows were computed, a separate read-only script compared them with the project's published table `uniformity_lemma/combinations/lifts.csv`. All 25 rows agree in \(r\), \(g\), the integer \(H_r\), and even the sign of \(w_r\). The comparison was neither an input nor a calibration. [Comparison log](../verified_data/independent_w_test/compare_project_lifts.log)

### Extension beyond 5,668,027

The scan listed every eligible prime in \((5{,}668{,}027,\ 500{,}000{,}000]\), 1,880 of them, and processed them in increasing order with 30 workers. Gage asked for the run to be stopped once it passed \(3\cdot10^8\). It ran from 15:12:51 to 15:39:22 (26.5 minutes of wall time, 12.85 worker-hours across 30 workers) and was stopped there. The finished rows are exactly the first **1,164** primes of the eligible list, with no gaps and no partially written rows. So the census below is **complete for every eligible \(r\) with \(5{,}668{,}027<r\le300{,}702{,}319\)**. The next eligible prime, 300,871,271, was not computed, nor was anything above it.

| Range of \(r\) | Eligible | Independent, ratio 5 | Independent, other ratio | Dependent, \(h=0\) | Dependent, \(h\ne0\) |
|---|---:|---:|---:|---:|---:|
| 5,668,028 – 50,000,000 | 205 | 179 | 0 | 26 | 0 |
| 50M – 100M | 213 | 185 | 0 | 28 | 0 |
| 100M – 150M | 215 | 174 | 0 | 41 | 0 |
| 150M – 200M | 166 | 138 | 0 | 28 | 0 |
| 200M – 250M | 174 | 153 | 0 | 21 | 0 |
| 250M – 300,702,319 | 191 | 154 | 0 | 37 | 0 |
| **Total new** | **1,164** | **983** | **0** | **181** | **0** |
| With the 25 through 5,668,027 | 1,189 | 1,003 | 0 | 186 | 0 |

In every row, \(w_r=0\) holds exactly when the group-generator test finds \(P,Q\) dependent, in all 1,189 rows with no exception. Every bin vector sums to zero. The dependent fraction \(181/1164=15.5\%\) is close to the Kummer prediction \(1-|\mathrm{GL}_2(\mathbf F_7)|/7^4=16.0\%\). The values \(w_r=1,\dots,6\) occur 153 to 178 times each.

In 41 rows one of \(P,Q\) was already divisible by 7 in \(E(\mathbf F_r)\), so its division point lay in \(\mathbf F_r\); the other 1,123 rows needed \(\mathbf F_{r^7}\). The smallest \(|H_r|\) among independent rows is 96 and the largest \(|H_r|\) is 1,687,634. [Extension rows](../verified_data/independent_w_test/q7_389a1_extension.csv) · [Run log](../verified_data/independent_w_test/q7_extension.log)

## Task 2: the pre-registered curve 2045c1

**Choice.** We searched for rank-two curves with \(\Delta<0\), so \(c_\infty=1\), and Tamagawa product \(c\not\equiv1\pmod q\). With \(|a_4|,|a_6|\le400\) there were no prime-conductor examples with \(c\ge2\), so we allowed squarefree composite conductors. We chose \([1,1,1,-10,12]\) of conductor \(2045=5\cdot409\) because \(c=3\) gives a predicted constant \(-3\equiv4\pmod7\). That value differs from each easy alternative:

- \(-1\equiv6\) if the Tamagawa factor were absent;
- \(-2\equiv5\) if the 389a1 constant were universal;
- \(-6\equiv1\) if \(c_\infty=2\) were used;
- \(+3\) if the sign were flipped.

The smaller candidates passed over were:

- conductors 1070–1662 with \(c=4\), each with three prime factors (2045 has two, so fewer cusp classes);
- 2038 with \(c=9\), whose prediction \(-9\equiv5\) coincides with the 389a1 constant.

The choice used only the invariants below.

The project's rank-two BSD-quotient catalog `nontrivial_sha/rank2_through_5000.csv` lists this curve as 2045c1, with the same period and regulator. We take the label from that row. The curve appears in no split-prime, Kummer or Mazur–Tate test of the project, and it is not among the thirteen excluded curves.

| Invariant | Value (PARI 2.19.1) |
|---|---|
| Model | \(y^2+xy+y=x^3+x^2-10x+12\), minimal |
| Conductor | \(2045=5\cdot409\); one-curve isogeny class; `ellmaninconstant` 1 |
| Discriminant | \(-51125=-5^3\cdot409\), so \(c_\infty=1\) |
| Local data | split \(I_3\) at 5 (\(c_5=3\)), nonsplit \(I_1\) at 409 (\(c_{409}=1\)); \(c=3\) |
| Torsion | \(T=1\) |
| Rank | `ellrank` bounds \([2,2]\); analytic rank 2 |
| Basis | \(P=(2,-4)\), \(Q=(3/4,13/8)\): `ellsaturation` at all primes \(\le1000\), then LLL |
| \(\#\Sha_{\rm an}\) | \((L''(1)/2)\,T^2/(\Omega\,\mathrm{Reg}\,c)=1.000\ldots\) (37 digits) |
| \(q=7\) | \(a_7=-4\) (good ordinary); \(7\nmid N\cdot\#\Sha_{\rm an}\cdot c\) |
| Image mod 7 | full by Serre's three Frobenius criteria, nonzero trace imposed on both discriminant tests (witnesses 19, 23, 19) |

We wrote the prediction to `PREDICTION.txt` at 2026-11-30T15:16:47−07:00, before any modular-symbol table, ray sum or \(h_r\) of this curve existed. The file was not changed afterwards: SHA-256 `6b92a0990d04573fbcb73bcfb0a9aa32278233f2cdd90a2c6fc89b475b2edcb4`, modified 15:17:02. The first \(h_r\) ran at 15:19:13.

The scan ran from the smallest eligible prime upward, first to 4,000,000 and then to 12,000,000. Both cutoffs were fixed before looking at \(h\), and every eligible prime in range is reported.

| r | g | w_r | H_r (integer) | h_r | h_r/w_r² | P,Q independent mod 7 |
|---:|---:|---:|---:|---:|---:|:---:|
| 243,433 | 5 | 0 | 686 | 0 | — | no |
| 379,849 | 11 | 0 | −1,372 | 0 | — | no |
| 604,073 | 3 | 2 | −2,896 | 2 | 4 | yes |
| 766,067 | 2 | 2 | −873 | 2 | 4 | yes |
| 1,178,843 | 2 | 0 | −616 | 0 | — | no |
| 1,418,257 | 5 | 3 | 3,102 | 1 | 4 | yes |
| 2,093,869 | 2 | 0 | −3,647 | 0 | — | no |
| 2,239,889 | 3 | 6 | −1,445 | 4 | 4 | yes |
| 2,528,891 | 6 | 6 | 382 | 4 | 4 | yes |
| 3,056,327 | 7 | 5 | −7,362 | 2 | 4 | yes |
| 3,079,357 | 2 | 2 | −1,860 | 2 | 4 | yes |
| 3,503,893 | 5 | 0 | −10,353 | 0 | — | no |
| 3,822,883 | 2 | 1 | 27,612 | 4 | 4 | yes |
| 4,135,993 | 10 | 2 | −1,433 | 2 | 4 | yes |
| 4,345,811 | 2 | 5 | 26,826 | 2 | 4 | yes |
| 4,929,401 | 3 | 5 | −25,947 | 2 | 4 | yes |
| 5,205,467 | 2 | 5 | 12,616 | 2 | 4 | yes |
| 5,358,739 | 7 | 0 | −1,708 | 0 | — | no |
| 5,388,433 | 5 | 1 | 7,109 | 4 | 4 | yes |
| 5,594,723 | 2 | 1 | −72,509 | 4 | 4 | yes |
| 5,608,541 | 2 | 1 | 2,181 | 4 | 4 | yes |
| 6,411,749 | 2 | 5 | −10,589 | 2 | 4 | yes |
| 6,442,129 | 13 | 4 | −1,588 | 1 | 4 | yes |
| 6,701,143 | 3 | 6 | 17,357 | 4 | 4 | yes |
| 6,828,739 | 2 | 0 | 161 | 0 | — | no |
| 7,673,401 | 13 | 2 | 8,682 | 2 | 4 | yes |
| 8,038,451 | 6 | 4 | −2,001 | 1 | 4 | yes |
| 8,592,151 | 6 | 0 | −32,767 | 0 | — | no |
| 9,036,581 | 2 | 4 | 24,858 | 1 | 4 | yes |
| 9,238,069 | 2 | 5 | −11,933 | 2 | 4 | yes |
| 9,630,167 | 7 | 4 | 2,619 | 1 | 4 | yes |
| 9,679,853 | 3 | 0 | 4,536 | 0 | — | no |
| 9,979,243 | 2 | 1 | 16,888 | 4 | 4 | yes |
| 10,137,709 | 2 | 3 | −2,785 | 1 | 4 | yes |
| 10,549,603 | 11 | 6 | −437 | 4 | 4 | yes |
| 10,930,039 | 3 | 3 | −14,958 | 1 | 4 | yes |
| 11,024,903 | 5 | 5 | 8,745 | 2 | 4 | yes |
| 11,436,797 | 3 | 3 | −5,816 | 1 | 4 | yes |
| 11,473,939 | 11 | 0 | −55,468 | 0 | — | no |
| 11,951,591 | 11 | 5 | −5,612 | 2 | 4 | yes |
| 11,956,687 | 3 | 5 | 2,739 | 2 | 4 | yes |

**Outcome: predicted 4, observed 4 in 31 of 31 independent cases; 0 in 10 of 10 dependent cases.** The observed ratio rules out each listed alternative. In particular the Tamagawa factor \(c=3\) is needed, and in the same direction the formula states. Unlike 389a1, some integer lifts here are odd, for example \(H=-873\). That is expected: with one real component the individual \(M^+\) values can be half-integers, while every bin is still an integer.

## Task 3: second methods

| Check | Rows | Agreement |
|---|---:|---|
| \(w_r^2\), PARI division points vs pure-Python division points with own Miller Weil pairing | 1,230 (all rows: 25 + 1,164 on 389a1, 41 on 2045c1) | 1,230 / 1,230. Even \(w_r\) itself and \(g\) agree in every row. |
| Eligibility, PARI `ellgroup` vs own splitting of \(\psi_7\) | 1,230 | 1,230 / 1,230 |
| Dependence, Kummer translation vs group-generator discrete log | 1,230 | 1,230 / 1,230 |
| \(h_r\), own continued-fraction sum vs PARI `mseval` (every \(a\), exact rationals) | 72: all 25 for 389a1 to 5,668,027; all 41 for 2045c1; 6 extension rows (5,772,397; 6,074,923; 6,325,117; 100,001,651; and the dependent 6,657,533 and 99,725,291) | 72 / 72 in the integer \(H_r\) and in all seven bins |
| Kernel provenance: the extension was produced by `hsum.py`; the current kernel `hsum_general.py`, run with the plus-symmetry shortcut and with explicit \(\pm a\), recomputed 4 extension rows and 4 early rows (the latter with the algebraic table) | 8 | 8 / 8 identical |
| Post-hoc comparison with the project's published q=7 lifts | 25 | 25 / 25 identical in \(r,g,H_r,w_r\) |

The \(h_r\) check covers far more than the three values requested, but it is not complete on the extension. 1,158 extension rows rest on one implementation of \(h_r\), validated by exact agreement on the 72 rows above. PARI costs about 2.4 µs per unit of \(r\), so a row near \(3\cdot10^8\) would take about 12 minutes; the largest PARI-checked row is 100,001,651.

## Exactness of the modular-symbol tables

The \(h_r\) values rest on a table of plus Manin-symbol values. Each table was computed in floating point and then rounded to the half-integer lattice. These facts make the rounded tables exact.

- **389a1.** Two tables built in different ways are identical in all 390 entries. The first integrates periods directly along Fricke-transformed closed paths, with series tail below \(1.4\cdot10^{-19}\) and every value within \(2\cdot10^{-14}\) of an integer. The second is the joint \(a_p\)-eigenfunctional for \(p=2,3,7,11,13\) on the plus quotient, scaled by 60 closed-path integrals.
- **2045c1.** The eigenfunctional is computed on all 2460 symbols of \(\mathbf P^1(\mathbf Z/2045)=\mathbf P^1(\mathbf F_5)\times\mathbf P^1(\mathbf F_{409})\). Values are within \(8\cdot10^{-14}\) of half-integers before rounding. The scale fits 60 closed paths to \(3\cdot10^{-14}\). Fifty further closed paths \(\{\infty\to a/2N\}\), \(\{\infty\to a/3N\}\) agree to \(6\cdot10^{-14}\).
- **Exact relations.** On both rounded tables, integer arithmetic confirms every two-term, three-term and plus relation, and the Hecke relations for \(p=2,3,7,11,13\) and also for \(p=17,19,23,29\), which were not used in the construction.
- **Uniqueness.** The constraint matrix \(A\) satisfies \(\operatorname{rank}_{\mathbf F_p}(A^{\mathsf T}A)=n-1\) for \(p=2^{31}-1\). Hence the rational solution space is at most a line. The rounded integer table solves \(Ax=0\) exactly, so the table is the eigenfunctional up to one scalar. The scalar is pinned by the closed-path integrals to within about \(10^{-13}\), against a spacing of 1/2. The ranks are 389 of 390 for 389a1 (3,118 constraint rows) and 2,459 of 2,460 for 2045c1 (19,676 rows), with zero integer violations in both. [Logs](../verified_data/independent_w_test/exact_rank_2045.log)
- **Independent agreement.** The bins agree exactly with PARI's rational `mseval` sums on every row checked.

The floating-point steps therefore only locate the table; they are not proven error bounds. Its correctness rests on the exact relation and rank checks together with the exact agreement with PARI.

## What the implementations share

| Pair | Shared inputs | Not shared |
|---|---|---|
| \(h_r\): our continued-fraction sum vs PARI `mseval` | the minimal model; \(r,g\); the binomial weighting; PARI's \(a_n\) (our tables use `ellan` for the integrals); the identity-component period in the scale check | the Manin tables (ours from periods or the eigenfunctional; PARI's own space), the path decomposition, the plus-symmetry shortcut (PARI sums every \(a\) explicitly) |
| \(w_r\): PARI division points vs pure Python | the model, \(P,Q\), \(r\), the definition of \(u_R\), Frobenius as \(x\mapsto x^r\) | everything computational: division polynomials (`ellxn` vs own recurrence), factorization (`factormod` vs own Cantor–Zassenhaus), field arithmetic, square roots, group law, the Weil pairing (`ellweilpairing` vs own Miller loop), and \(g\) |
| Dependence: Kummer translation vs group discrete log | the model, \(P,Q\), \(r\); PARI for both | the method: `ellgroup` generators and enumeration, without division points or pairings |
| Eligibility: PARI `ellgroup` vs own splitting test | the model and \(r\) | all code |

The \(a_n\) coefficients and the curve model are the main common inputs of the two \(h\) implementations. A wrong \(a_n\) would corrupt our tables, but it could not make our sums agree with PARI's independent modular-symbol space on every bin.

## Scope and limits

- **Fixed prime.** Every statement is for \(q=7\) only, on finitely many \(r\): 389a1 up to 300,702,319 and 2045c1 up to 12,000,000. The census for 389a1 is complete through 300,702,319 for the eligibility criterion as implemented by PARI's `ellap`/`ellgroup`. The PARI-free test re-confirmed every listed prime, but it was not run on non-listed primes, so completeness of the list rests on PARI. As a density check, the interval \((5{,}668{,}027,\ 300{,}871{,}270]\) contains 15,905,496 primes. Chebotarev density \(1/(42\cdot336)\) predicts 1,127 eligible primes; we found 1,164, which is \(1.1\sigma\) above.
- **No proof.** This is numerical evidence for the identity and for the normalized formula on a second curve. It is not a proof for any \(q\), and it gives no information about \(\#\Sha(E/\mathbf Q)\) beyond what the project already established. The analytic order \(\#\Sha_{\rm an}=1\) of 2045c1 is the rounded real BSD quotient, not an algebraic theorem.
- **Formula.** The test confirms \(h\equiv-c_\infty\#\Sha_{\rm an}(c/T^2)w^2\) at one new curve with \(c_\infty=1\), \(c=3\), \(T=1\), \(\#\Sha_{\rm an}=1\). It does not exercise torsion or nontrivial Sha. The tested \(r\) lie outside the BKS hypothesis that excludes \(q\mid\#E(\mathbf F_r)\), as in the project's earlier tests.
- **Novelty.** The new data are the extension of the 389a1 sample above 5,668,027 and the 2045c1 rows. No priority is claimed. Agreement with the project's 25 published rows is reproduction, not new evidence.
- **Not done.** No ratio failed, so there is no failure to analyse. The \(w_r\) and \(h_r\) of 389a1 at other \(q\) were not recomputed.

## Replay

From `verified_data/independent_w_test/`, with `$GP` set to the PARI/GP 2.19.1 executable, the README lists the full command sequence. The core commands are:

~~~sh
python manin_numeric.py 0 1 1 -2 0 389 manin_389a1.json --gp $GP
python manin_algebraic.py 1 1 1 -10 12 manin_2045.json --gp $GP
python run_rows.py --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --table manin_389a1.json --scan 1 5668027 --chunk 500000 --out q7_389a1_part1.csv --workers 16 --gp $GP
python run_rows.py --curve 1 1 1 -10 12 --P 2 -4 --Q 3/4 13/8 --q 7 --table manin_2045.json --scan 1 4000000 --chunk 500000 --out q7_2045.csv --workers 4 --gp $GP
python wdiv_own.py q7_2045.csv --curve 1 1 1 -10 12 --P 2 -4 --Q 3/4 13/8 --q 7 --out wcheck_own_2045.csv
python check_h_pari.py q7_2045.csv --curve 1 1 1 -10 12 --q 7 --out hcheck_pari_2045.csv --gp $GP
python -B summarize.py
~~~

[Directory guide and all commands](../verified_data/independent_w_test/README.md) · [Summary counts](../verified_data/independent_w_test/summary.json) · [Invariants](../verified_data/independent_w_test/curve_invariants.log)
