# Two-prime combinations and finite averages on 389a1

30 November 2026. Across 12 complete auxiliary-prime intervals, 132 primes passed the splitting condition. Exactly 107 had independent Kummer classes. All 107 ratios are \(-2\bmod q\), and the other 25 have \(w_r=h_r=0\). Among these 107, the canonical projected lift lies strictly between zero and \(q\) in absolute value once, at \(q=5,r=361351\), where \(H_r=2,w_r=3\). This prime occurs after the first witness. [Per-prime lifts](lifts.csv) · [Finite statistics and Bézout coefficients](statistics.json)

## Complete intervals

On \(E\colon y^2+y=x^3+x^2-2x\) we use \(P=(0,0),Q=(1,0)\), the real Néron identity-component period, paths from infinity and all unit numerators. With \(g\) the least primitive root at \(r\), \(B_j\) is the integral symbol sum for \(\log_g a=j\bmod q\). Set \(H_r=\sum_j\binom{(-j\bmod q)}2 B_j\) using representatives in \([0,q-1]\), and \(h_r=H_r\bmod q\). Both signs of each numerator give equal contributions, so these lifts are even integers. \(w_r\) uses the signed Kummer determinant of this ordered rational basis and \(\zeta=g^{(r-1)/q}\). [Original conventions](../../../synthesis/refined_mt_split_primes.md) · [Integer-lift conventions](../../uniformity_wall/lifts/README.md)

Each row exhausts the good primes \(r\le X\) with \(r=1\bmod 2q^2\) and \(E[q]\subset E(\mathbf F_r)\). The bounds for \(q\le13\) reproduce the archived searches through their twentieth independent pair. The remaining bounds were prescribed before evaluating their analytic digits. All 588,130 progression primes were examined afresh. Among pairs of distinct eligible primes with both \(w\)'s nonzero, the penultimate column counts those with \(0<\gcd(H_1,H_2)<q\). The last column gives the smallest positive \(|aH_1+bH_2|\) when \(1\le |a|,|b|\le q\). [Scan](through.gp) · [Torsion, Kummer columns and exact bins](split_bins.json)

| \(q\) | \(X\) | Eligible | Independent | \(\gcd_r H_r\) | Pairs in window / pairs | Smallest bounded combination |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1,188,601 | 35 | 20 | 2 | 173/190 | 2 |
| 7 | 5,668,027 | 25 | 20 | 2 | 158/190 | 4 |
| 11 | 38,476,307 | 20 | 20 | 2 | 169/190 | 2 |
| 13 | 118,980,733 | 25 | 20 | 2 | 162/190 | 44 |
| 17 | 200,000,000 | 8 | 8 | 2 | 27/28 | 332 |
| 19 | 200,000,000 | 3 | 3 | 2 | 3/3 | 5,218 |
| 23 | 200,000,000 | 2 | 2 | 2 | 1/1 | 54,558 |
| 29 | 2,000,000,000 | 5 | 5 | 2 | 10/10 | 7,028 |
| 31 | 2,000,000,000 | 4 | 4 | 2 | 4/6 | 26,756 |
| 37 | 2,000,000,000 | 1 | 1 | 2,394,128 | – | – |
| 41 | 2,000,000,000 | 2 | 2 | 2 | 1/1 | 517,990 |
| 43 | 2,000,000,000 | 2 | 2 | 2 | 1/1 | 33,458,870 |

## What a small integer combination proves

At \(q=5\) the lifts at 116201 and 171251 are 838 and 1212. Bézout gives \(-175\cdot838+121\cdot1212=2\). Each of the 11 intervals containing at least two independent primes has a pair generating \(2\mathbf Z\). In these finite examples this bypasses the size threshold on the individual summands. Requiring both coefficients to have magnitude at most \(q\) gives a combination in the window only at 5, 7 and 11.

For any nonempty finite collection of independent auxiliary primes, its integral linear combinations form \(G\mathbf Z\), \(G=\gcd_r H_r\). The condition \(q\nmid G\) is equivalent to the existence of a nonzero singleton \(h_r\) in that collection. A new ingredient would be an a priori bound or common-divisor theorem for some such collection at **each** sufficiently large \(q\). A single fixed set of conductors works for only finitely many \(q\), since \(q^2\mid r-1\). Section changes by multiples of \(q\) can change the integer gcd while preserving its divisibility by \(q\).

Put \(s_r=[w_r^2]_{0,\ldots,q-1}\) and \(D_r=H_r+2s_r\). In a nonempty set of independent primes, at least one target occurs exactly when \(q\mid\prod_r D_r\), and all are targets exactly when \(q\mid\gcd_r D_r\). Divisibility of one linear combination of defects can occur through cancellation. For example, in \(\mathbf F_5\), two squares equal to 1 and two digits 2 and 4 have zero total defect although neither digit equals 3.

## Averages and the witness indicator

Let \(A_q(X)\) count the eligible primes with \(w_r\ne0\), and \(C_q(X)\) count the exact targets. On each eligible prime \(w_r^{q-1}(1-(h_r+2w_r^2)^{q-1})\) in the residue field is zero or one. Sum its **integer** representatives to obtain \(C_q(X)\). At \(q=5\), \(C_q(1188601)=20\), so \(C_q(X)\bmod5=0\) despite many witnesses. At \(q=29\), all five independent primes through two billion are targets, yet \(\sum_r h_r=0\bmod29\) on that entire range. [Prefix checks](statistics.json)

Writing \(e_q(t)=\exp(2\pi i t/q)\), character orthogonality gives
\[
q C_q(X)=A_q(X)+\sum_{t=1}^{q-1}\;\sum_{\substack{r\le X\ {\rm eligible}\\w_r\ne0}} e_q(tD_r).
\]
The double sum is a real integer. A lower bound strictly greater than \(-A_q(X)\) at some \(X=X(q)\) for every sufficiently large \(q\) suffices. Chebotarev supplies the arithmetic population in the first term. An estimate for the second term involves the analytic symbol bins at those primes. The finite data give the maximum possible value \((q-1)A_q(X)\) in every interval. Uniform distribution of the analytic ratio among all residues would be a stronger and different assertion. [Chebotarev computation for the Kummer classes](../../../synthesis/mt_converse_audit.md)

## A genuine two-prime conductor

We also computed the projected group-ring element at \(rs\) with \(q=5\). Its \(5\times5\) integer matrix uses separate negative-log exponents and the component real period. In coordinates \(Y=\sigma_r^{-1}-1,\ Z=\sigma_s^{-1}-1\) the ring modulo 5 is \(\mathbf F_5[Y,Z]/(Y^5,Z^5)\). Setting \(Z=0\) multiplies the singleton at \(r\) by \(a_s-F_s-F_s^{-1}\), where \(F_s=(1+Y)^{\pm\log_{g_r}s}\). Both integral marginals in \(\mathbf Z[C_5]\) passed this check. Since \(a_s=2\bmod5\), the Euler factor has quadratic coefficient \(-(\log_{g_r}s)^2\) and zero constant and linear coefficients. The pure quartic on the \(r\)-axis is \(-(\log_{g_r}s)^2h_r\). If the log is a unit, this quartic recovers the singleton digit.

| \(r,s\) | Unit numerators | \(h_r,h_s\) | Initial homogeneous polynomial mod 5 |
|---|---:|---:|---|
| 116201, 13001 | 1,510,600,000 | 3, 0 | \(2Y^4+4Y^3Z+2Y^2Z^2\) |
| 577901, 13001 | 7,512,700,000 | 0, 0 | \(2Y^2Z^2\) |

In the first row the two Frobenius logs are 4 and 3. The pure quartics agree with the expected values 2 and 0. The second row uses the first two dependent primes in the \(q=5\) search. Its logs are 2 and 1. Both singletons have \(w=h=0\), and both pure quartics vanish. This provides a counterexample to deducing a singleton quadratic witness at either constituent prime from a nonzero mixed quartic. [Witness/control matrix](joint.json) · [Two-control matrix](joint_zero.json)

## Reproduction

The census used PARI/GP 2.19.1. The field group invariant factors prove full rational \(q\)-torsion. Python Miller evaluation independently recovers PARI's determinant, using the same rational points, torsion basis and root. The all-unit Manin sums use the integral level-389 edge table. In the four archived ranges a forward OpenCL computation reproduces every archived CPU bin. For the eight additional ranges a reversed-path OpenCL kernel recovers the exact three sums with reduced weights and their residues. Both share the integral edge table, Fricke/sign symmetries and period. The joint matrices use two separate all-unit paths, one evaluating each positive representative directly, the other evaluating its inverse with reversed Euclidean remainders. Inversion permutes units modulo signs. The count of both signs in each joint matrix is verified against \((r-1)(s-1)\). The matrices, auxiliary traces, margins, gcds and residues use integer arithmetic with zero approximation error. Literature priority for these finite examples has not been assessed. [Manin table](../../prime16231/manin_table.json)

From this folder the first three commands check the derived receipts using Python alone. The last three recompute the arithmetic and bins with Python 3.13.16 and OpenCL 1.2 on gfx1151. Set BSD_GP to the GP executable.

~~~powershell
python -B analyze.py
python -B joint.py
python -B joint.py --zero-control
python -B scan.py --gp $env:BSD_GP
python -B joint.py --integrate
python -B joint.py --zero-control --integrate
~~~
