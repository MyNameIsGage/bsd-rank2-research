# The leading unit at good split primes

30 November 2026. We tested 20 primes with independent Kummer classes for **each** of the eight requested curve and coefficient-prime pairs. In the component-period convention of the earlier audit, the literal multiplier \(-2\#\Sha_{\rm an}\) succeeds in 120 of 160 cases. **All 40 failures are on the one-real-component curve \(53295337.\mathrm a1\).** Its multiplier is \(-9\) at both coefficient primes. The period- and Tamagawa-normalized prediction succeeds in 160 of 160 cases, and all 41 additional split primes with dependent classes give an exact zero residue. These are finite congruence tests. [All 201 comparisons](../verified_data/refined_mt/comparison.csv) · [Pinned audit](mt_converse_audit.md) · [Conjectural leading term](mazur_tate_converse.md)

## What was measured

Let \(\Omega_0>0\) be the real identity-component period of the minimal Néron differential, \(c_\infty=\#\pi_0(E(\mathbf R))\), and \(\Omega_{\rm full}=c_\infty\Omega_0\). The normalized newform has \(a_1=1\). We use
\[
 M(a/r)=\frac{\Re\,2\pi i\int_{i\infty}^{a/r} f(z)\,dz}{\Omega_0},\qquad
 B_j=\sum_{\log_g(a)\equiv j\bmod q}M(a/r),\qquad
 h_r=\sum_{j=0}^{q-1}B_j\binom{(-j\bmod q)}{2}\pmod q .
\]
The sum includes both signs of every unit. The top entry of the binomial coefficient is in \([0,q-1]\). This is the quadratic coefficient for \(Y=\sigma^{-1}-1\), with \(g\) mapping to \(\sigma\). All bins in the receipts are integers. For the one-component curve individual \(M\) may be half-integral, but each sign pair contributes \(2M\) to a single bin.

For each fixed \(E,q\) we scanned good primes \(r\) in increasing order with \(q^2\mid r-1\), required both invariant factors of \(E(\mathbf F_r)\) to be multiples of \(q\), and stopped at the twentieth nonzero \(w_r\). This tests identity Frobenius on \(E[q]\). Neither the trace condition alone nor splitting of multiplicative reduction defines this population. For each displayed ray generator \(g\), put \(\zeta=g^{(r-1)/q}\) and \(u_P=(\mathrm{Frob}_r-1)(\bar P/q)\). A symplectic basis of \(E[q]\) and reduced Tate pairings give the coordinates of \(u_P,u_Q\) and \(w_r=\log_\zeta e_q(u_P,u_Q)\). The archived determinant check applies even when \(q^3\mid\#E(\mathbf F_r)\). The scanners select on this arithmetic side alone. [Local computation](../verified_data/refined_mt/389/scan.gp) · [Original Kummer and height derivation](mazur_tate_converse.md)

| Curve and minimal \(a\)-invariants | Ordered free basis \(P,Q\) | \(\#\Sha_{\rm an}\) | \(c_\infty\) | \(\prod c_\ell\) | \(T=\#E(\mathbf Q)_{\rm tors}\) |
|---|---|---:|---:|---:|---:|
| \(389\mathrm a1\), \([0,1,1,-2,0]\) | \((0,0),(1,0)\) | 1 | 2 | 1 | 1 |
| \(194040.\mathrm{cu}1\), \([0,0,0,-456382227,-3752677112114]\) | \((255990,129052966),(618065/16,385385049/64)\) | 4 | 2 | 4 | 2 |
| \(53295337.\mathrm a1\), \([1,-1,0,94,9]\) | \((0,3),(8,31)\) | 9 | 1 | 1 | 1 |

Here \(\#\Sha_{\rm an}\) denotes the nearest integer to the real BSD quotient with the indicated Mordell–Weil basis. The benchmark provides intervals isolating the respective integers. This use of analytic inputs makes no assumption that the order of the full algebraic group is known. The prime-level isogeny classes are singletons and the semistable optimal Manin constant is one. The composite-level curve is Cremona 194040co6. PARI's table lookup gives Manin constant one there as well. It is within the range of Cremona's independent modular-symbol checks. Computing with \(f\) and \(\Omega_0\) already implements the division by \(c(\phi)\) required when starting with pullbacks of a Néron differential. [Nontrivial-Sha benchmark](nontrivial_sha_benchmark.md) · [Real intervals](../verified_data/nontrivial_sha/intervals/) · [Česnavičius](https://arxiv.org/abs/1703.02951) · [PARI, ellmaninconstant](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellmaninconstant)

## The finite comparison

The observed unit in the table is \(h_r/w_r^2\) in \(\mathbf F_q\). The last column counts matches to the literal \(-2\#\Sha_{\rm an}\) among the 20 nonzero cases in each row.

| Curve | \(q\) | Last \(r\) | All eligible | \(w_r=0\) | Observed unit | Literal matches |
|---|---:|---:|---:|---:|---:|---:|
| 389a1 | 5 | 1,188,601 | 35 | 15 | 3 | 20 |
| 389a1 | 7 | 5,668,027 | 25 | 5 | 5 | 20 |
| 389a1 | 11 | 38,476,307 | 20 | 0 | 9 | 20 |
| 389a1 | 13 | 118,980,733 | 25 | 5 | 11 | 20 |
| 194040.cu1 | 5 | 983,701 | 24 | 4 | 2 | 20 |
| 194040.cu1 | 7 | 6,906,257 | 24 | 4 | 6 | 20 |
| 53295337.a1 | 5 | 963,901 | 26 | 6 | 1 | 0 |
| 53295337.a1 | 7 | 4,859,821 | 22 | 2 | 5 | 0 |

For example, on \(53295337.\mathrm a1\) at \(q=5,r=41801,g=3\) the bins in positive-log order are \((369,369,-122,-494,-122)\). Their quadratic sum is \(4\bmod5\). Independently \(w_r=3\), so \(-18w_r^2=3\) and \(-9w_r^2=4\bmod5\). On \(194040.\mathrm{cu}1\) at \(q=5,r=27551,g=17\), the bins are \((20480,-14336,4096,4096,-14336)\), \(w_r=3\), and \(h_r=3=-8w_r^2\bmod5\). In each dataset the augmentation is exactly zero and the linear coefficient is zero modulo \(q\). A zero quadratic residue states nothing by itself about vanishing of the entire character value. [Sha-9 bin vectors](../verified_data/refined_mt/53295337/moments.json) · [Sha-4 bin vectors](../verified_data/refined_mt/194040/bins.json)

### Real components, finite components and torsion

Writing \(c=\prod_{\ell\mid N}c_\ell\), the signed singleton prediction in the audit's coordinates, for \(q\nmid cT\), specializes to
\[
 \boxed{\displaystyle h_r\equiv-c_\infty\,\#\Sha_{\rm an}\frac{c}{T^2}\,w_r^2\bmod q.}
\]
This empirical version substitutes the benchmark order into the conjecture. In the full-period convention divide both sides by \(c_\infty\). In the original half-full-period convention the sum over representatives modulo \(\{\pm1\}\) achieves the same conversion. At rank two the singleton regularization involving the level-one value contributes zero. The negative sign uses BKS Remark 2.7, equation (8). BKS Hypothesis 2.2(iii) excludes every tested \(r\), since \(q\mid\#E(\mathbf F_r)\). In addition, \(5,7\mid194040\). The good-\(q\) theorem applications in the 389a1 audit do not apply to that benchmark. [BKS, §2 and Remark 2.7](https://arxiv.org/pdf/2103.11535#page=9) · [Darmon, §§2.2–2.4](https://www.math.mcgill.ca/darmon/pub/Articles/Research/06.Euler-systems/paper.pdf#page=7)

Here is how the finite factors enter at \(w_r\ne0\). Write \(A=E(\mathbf Q)=A_0\oplus A_{\rm tors}\) with \(A_0\) the chosen free lattice, \(D=E(\mathbf F_r)\), and \(C\) the product of rational bad-fibre component groups. Let \(B=\ker(A\to D\times C)\), \(B'=B\cap A_0\), \(d=[A_0:B']\), and \(b=[B:B']\). Then \(J=\#\operatorname{coker}(A\to D\times C)=|D|cb/(Td)\). The torsion-weighted discriminant has denominator \(Tb\) on the two free lattices \(A_0,B'\). As \(q\nmid cT\), imposing the bad-component conditions changes the pure reduction lattice by a \(q\)-unit index. Independence of the two reductions gives \(B'\subset q A_0\), and \(B'/q\) meets the identity components at the bad places. The finite-field determinant calculation from the audit thus gives \((d/|D|)w_r^2\) on \(A_0,B'\), with \(d/|D|\) interpreted as a \(q\)-adic unit. Multiplication by \(J/(Tb)\) gives \((c/T^2)w_r^2\). This accounts for the arithmetic side of the proposed equality; identifying it with the analytic bins at general split primes is the outstanding comparison. [Darmon, §1.1](https://www.math.mcgill.ca/darmon/pub/Articles/Research/06.Euler-systems/paper.pdf) · [Earlier determinant calculation](mazur_tate_converse.md)

For the three requested curves \(c/T^2=1\). In particular \(c_3=c_7=2\) on \(194040.\mathrm{cu}1\), and the square of its rational torsion order is 4. These three curves alone cannot establish an extra multiplier coming from finite bad reduction. They do distinguish the real component correction at both tested \(q\)'s on the Sha-9 curve.

**A control that separates the finite factor.** We used the degree-two neighbor \(F:y^2=x^3-28524027x-58634984954\) of \(194040.\mathrm{cu}1\). It has the same normalized newform and two real components, but the Tamagawa factors at \(2,3,5,7,11\) are \(2,4,2,4,2\), and its rational torsion has order 4. Thus \(c/T^2=128/16=8\). The transferred real BSD quotient lies within \(2.5\cdot10^{-63}\) of one. At **all 20 nonzero \(q=5\) cases**, the measured unit on \(F\) is \(4\bmod5\). The full expression gives \(-2\cdot1\cdot8=-16\equiv4\); the bare expression gives \(-2\equiv3\). At \(q=7\) both expressions give 5, as observed 20 times. Eight additional zero controls give zero. This distinguishes the combined finite Tamagawa/torsion factor from the bare formula in this class. The comparison supplies no evidence for a further factor varying with \(r\) in the samples. [Target model, bases, local data and bins](../verified_data/refined_mt/isogeny_control/control.json)

For the quotient isogeny \(\phi:E\to F\), the explicit map and minimal change of variables give \(\phi^*\omega_F=2\omega_E\); its rational kernel is generated by \((-12334,0)\), outside the identity component. The induced map of real identity circles has degree one, so \(\Omega_{0,F}=2\Omega_{0,E}\). Rational halves \(H_i\) of \(\phi(P_i)\) map back to the two source basis classes modulo torsion under the dual. Injectivity of the dual on the free lattices makes \(H_1,H_2\) a target basis. By functoriality of the canonical height, \(\mathrm{Reg}_F=\mathrm{Reg}_E/4\). These exact ratios and the two finite BSD factors give \(\#\Sha_{{\rm an},F}\) from the source real quotient divided by four. The target analytic bins share the source bins and are exactly half as large. Fresh target-side Kummer computations give \(2w_F=w_E\bmod q\) on all 48 rows. This control changes the arithmetic while keeping the modular form fixed. [Isogeny and basis verification](../verified_data/refined_mt/isogeny_control/curve.gp) · [Control replay](../verified_data/refined_mt/isogeny_control/check.py)

## Can the tame moment average to the real derivative?

For 389a1, the target \(L''(E,1)/(\Omega_{\rm full}\mathrm{Reg}_\infty)\) is within \(2\cdot10^{-84}\) of **2**. With \(\Omega^+=\Omega_0\) it is within \(4\cdot10^{-84}\) of **4**. The factor \(2!\) matters here. The certified input is the second Taylor coefficient \(L''/2=0.7593165002884267702\ldots\) with \(\Omega_{\rm full}=4.9804251217101101506\ldots\) and \(\mathrm{Reg}_\infty=0.1524601779431437516\ldots\). [Real input intervals](../verified_data/refined_mt/averages/archimedean-389.json)

Set \(m=r-1\), \(j=[-\log_g a]_{0,\ldots,m-1}\), and take the integer lift \(\widetilde h_m=\sum_a M(a/r)\binom j2\). Let \(H_m=\widetilde h_m/2\) convert to the full real period on 389a1. We averaged \(H_m/(m^2 s(w_r^2))\) over the nonzero cases with \(r\le X\), where \(s\) is an explicit lift of the tame discriminant. Dividing by \(m^2\) gives real logarithms of scale one. The following are the final means of 20 terms per row. The first two columns use the displayed primitive root with the least positive and centered denominator representatives; the last uses the inverse root with the least positive representative.

| \(q\) | \(X\) | Least positive | Centered | Inverse root |
|---:|---:|---:|---:|---:|
| 5 | 1,188,601 | −13.08456 | −5.63304 | 12.23415 |
| 7 | 5,668,027 | 5.61626 | 12.62364 | −4.10873 |
| 11 | 38,476,307 | −6.70954 | 1.25569 | 6.54560 |
| 13 | 118,980,733 | 59.43028 | 32.94651 | −52.79361 |

The data file gives earlier cutoffs, alternative sections and the averages of \(H_m/(m^2\mathrm{Reg}_\infty)\) over *all* eligible primes. For example, on the \(q=7\) all-eligible sample the latter mean is \(266.11959\) after 5 primes, \(113.32165\) after 10 and \(-32.75667\) after 25. The samples supply no stable numerical proportionality. They do not decide convergence for any particular fixed section. [Exact rational prefix means](../verified_data/refined_mt/averages/prefixes.json) · [Definitions and additional tables](../verified_data/refined_mt/averages/README.md)

**Exact obstruction.** In \(\mathbf Z[C_m]\) with \(X=\sigma^{-1}\), two polynomial representatives differing by \(b(X-1)(X^m-1)\) are identical elements. Their coefficients of \((X-1)^2\) differ by \(bm\), while the augmentation and linear coefficients agree exactly. Accordingly \(I^2/I^3\simeq\mathbf Z/m\mathbf Z\). Even after fixing the generator and lower coefficients, a choice \(b=2m\) in the component-period representative shifts \(H_m/m^2\) by one. Taking \(b=2m\,s(w_r^2)\) shifts each term in the displayed tame-regulator-normalized average by one. This rules out an intrinsic real average *of this coefficient alone*. A prescribed section can define a new analytic statistic, and its limiting behavior would need a separate theorem.

**What the lift computes.** In an even cyclic quotient of order \(d\), write \(B_j'\) for the bins indexed by \(g^{-j}\), \(W_j=\binom j2\), and \(\chi_k(g^{-1})=e^{2\pi i k/d}\). Fourier inversion gives
\[
 \sum_j W_j B_j'=\frac{1}{d\,\Omega_0}
 \sum_{k=1}^{d-1}\left(\sum_j W_j e^{-2\pi i k j/d}\right)
 \tau(\chi_k)L(E,\overline{\chi_k},1).
\]
The trivial term vanishes by \((a_r-2)L(E,1)=0\); in the full ray group odd characters give zero. This is an identity for central **twist values**. A separately evaluated twist at \(r=13001\) agrees with the bin transform within \(8.35\cdot10^{-22}\), a numerical check. For the untwisted derivative, the Mellin transform with root number \(+1\) and a double central zero gives
\[
 \frac{L''(E,1)}2=\frac{2\pi}{\sqrt N}\int_1^\infty
     f(it/\sqrt N)(\log t)^2\,dt .
\]
Converting the first formula into the second would require a limit theorem for the specified prime selection, weights and section. The finite Fourier inversion provides no such interchange or limiting measure. [Derivation and numerical twist check](../verified_data/refined_mt/averages/README.md) · [Mazur–Rubin, modular symbols and twisted values](https://arxiv.org/abs/1910.12798)

## Verification and replay

The analytic programs never use a predicted value to choose a symbol, orientation, Fourier coefficient or period. The arithmetic and analytic sides share the minimal model, \(q,r,g\), and mathematical period conventions. The arithmetic uses PARI/GP elliptic-curve operations throughout. Hence a repeated GP-dependent input does not count as an independent calculation of that input.

- **389a1.** This run reuses 390 certified integral Manin edges from the audit. The earlier largest normalized enclosure width was \(8.155\cdot10^{-6}\). Exact continued-fraction paths evaluate the projected bins and the raw integer lifts. At two small controls an all-unit forward-path implementation reproduces the integer results; the archived overlapping bin vectors are also compared. [Evaluator](../verified_data/refined_mt/389/lifts.py)
- **194040.cu1.** A composite-level cochain is reconstructed from periods of \(\Gamma_0(N)\) transitions. A mixed-radix Fourier evaluation isolates integral periods with a normalized error bound of 0.001. All 580,608 paired Manin edges satisfy the two- and three-term relations. Ray sums use this cochain with both signs accounted for. [Composite-level method, controls and commands](../verified_data/refined_mt/194040/README.md)
- **53295337.a1.** A prime-level Fricke identity gives every paired Manin edge from a single real Fourier grid. Two exact number-theoretic transforms and centered Chinese remaindering recover its quantized convolution. The error radius for every normalized paired edge is less than 0.07215, and the largest distance of any computed center from its integer was below 0.000084. After rounding, all path sums and residues have zero numerical error. The independent Fourier-at-the-cusp computation from the \(q=3\) audit agrees on all four complete **integer bin vectors**, a stronger control than agreement on their zero quadratic residues. The procedures share the curve, PARI prime traces, period normalization and integrality input. [Prime-level construction and error budget](../verified_data/refined_mt/53295337/README.md) · [Earlier direct verifier](../verified_data/ota_audit/benchmark_moments.py)

From the repository root, with Python 3.13.16, PARI/GP 2.19.1 and Clang 23.1.1, the following commands replay the arithmetic searches, the 389 and prime-level analytic computations, and the comparison. Use the composite-level replay linked above before the comparison if rebuilding that input. On the original Windows machine the GP and Clang paths are in the [environment guide](../REPRODUCE.md). The trace cache argument denotes an empty scratch directory.

~~~sh
python -B verified_data/refined_mt/389/scan.py --gp gp
python -B verified_data/refined_mt/389/scan.py --curve 53295337 --gp gp
python -B verified_data/refined_mt/389/lifts.py --workers 6
python -B verified_data/refined_mt/53295337/prime_traces.py CACHE --gp gp --workers 8
python -B verified_data/refined_mt/53295337/moments.py CACHE --workers 8
python -B verified_data/refined_mt/averages/averages.py
python -B verified_data/refined_mt/averages/real_389.py
gp -fq verified_data/refined_mt/averages/twist.gp
python -B verified_data/refined_mt/isogeny_control/check.py --gp gp
python -B verified_data/refined_mt/compare.py
~~~

**Scope and novelty.** These records extend the board's calculation at commit 4fa216f. They give counterexamples to a literal universal scalar in one fixed convention and positive finite tests of a normalized conjecture. They establish neither a universal leading-unit theorem nor the full order of any algebraic Tate–Shafarevich group. No literature priority is claimed.
