# Finite real averages of tame quadratic lifts

30 November 2026. For \(389\mathrm a1:y^2+y=x^3+x^2-2x\), a choice of integer logarithms produces a computable real statistic. Replacing the chosen generator by its inverse changes its sign in all four final samples below. The residue in the quadratic augmentation quotient is identical for these two generators. No limiting assertion follows for either fixed choice.

## Population and weights

For each \(q=5,7,11,13\), use all consecutive good primes \(r\) with \(q^2\mid r-1\) and \(E[q]\subset E(\mathbf F_r)\), ending at the twentieth nonzero local determinant \(w_r\). The cutoff therefore depends on the curve and \(q\). The all-prime columns include \(w_r=0\). The JSON also gives prefixes of the \(w_r\ne0\) sample. In this note a *split* prime always means a good prime whose Frobenius on \(E[q]\) is the identity.

Let \(g\) be the least positive primitive root modulo \(r\), \(m=r-1\) and \(j_m(a)\) the least nonnegative residue of \(-\log_g(a)\) modulo \(m\). For the Néron differential \(dx/(2y+1)\), let \(M(a/r)\) be the real part of the integral of \(2\pi i f(z)dz\) from \(\infty\) to \(a/r\), divided by the positive period of the real identity component. Set

\[
 H_m(r,g)=\tfrac12\sum_{a=1}^{r-1} M(a/r)\binom{j_m(a)}2,\qquad
 A_q(X,g)=\frac{1}{n_X}\sum_{r\le X}\frac{H_m(r,g)}{m^2\,\mathrm{Reg}_\infty(E)} .
\]

Here \(n_X\) counts eligible primes through \(X\). The factor \(1/2\) converts the component-period symbols to the full real Néron convention for this two-component curve. The factor \(m^{-2}\) scales logarithms of size \(m\) to size one. It defines this candidate statistic. The regulator uses the Néron–Tate pairing on the saturated basis \(P=(0,0), Q=(1,0)\) with \(\langle P,P\rangle=\hat h(P)\) in the archived PARI height normalization. [Per-prime sources](../389/) · [Certified real quantities](archimedean-389.json)

| \(q\) | \(n_X\) | \(X\) | \(A_q(X,g)\) | \(A_q(X,g^{-1})\) |
|---:|---:|---:|---:|---:|
| 5 | 5 | 325901 | −113.23948 | 133.70772 |
| 5 | 10 | 635051 | −99.59043 | 98.49268 |
| 5 | 35 | 1188601 | −53.27967 | 53.21139 |
| 7 | 5 | 1787717 | 266.11959 | −253.35994 |
| 7 | 10 | 2413153 | 113.32165 | −106.73564 |
| 7 | 25 | 5668027 | −32.75667 | 45.03415 |
| 11 | 5 | 9603287 | 146.84497 | −126.99699 |
| 11 | 10 | 13778029 | 241.70971 | −208.07984 |
| 11 | 20 | 38476307 | −349.63577 | 338.41274 |
| 13 | 5 | 16058381 | 225.99026 | −303.32826 |
| 13 | 10 | 54536639 | 440.59615 | −559.17309 |
| 13 | 25 | 118980733 | 709.46151 | −722.25659 |

Reducing the exponents before forming the integer quadratic weights gives another lift. At the final \(q=5\) cutoff, the full-period, unscaled arithmetic means for least nonnegative exponents modulo 5, centered exponents modulo 5, and the inverse generator with nonnegative exponents modulo 5 are \(-29753/35,-7078/35,9547/35\). All use the same 35 primes. The receipt also gives the lifts for the even quotient of order \((r-1)/2\), for the squared generator in the order-\(q\) quotient, and before regulator or ray-order scaling. Every reported rational mean is exact. Regulator-normalized endpoints are rounded outwards to 12 decimal places. [All prefix values](prefixes.json)

### Normalization by the tame determinant

On the \(w_r\ne0\) sample, define
\[
 D_q(X;g,s)=\frac1{n'_X}\sum_{\substack{r\le X\\ w_r\ne0}}
 \frac{H_m(r,g)}{m^2\,s(w_r^2\bmod q)}.
\]
Here \(n'_X\) counts the included primes. For a nonzero residue \(x\), take its least positive lift \(s_0(x)\), its representative \(s_c(x)\) centered at zero, or \(s_+(x)=s_0(x)+q\). These are lifts of the positive square \(w_r^2\); the sign in the predicted tame regulator \(-w_r^2\) would negate each column. This statistic uses the tame determinant and the scale \(m^2\), independently of \(\mathrm{Reg}_\infty\).

| \(q\) | \(n'_X\) | \(X\) | \(D_q(g,s_0)\) | \(D_q(g,s_c)\) | \(D_q(g,s_+)\) | \(D_q(g^{-1},s_0)\) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 20 | 1188601 | −13.08456 | −5.63304 | −2.59473 | 12.23415 |
| 7 | 20 | 5668027 | 5.61626 | 12.62364 | −0.34177 | −4.10873 |
| 11 | 20 | 38476307 | −6.70954 | 1.25569 | −3.10890 | 6.54560 |
| 13 | 20 | 118980733 | 59.43028 | 32.94651 | 6.91777 | −52.79361 |

The q-local congruence for the *unscaled* full-period coefficient gives \(H_m/(-w_r^2)=1\) in \(\mathbf F_q\) at each such row. Dividing by \(m^2\) is only a real-valued scaling because \(q\mid m\). There is no unital ring homomorphism from \(\mathbf F_q\) to \(\mathbf R\), so this finite-field ratio gives no canonical real division by the tame regulator. Prefixes with \(n'_X=1,5,10,20\) and all six numerator/denominator lift combinations are recorded as exact rational numbers. [Per-cutoff tame normalizations](prefixes.json)

## What survives an integer lift

In \(\mathbf F_q[C_d]\), \(d=(r-1)_q\ge q^2\), put \(Y=\sigma^{-1}-1\), where \(\sigma\) is the image of \(g\). Then \(\mathbf F_q[C_d]=\mathbf F_q[Y]/(Y^d)\). The constant and linear coefficients vanish in every row. The quadratic term in \(I^2/I^3\) therefore changes by the coordinate factor \(u^{-2}\) under \(\sigma\mapsto \sigma^u\). In particular inversion preserves the quadratic coordinate. At all 105 rows the component-period moment is \(-2w_r^2\bmod q\). Six archived nonzero witness residues agree with the recomputed readout. These comparisons share the classical period and symbol.

Over the integers, write \(X=1+T\). In \(\mathbf Z[C_m]\), modulo \(T^3\), the defining relations are \(mT+\binom m2T^2=0\) and \(mT^2=0\). Consequently \(I^2/I^3\cong\mathbf Z/m\mathbf Z\), generated by \(T^2\). If a polynomial representative has linear coefficient \(t m\), subtract \(t(X^m-1)\) to annul the slope. This changes the quadratic coefficient by \(-t\binom m2\). Even with the slope fixed to zero, \(P(X)+b(X-1)(X^m-1)\) represents exactly the same group element and changes the integral quadratic coefficient by \(bm\), for *any* integer \(b\). This last ambiguity persists for every group element, regardless of rank or proof of the finite congruences.

One may choose \(b=m\) separately at each prime. This changes every \(m^{-2}\)-scaled coefficient by one, preserving the whole finite group-ring element and both lower coefficients. Thus even the existence of a limiting mean for one fixed section would require an explanation for its section and scaling before it could identify a canonical real BSD value. These algebraic shifts concern polynomial representatives. The table compares two simpler choices obtained directly by changing the logarithms of the actual symbols. [Rank-two tame coefficient and historical residues](../../../synthesis/ota_rubin_audit.md) · [Mazur–Tate](https://doi.org/10.1215/S0012-7094-87-05431-7)

## Character transform and the real derivative

Let \(d\mid r-1\) index an even cyclic quotient (as for the order-\(q\) quotient), \(t=g^{-1}\) its generator, and \(B_j=\sum_{a:\sigma_a=t^j}M(a/r)\). Put \(\zeta=\exp(2\pi i/d)\) and \(\chi_k(t)=\zeta^k\). Orthogonality gives for any weights \(b_j\)

\[
 \sum_j b_jB_j=\frac1d\sum_{k=0}^{d-1}
 \left(\sum_j b_j\zeta^{-kj}\right)\chi_k(\Theta_r),\qquad
 \chi_k(\Theta_r)=\frac{\tau(\chi_k)L(E,\overline{\chi_k},1)}{\Omega_0}
 \quad(k\ne0).
\]

Here \(\sigma_a(\zeta_r)=\zeta_r^a\), \(\tau(\chi)=\sum_a\chi(a)e^{2\pi ia/r}\), and \(\Omega_0\) is the component period. Indeed the \(n\)-th Fourier mode is multiplied by \(\overline{\chi_k}(n)\tau(\chi_k)\); evenness allows the plus projection. Every nontrivial character here is primitive of conductor \(r\). The trivial component is computed by the Hecke distribution relation at good \(r\), \((a_r-2)L(E,1)/\Omega_0=0\). On the full cyclic group odd characters contribute zero by pairing \(a\) with \(-a\). The inverse transform gives the weighted modular-symbol sum exactly when \(b_j=\binom j2\). The factor \(1/d\) belongs to this complex Fourier inversion. [Mazur–Rubin, Theorem 2.3 and Corollary 3.4](https://arxiv.org/abs/1910.12798)

For \(r=13001,\ g=3,\ q=5\), the positive-log bins are \((2,12,-28,12,2)\). For \(\chi(3)=\exp(2\pi i/5)\), their positive-log DFT equals \(19.2705098312484-14.0008449287474i\). A separate evaluation used \(B=2100000\) elliptic-curve coefficients, \(\beta=e^{-2\pi/(r\sqrt{389})}\), and \(U=\sum_{n\le B}a_n\chi(n)\beta^n/n\). Splitting the Mellin integral gives \(L(E,\bar\chi,1)=\bar U+\overline{\chi(N)\tau(\chi)^2/r}\,U+\mathrm{tail}\), for base root number \(+1\). The bound \(|a_n|\le2n\) gives \(|\mathrm{tail}|\le4\beta^{B+1}/(1-\beta)\). After multiplication by \(\tau(\chi)/\Omega_0\) the truncation bound evaluates to \(3.36\cdot10^{-16}\). The two numerical values differ by \(8.35\cdot10^{-22}\). This sign and orientation check shares the elliptic curve, PARI data and real period. The complex floating-point operations have no separate rounding certificate. [GP check](twist.gp) · [Observed output](twist.log)

By contrast the real second derivative has a direct weight-two Mellin formula. With \(\Lambda(s)=(\sqrt N/(2\pi))^s\Gamma(s)L(E,s)\), root number \(+1\), and the known double central zero,

\[
 \Lambda(s)=\int_1^\infty f(it/\sqrt N)(t^{s-1}+t^{1-s})\,dt,\qquad
 \frac{L''(E,1)}2=\frac{2\pi}{\sqrt N}\int_1^\infty f(it/\sqrt N)(\log t)^2\,dt .
\]

Exponential cusp decay permits differentiating this integral. In the chosen height convention the certified quantities are \(L''(E,1)/2=0.7593165002884267702\ldots,\ \Omega_{\rm full}=4.9804251217101101506\ldots,\ \mathrm{Reg}_\infty=0.1524601779431437516\ldots\). Their quotient \(L''(E,1)/(2\Omega_{\rm full}\mathrm{Reg}_\infty)\) lies in the recorded interval around one. The displayed DFT involves central *values* of ramified twists. To obtain the real leading term from it would require an additional limit identifying the weighted double sum over \(r,\chi\) with this Mellin integral, together with justified uniform error bounds for those weights and that prime selection. The standard modular-symbol distribution theorems cited by Mazur–Rubin give a different class of statistics. [Interval receipt](archimedean-389.json) · [Mazur–Rubin, §4](https://arxiv.org/abs/1910.12798)

## Period check for the one-component benchmark

For \(y^2+xy=x^3-x^2+94x+9\), the negative minimal discriminant \(-53295337\) gives one real component, so \(\Omega_{\rm full}=\Omega_0=1.2053311470355926289\ldots\). For \(389\mathrm a1\) the positive discriminant gives two components. In the original half-full-period convention a symbol over a single representative of \(\{\pm a\}\) equals \(2M(a/r)/c_\infty\). For an even projection it contributes exactly what the all-unit, full-period sum assigns to the pair. In particular the full-period and component-period predictions for \(53295337.\mathrm a1\) both give \(-9w_r^2\), under the arithmetic specialization with benchmark scalar 9, unit Tamagawa product and trivial torsion. The analytic interval around nine is evidence for that scalar; the residue comparison at \(q=3\) cannot distinguish it from another multiple of three. [Period replay](twist.log) · [Certified benchmark interval](../../nontrivial_sha/intervals/53295337.a1.json) · [Mazur–Tate symbol convention](https://arxiv.org/html/2412.17703v1#S2) · [PARI normalization](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

## Replay

From the blackboard root, run the following commands. The first two use Python's standard library. The last uses PARI/GP. Source SHA-256 digests in the prefix receipt are computed on the original JSONL bytes with CRLF replaced by LF, including the terminal newline.

~~~powershell
python -B verified_data/refined_mt/averages/averages.py
python -B verified_data/refined_mt/averages/real_389.py
gp -fq verified_data/refined_mt/averages/twist.gp
~~~

The second command is self-contained. It reproduces all eight interval endpoints in \(\texttt{archimedean-389.json}\). Its interval arithmetic and analytic quadrature come from the previous board's \(\texttt{certify_real.py}\), and its three coefficient-generation functions come from \(\texttt{benchmark_389a1.py}\). In the local baseline these files are under \(\texttt{campaigns/bsd_parallel_20261130_01/baseline/authoring/outputs}\). Their LF-normalized SHA-256 values respectively are \(\texttt{3c822e39ee4e15c4bb1e09fd86490bc8579fbfc174ceb14d8cd8eff0c8b60f33}\) and \(\texttt{4d7826478ca20ba37ea44185da69513336567ce9f4731d600c14ffc03ca7c4ca}\). Both the archived and the portable script were run on 30 November 2026 and produced identical endpoints. [Portable source](real_389.py)

For the analytic error bound let \(c=2\pi/\sqrt{389}\), \(g(u)=e^u f(ie^u/\sqrt{389})\). The code applies the half-line trapezoid to \(c u^2g(u)\) with step \(1/40\) through \(u=8\). On \(|\Im u|=1,\ x=\Re u\ge0,\ t=e^x\), the bound \(|g(u)|\le 2t e^{-bt}/(1-e^{-b})^2\) holds with \(b=c\cos1>0.15\). Evenness on \(x<0\) bounds the combined boundary integrals of \(|u^2g(u)|\) by \(8(1-e^{-b})^{-2}\int_0^\infty(t^2+1)e^{-bt}dt<10^6\). A contour shift and Poisson summation bound the mesh error by \(10^6/(e^{80\pi}-1)<10^{-102}\). The decreasing envelope beyond \(u=8\) gives a tail below \(10^{-370}\). At each retained node, terms with \(cne^u>310\) are omitted, beginning no later than \(n=1040\). Summing \(2ne^{-cne^u}\) from the cutoff and including all retained quadrature weights keeps the combined analytic error below \(10^{-99}\), the allowance in the script. Fixed-point intervals use 350 decimal places, Machin's formula, bisection and AGM for the full period, and 155 normalized doublings with a bounded remainder for each height.
