# A two-digit certificate for 389a1 at 16231

30 November 2026. Let \(E/\mathbf Q\) be \(y^2+y=x^3+x^2-2x\) and \(p=16231\). For the trivial cyclotomic branch and the full real Néron period, the computation gives

\[
[T^2]L_p(E,T)=9534p+O(p^2),\qquad T=(1+p)^{s-1}-1.
\]

The residue is \(154746354\bmod263445361\). The analytic calculation takes as inputs the curve's plus modular symbol, \(p\), and \(a_p\). The regulator enters only in the subsequent order bound. The residue proves \(\Sha(E/\mathbf Q)[p^\infty]=0\). Novelty of the computation and method remains unassessed. [Calculation receipt](../verified_data/prime16231/certificate_16231.json) · [Source and replay](../REPRODUCE.md)

## From the coefficient to the group

The minimal discriminant and conductor both equal 389. The rational group has rank two, basis \((0,0),(1,0)\), and trivial torsion. The only Tamagawa number is \(c_{389}=1\). Direct counting gives \(\#E(\mathbf F_p)=16104\) and \(a_p=128\), so reduction at \(p\) is good ordinary. The unit root \(\alpha\) of \(X^2-128X+p\) is \(179060520\bmod p^2\). Both \(\alpha\) and \(\epsilon=(1-\alpha^{-1})^2\) are units. [Curve data](https://www.lmfdb.org/EllipticCurve/Q/389/a/1) · [Exact inputs and local check](../verified_data/prime16231/curve_checks.gp)

Surjectivity can also be checked without the image table. Frobenius at 2 has polynomial \(X^2+2X+2\), whose discriminant \(-4\) is a nonsquare in \(\mathbf F_p\). Thus the residual representation is irreducible. Split multiplicative reduction of type \(I_1\) at 389 gives an inertia transvection by the Tate curve description, since \(v_{389}(\Delta)=1\) is prime to \(p\). Irreducibility gives a conjugate with another fixed line. In a basis of those two lines their powers supply the elementary upper and lower unipotent groups over the prime field. These generate \(\mathrm{SL}_2(\mathbf F_p)\), and the cyclotomic determinant is surjective. Stein–Wuthrich Proposition 7.2 upgrades this to full \(p\)-adic image since \(p\ge5\). [Stein–Wuthrich, §§6–7](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20)

Use the ordinary cyclotomic Selmer characteristic series \(f_E(T)\) of §6. Theorems 6.1 and 7.3 give \(\operatorname{ord}_T f_E\ge2\) and \(L_p=f_E d\), \(d\in\mathbf Z_p[[T]]\). Thus the constant and linear analytic terms vanish exactly. Any nonzero quadratic term gives \(\operatorname{ord}_T f_E=2\), finiteness of \(\Sha[p^\infty]\), and nondegeneracy of the cyclotomic height. With that equality the leading term of \(f_E\) has the valuation of \(\epsilon\,\operatorname{Reg}_\gamma\,\prod_\ell c_\ell\,\#\Sha[p^\infty]/\#E(\mathbf Q)[p^\infty]^2\). Here \(\operatorname{Reg}_\gamma=\operatorname{Reg}_p/\log_p(1+p)^2\). Remark 12.4 gives \(v_p(\operatorname{Reg}_p)=3\), independently reproduced in the review and checked at two input precisions in this run. It follows that

\[
0\le v_p(\#\Sha[p^\infty])\le v_p([T^2]L_p)-1=0 .
\]

Before the calculation the same argument already gave \(c_2\equiv0\bmod p\): either \(f_E\) has order greater than two, or its degree-two coefficient is divisible by \(p\). Skinner–Urban in Theorem 7.5 also applies here because 389 is a different multiplicative prime with ramified residual representation. Its equality of characteristic ideals is stronger than needed. Neither the complex nor the \(p\)-adic BSD leading-term conjecture is an input. [Theorems 6.1, 7.3, 7.5, 12.3 and Remark 12.4](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf) · [Arithmetic comparison](../verified_data/prime16231/curve_checks.log)

## Exact normalization and error bound

Write \(s(r)\) for PARI's plus modular symbol on the oriented path \(\infty\to r\), with the positive period of the real identity component. The full real period has two components, hence Stein–Wuthrich's \([r]^+=s(r)/2\). Let \(\ell(x)=\log_p(x/\omega(x))/\log_p(1+p)\), where \(\omega\) is the Teichmüller lift. Write \(F(y)=y(y-1)/2\). Equation (3.1) gives \(c_2=\int_{\mathbf Z_p^\times}F(\ell(x))\,d\mu\), with

\[
\mu(b+p^k\mathbf Z_p)=\tfrac12(\alpha^{-k}s(b/p^k)-\alpha^{-k-1}s(b/p^{k-1})).
\]

All 390 component-period Manin entries are integers, so every path value is integral. The measure takes values in \(\mathbf Z_p\). For \(k=3\), \(\ell(x)\bmod p^2\) is constant on each unit disc modulo \(p^3\). Replacing the integrand by that constant thus makes an error in \(p^2\mathbf Z_p\) after integration. This also follows from Proposition 3.5 with \(e_{2,2}=2\) and integral distributions. In particular, the precision is an absolute congruence, independent of floating-point estimates. [Measure and precision, §3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=6) · [PARI symbol convention](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

## Computing the depth-three sum through depth two

Choose an integer center \(b\) prime to \(p\) for a disc modulo \(p^2\). For children \(x=b+p^2t\), put \(y=\ell(b)\bmod p^2\). The logarithm gives \(\ell(x)=y+pt/b\bmod p^2\). Multiply out \(F\), use the measure distribution relation for the constant term, and use \(\sum_{t\bmod p}t=0\bmod p\) for the parent-symbol term in the correction. The entire disc contributes

\[
 F(y)\mu(b+p^2\mathbf Z_p)+
 \frac{p\alpha^{-3}}2\,\frac{y-\tfrac12}{b}\,S_b
 \pmod{p^2},\qquad
 S_b=\sum_{t=0}^{p-1}t\,s((b/p^2+t)/p)\pmod p .
\]

The first term needs \(\alpha\bmod p^2\) and the unshifted integer center's \(y\bmod p^2\). The second only needs residues modulo \(p\). Choosing the other center as \(-b\) gives identical contributions by evenness of the symbol, \(\ell(-b)=\ell(b)\), and \(S_{-b}=-S_b\bmod p\). The main run integrates the positive half and doubles **complete discs**, canceling the period factor \(1/2\). This pairs every unit disc. [Integer kernel](../verified_data/prime16231/quadrature.c) · [Log digit and partition checks](../verified_data/prime16231/quadrature.py)

The weighted sum \(S_b\) is a Hecke correspondence applied to a path. Write \(\gamma_t=\left(\begin{smallmatrix}1&t\\0&p\end{smallmatrix}\right)\) and \(\gamma_\infty=\operatorname{diag}(p,1)\). Decompose the path \(\infty\to b/p^2\) into oriented Farey edges \(gD_0\), \(D_0=\{\infty,0\}\) oriented from left to right, using consecutive continued-fraction convergents. Give \(g\) determinant one by negating the first column when necessary. Write \(g=h v\), \(h=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\in\Gamma_0(389)\), choosing \(v\) among the 390 representatives of the left cosets. They are \(v_z=\left(\begin{smallmatrix}0&-1\\1&z\end{smallmatrix}\right)\), \(0\le z<389\), and the identity. The projective bottom row of \(g\) specifies the representative.

Tabulate \(B_u=s(\gamma_u v D_0)\) for \(u\in\mathbf P^1(\mathbf F_p)\), \(U=\sum_{u\ne\infty}B_u\), \(W=\sum_{u\ne\infty}uB_u\), and \(H_x=\sum_{u\ne x,\infty} B_u/(u-x)\). The notation \(s\) on an oriented edge denotes the endpoint difference. The integral row identity \(\sum_u B_u=a_p s(vD_0)\) checks every row. To compute all \(H_x\), multiply two packed integer polynomials representing the finite-field row and the cyclic kernel \(K(j)=-1/j\), \(K(0)=0\), then fold the linear convolution modulo \(X^p-1\). Each ordinary unsigned coefficient is bounded by \(p(p-1)^2<2^{64}\), so 64-bit lanes have no carries between digits. [Table generator and exact convolution](../verified_data/prime16231/build_rows.py)

For \(t\) finite, \(\gamma_t h=h_t\gamma_u\) for a matrix \(h_t\in\Gamma_0(389)\), with \(u=(B+tD)/(A+tC)\) in projective coordinates. For a finite nonpole this follows by multiplying by \(\gamma_u^{-1}\), which gives integral entries, determinant one and bottom-left \(pC\). The finite pole maps to infinity, and \(t=\infty\) maps to \(D/C\) if \(C\ne0\). Consequently the weighted contribution of an edge is

\[
\begin{cases}
 (A W-B U)/D,& C=0,\\
 -(A/C)(U+B_\infty-B_x)-H_x/C^2,\quad x=D/C,& C\ne0,
\end{cases}\quad \text{in }\mathbf F_p.
\]

Indeed, in the second case the inverse weight for finite \(u\ne x\) is \(-A/C-1/(C^2(u-x))\), and the weight at \(u=\infty\) is \(-A/C\). The missing \(u=x\) corresponds to the excluded weight \(t=\infty\). Summing over the Farey edges therefore recovers the needed \(S_b\) from table lookups. There are no probabilistic identity tests in computing the residue. [Five direct target-branch checks](../verified_data/prime16231/quadrature_controls.log)

## Integer receipts

| Quantity | Value |
|---|---:|
| \(p^2\) | 263,445,361 |
| Unit discs modulo \(p^2\), before pairing | 263,429,130 |
| Unit discs integrated after pairing | 131,714,565 |
| Equivalent number of depth-three unit classes | 4,275,718,209,030 |
| Coarse contribution modulo \(p^2\) | 34,442,182 |
| First-moment correction divided by \(p\), modulo \(p\) | 7,412 |
| Total modulo \(p^2\) | 154,746,354 |
| \(c_2/p\bmod p\) | **9,534** |

The shallow calculation also gives \(([T^i]L_p\bmod p)_{i=0}^4=(0,0,0,0,12954)\). Hence the analytic Iwasawa invariants on this branch are \((\mu,\lambda)=(0,4)\). This auxiliary result has its own exact finite-sum receipt. It supplied a check while the second digit was being developed. The nonzero quadratic digit decides the primary group. [Shallow histogram and residues](../verified_data/prime16231/finite_layer.json)

A second implementation used all positive centers modulo \(p^2\), independently evaluated \(\ell\) by a Fermat quotient and integrated \(\ell\) and \(\ell^2\) separately. Their raw residues were \(0\) and \(92094694\) modulo \(p^2\). Thus the full-period coefficient is \((92094694-0)/4=154746354\bmod p^2\), with division in the residue ring. Both codes use one classical period calibration. A separate GP verifier reconstructed all 6,330,090 finite Hecke path values and all 6,330,090 Cauchy values from the elliptic curve and matched the shared cache. [Independent integration](../verified_data/prime16231/independent_moments.log) · [Full cache check](../verified_data/prime16231/cache_verify.log)

At \(p=5,11,23\) the accelerated formula gives \(24\bmod25,\ 42\bmod121,\ 511\bmod529\), respectively, agreeing with direct ungrouped depth-three sums. At 16231 the arithmetic factor \(\epsilon\operatorname{Reg}_\gamma\) has the same leading digit 9534. The analytic code computes the residue before making this comparison. The computation is private and awaits external review. [Direct control program](../verified_data/prime16231/quadrature_controls.gp) · [Review and commands](../REPRODUCE.md)
