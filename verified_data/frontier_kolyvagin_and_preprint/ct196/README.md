# Marked Cassels–Tate square on 196794cd1

For the ordered quotient classes \(\bar V_1,\bar V_2\) in the previous visibility calculation, write \(\langle\bar V_1,\bar V_2\rangle_{\rm CT}=t/5\) in \(\mathbf Q/\mathbf Z\). The ordinary Selmer complex gives **\(t^2=4\) in \(\mathbf F_5\)**, and hence \(t\in\{2,3\}\). The sign is undetermined. This computation uses the cyclotomic measure on E and the heights on the visibility partner F. The horizontal Kurihara ratio and the proposed exact-unit BSD formula do not enter the numerical quotient. We use the prior independent determinations of the marked classes, rational rank, and primary group. The chain of identifications below is submitted for cross-audit. [Visibility basis](../../frontier_calibration_and_iwasawa/visibility_rank1/README.md) · [Fixed-prime primary group and cyclotomic divisibility](../../frontier_calibration_and_iwasawa/rank1/README.md)

## The two coefficients of one characteristic element

Use \(X=\gamma-1\) with \(\chi_{\rm cyc}(\gamma)=6\). The minimal ordinary Selmer complex has a skew-Hermitian presentation \(M(X)\) of size three over \(\mathbf Z_5[[X]]\), with all entries in \((5,X)\). Its determinant generates the characteristic ideal. Mazur–Rubin Proposition 7.12 applies over \(\mathbf Q\). Both curves have residue-field order congruent to 4 modulo 5 at 5, and all bad-place Tamagawa numbers are prime to 5. Theorems 7.5 and 7.7, and Remark 7.9, identify the model, the characteristic ideal, and the classical height and Cassels pairings up to the choice of signs. [Mazur–Rubin, §§7–8](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=23)

The degree-one term of the minimal matrix in the direction 5 is the Bockstein operator followed by Poitou–Tate duality. To see which marked group it pairs, use the coefficient sequence \(0\to E[5]\to E[25]\xrightarrow{5}E[5]\to0\) with Kummer conditions. Its finite-module Cassels–Tate pairing on the residual Selmer group is the pullback of the classical pairing via the Kummer quotient. At the cochain level one lifts a degree-one cocycle \(v\), divides the differential by 5, and pairs against a second cocycle by the global duality trace; the local lifts are precisely the cochains in the Selmer mapping cone. This is the connecting morphism of this coefficient sequence composed with duality. In the minimal model at \(X=0\) its matrix is \(M(0)/5\bmod5\), up to sign, with values written in the numerator of \((1/5)\mathbf Z/\mathbf Z\). Equivalently the class \(v\) maps to the torsion cokernel via \(M(0)v/5\), and pulling its linking pairing back gives \(v^{\mathsf t}M(0)w/25\bmod\mathbf Z_5\), up to sign. This distinguishes a marked residual class from a freely chosen basis of the cokernel. [Morgan–Smith, Example 1.4 and Definition 3.2](https://arxiv.org/pdf/2103.08530#page=5) · [Mazur–Rubin, §4 and Theorem 7.7(iii)](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=24)

Choose the first lift of the adapted residual basis \(B=(\delta R,V_1,V_2)\) in the integral kernel of \(M(0)\), corresponding to the primitive rational class \(R\), and complete to a basis by Nakayama. The first row and column of \(M(0)\) vanish. Its remaining block is \(5a\bigl(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\bigr)\), where \(a=\pm t\bmod5\). The two elementary factors 5 follow from \(\Sha[5^\infty]=(\mathbf Z/5)^2\). Put \(H=M'(0)\bmod5\) in the same ordered basis and let \(h=H_{11}\). The two determinant computations are

\[
 [X]\det M /25 \equiv t^2 h,\qquad [X^3]\det M\equiv\det H\pmod5 .
\]

For the first expand along the integral kernel line, retaining the terms linear in \(X\). For the second reduce modulo 5 first. Every entry then has positive \(X\)-order. All lower residual determinant coefficients vanish. Kato's divisibility on E gives \(L_E(X)=u(X)\det M(X)\) integrally, by the already checked surjectivity, good ordinary and local-unit hypotheses. In fact \(u(0)\) is a unit, as follows either from the unit cubic digit or from the linear digit and the normalized height. The *same* \(u(0)\bmod5\) multiplies the two displayed terms. Hence, writing \(c_i=[X^i]L_E\),

\[
 t^2=\frac{c_1/25}{c_3}\,\frac{\det H}{h}\pmod5 .
\]

This also makes the answer invariant under reversal of the cyclotomic parameter and simultaneous inversion of the height convention. A scalar other than a sign in the height identification would matter, since it would be squared.

## Marked cyclotomic derivative and its normalization

The derivative giving \(H\) is the cyclotomic Bockstein of the reduced Selmer complex, namely the connecting map for \(\mathbf F_5[X]/(X^2)\to\mathbf F_5\) followed by the self-duality trace. In a minimal complex its value is the linear coefficient of the matrix reduced modulo 5. This first-order complex only uses \(E[5]\), its ordinary subline, and the residual unramified local complexes. The marked isomorphism \(\phi:F[5]\to E[5]\) therefore transports it, with the following local checks.

- At 5, the unique inertia line carrying mod-5 cyclotomic character is the ordinary subline; the quotient is unramified. Thus \(\phi\) matches the ordinary inclusions and their cochain maps. The quotient Frobenius eigenvalue is 2 modulo 5, giving zero invariants and identifying the ordinary residual condition with the Kummer one. The cyclotomic infinitesimal twist on both modules uses precisely the same character.
- At 2 and 13 both curves have multiplicative reduction. The valuations of the Tate parameters are respectively \(9,2\) for E and \(2,1\) for F. All are 5-units. Over the maximal unramified extension the inertia-fixed 5-torsion is precisely the reduction of the inertia-fixed 5-adic Tate module, by the Tate uniformization, also in the nonsplit case. This remains true at level 25. At 3 both fibers have starred additive type and at 29 both have type II. The additive identity component and the component groups of geometric orders at most four give zero inertia-fixed 5-torsion at both additive places. At remaining good primes inertia acts trivially. Consequently each unramified two-term complex, given by Frobenius minus identity on inertia invariants, commutes with both reductions used here. The cyclotomic twist is unramified outside 5. At the real place the 5-primary higher cohomology vanishes.
- The cup-product evaluation defining duality is induced by the Weil pairing. In the marked isomorphism it is multiplied by \(d=2\). Functoriality of the connecting map, cup product, and global trace gives \(H_E(\phi v,\phi w)=dH_F(v,w)\) in the same \(X\)-coordinate. This compares full *first-order* local complexes, which requires more than equality of abstract Selmer groups over \(\mathbf Q\). On F every residual class is represented by a rational point because its three independent transported classes already exhaust the three-dimensional group. It therefore suffices to compute heights of rational points on F. [Mazur–Rubin, formula (7.8)](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=25) · [Nekovář, Chapters 9–11](https://www.numdam.org/item/AST_2006__310__R1_0/) · [Local reductions and multiplier](../../frontier_calibration_and_iwasawa/visibility_rank1/receipt.txt)

For the unit-root splitting the height pairing of divisor classes is the Coleman–Gross height under the étale Abel–Jacobi map. Its diagonal on a rational point moved by a multiple \(n\) into the formal group and the good components is
\[
     -2\,\log_5(\sigma(nP)/d(nP))/(n^2\log_5 6).
\]
Here \(d(Q)^2\) is the denominator of \(x(Q)\), and \(\log_5 6\) converts the scalar character to the coefficient of \(X=\gamma-1\). Besser's comparison and the explicit sigma formula fix the factor of two. Signs from the Artin convention cancel from the ratio above. [Besser, Theorem 1.1](https://arxiv.org/pdf/math/0209006#page=1) · [Balakrishnan–Besser, Corollaries 4.2–4.3](https://arxiv.org/pdf/1201.6016#page=9) · [PARI height and regulator definitions](https://pari.math.u-bordeaux.fr/dochtml/ref/Elliptic_curves.html#ellpadicheight)

GP's unit-root matrix at precisions 8 and 12 is identical modulo 125. In the \((P_1,P_2,P_3)\) basis it is
\[
 \begin{pmatrix}5&102&4\\102&0&61\\4&61&57\end{pmatrix},
 \qquad\det\equiv18\pmod{125}.
\]
The change to \(B\) has columns \((2,1,1),(1,0,0),(0,1,0)\), and determinant 1. Multiplying the transported form by \(d=2\) gives
\[
 H=\begin{pmatrix}1&2&0\\2&0&4\\0&4&0\end{pmatrix},\qquad
 \det H=4,\quad h=1\pmod5.
\]
The independently evaluated rational height on E also gives 1. As a second implementation, use \(n=\#E(\mathbf F_5)\operatorname{lcm}(c_\ell)\) for each curve and \(\sigma(t)=t+(a_1/2)t^2+O(t^3)\), whose further coefficients are integral for the ordinary sigma function. This expansion follows from the oddness of sigma in the formal logarithm \(t+(a_1/2)t^2+\cdots\). With \(5\mid t(nP)\), the first two terms suffice for the logarithm modulo 25 after removing the equal valuations of \(t\) and \(d\). Polarization recovers all six entries on F with no call to a PARI height function. The 37a1 control also recovers all five published digits of Mazur–Stein–Tate's \(h_5((0,0))\) after dividing PARI's diagonal by \(-2\cdot5\). [GP receipt](heights.txt) · [Mazur–Stein–Tate, §2.6–2.8 and §4.1](https://www.wstein.org/papers/pheight/pheight.pdf#page=9)

A separate control using the printed matrix in Mazur–Rubin Example 9.1.3 on 1058C1 did not reproduce its off-diagonal entry in the printed basis. With that example's \(\gamma-\gamma^{-1}\) variable, changing to \(X\) multiplies the linear coefficient by two and cannot explain the zero off-diagonal residue versus the computed nonzero residue. We use the divisor-class comparison and the independent sigma computation above for the normalization. The 1058 discrepancy remains unresolved.

## Cyclotomic arithmetic and replay

New binomial moments of the certified ordinary measure on E give the following coefficients. For \(k<5\), \(\binom{j}{k}\) is a polynomial over \(\mathbf Z_5\): logs known modulo \(5^a\) suffice modulo \(5^a\).

| Modulus | \(c_0\) | \(c_1\) | \(c_2\) | \(c_3\) | \(c_4\) |
|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 0 | 0 | 1 | 3 |
| 25 | 0 | 0 | 0 | 16 | 23 |
| 125 | 0 | 25 | 100 | 91 | 23 |

Consequently \((c_1/25)/c_3=1\) modulo 5, so the quotient in the determinant formula is **4**. Independently, two million fresh PARI Fourier coefficients and a fresh Fricke sum reproduced all 312 paired cusp symbols through denominator 625 with maximum absolute difference \(6.3\cdot10^{-13}\). The independent Fourier calculation uses floating point. The rigorous interval certification remains that of the preceding calculation. [Recovered coefficients](coefficients.json) · [Independent Fourier check](independent_fourier.json) · [Interval-certified inputs and method](../../frontier_calibration_and_iwasawa/rank1/README.md)

Run `replay.py` and `independent_fourier.py` with Python; each accepts an optional first argument giving the GP binary. The second script requires NumPy. The GP subprocess deadlines are 70 and 65 seconds. No external code or data was installed for these checks.
