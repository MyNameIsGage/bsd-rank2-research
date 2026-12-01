# Order-four transfer of the forward 2834d1 pairing

For ordered Fisher rows 11 and 5, an ordinary field norm of degrees **300 over 60** suffices to evaluate a nonzero multiple of the marked pairing. The equation, with a degree-60 integral polynomial, its target and the relative quintic in ascending powers, is in [absolute.json](absolute.json). A global preimage and the final local sum are open.

## The signed multiple

Use the normal closure \(M\), the commuting five-cycles \(\tau,\sigma\), and \(K=M^{\langle\tau,\sigma\rangle}\), \(L=M^{\langle\tau\rangle}\) as in the [original construction](../cyclic_fields/README.md). Number the two sets of roots \(r_i,a_i\) so \(\tau r_i=r_{i+1}\) and \(\sigma a_i=a_{i+1}\). The permutation \(\alpha:(r_i,a_i)\mapsto(r_{3i},a_{2i})\) has order four. Both components are odd, hence act identically on the common quadratic field. The second is in the row-5 affine group. In particular \(\alpha\) fixes the chosen origins \(R_x,R_y\). Its powers act on the first cycle by \(b_j=1,3,4,2\) and on the second by \(d_j=1,2,4,3\), with \(0\le j<4\). For this choice \(e_j=b_j^{-1}\bmod5\) has least positive representatives \(d_j\).

Set \(T=\sigma R_y-R_y\), \(D=[R_x+T]-[R_x]\), and take the archived reciprocal chord \(g\) with \(\operatorname{div}g=\tau D-D\) and \(N_\tau g=c=1/F(T)\). Write \(D_j=\alpha^jD,\ g_j=\alpha^jg,\ c_j=\alpha^jc\). The product
\[
 h_j=\prod_{k=0}^{e_j-1}\tau^{kb_j}g_j
\]
has divisor \(\tau D_j-D_j\) by telescoping and norm \(c_j^{e_j}\). For \(D'=\sum_j b_jD_j\) and \(h=\prod_j h_j^{b_j}\), this gives
\[
 \operatorname{div}h=\tau D'-D',\qquad
 N_\tau h=c_* B^5,\qquad
 c_*=\prod_j c_j,\quad B=\prod_j c_j^{(b_je_j-1)/5}\in L .
\]
The class of \(D'\) is \(T'=\sum_j b_j(\sigma^{d_j}R_y-R_y)\in E(L)\). It has zero \(\sigma\)-norm. In \(H^1(\langle\sigma\rangle,E(L))\) each summand \(\sigma^{d_j}R_y-R_y\) equals \(d_jT\) modulo \((\sigma-1)E(L)\), since it telescopes as a sum of conjugates of \(T\). Thus the class of \(T'\) equals \((1+6+16+6)y=4y\) on restriction to \(K\).

Write \(A=M^{\langle\alpha\rangle}\), \(C=L^{\langle\alpha\rangle}\). The five embeddings of \(A/C\) restrict from the powers of \(\tau\). A solution \(N_{A/C}z=c_*\) gives \(N_\tau(zB)=N_\tau h\). Hilbert 90 over the first torsor's function field yields \(u\) with \(\tau u/u=h/(zB)\), making \(\Xi'=D'-\operatorname{div}u\) an \(L\)-divisor of class \(T'\). Its \(\sigma\)-norm over \(K\) is principal: the class of that norm vanishes, and a geometric function with this invariant principal divisor descends up to scalar by Hilbert 90. The cyclic algebra built from this function evaluates the ordered pair \((x,4y)\) over \(K\) in the [specified convention](../cyclic_fields/README.md). To recover the rational numerator, multiply its order-five local-invariant sum by \((4[K:\mathbf Q])^{-1}=3\bmod5\). Conversely the original scalar norm equation is solvable by the relative Brauer argument; for an original solution \(\lambda\), the product of its four \(\alpha\)-conjugates is in \(A\) and has \(A/C\)-norm \(c_*\). This proves existence without producing \(\lambda\) or \(z\).

## Exact input and controls

The degree-24 orbit generator is \(w=\sum r_i r_{i+1}^2\) and \(b\) is the quartic generator. GP interpolated the four first-orbit generators in the ordered splitting algebra and selected the quartic automorphism conjugating \(\sigma\) to \(\sigma^2\) with \(a_0\) fixed. It checked the common quadratic relation after every power. The element \(h_0=\sum_j\alpha^j(wb)\) has degree 12 by an exact rank computation and an irreducible relation. The quintic \(a_0\) gives \(C=\mathbf Q(h_0,a_0)\) of degree 60. The two generating fields have coprime degrees and both lie in \(C\), whose degree is already 60 by the group computation. Adjoining \(r_0\) gives \(A=C(r_0)\), since the five conjugates under \(\tau\) are distinct. The computation verified all 60 coefficients of \(c_*\) in the product basis and transported them to a single absolute power basis. [Tower representation](scalar.json) · [Absolute representation](absolute.json)

At each of \(p=240631,331031\), GP tested all 240 embeddings of the earlier scalar, found exactly 60 distinct fixed-field triples, and evaluated 80 chord products directly. At the first prime \(c_*\) failed the fifth-power test at 49 of the 60 places. At the second it failed at 47. This excludes a scalar preimage from \(C\) at once. PARI computed the maximal order of \(C\); the generic relative-norm initializer then reached the 70-second limit. [Control values](controls.json) · [Solver output](attempt.txt)

The simplification \(c_*=u(h_0)v(a_0)z^5\) in \(C^\times\) fails. At a totally split prime, choose two \(h_0\)-embeddings and two \(a_0\)-embeddings. In the four-term cross ratio \(c_{11}c_{22}/(c_{12}c_{21})\) the two subfield factors cancel, so the ratio would be a fifth power in \(\mathbf Q_p\). For 36 rectangles through a fixed corner at each test prime it is a unit with non-fifth residue. Also no \(s\in C\) gives \(N_{A/C}(r_0+s)=c_*\): the monic polynomial \(f(X)+c_*\) would have the root \(-s\), integral at every place where \(c_*\) is integral. GP found 20 and 24 rootless reductions, respectively, by the gcd with \(X^p-X\). The exact reduced rational norm has numerator \(7^{204}13^{180}19^{216}\); the non-small factor in its denominator is recorded as composite. These data describe the scalar and do not identify any nonzero local Brauer invariants. [Norm support and obstruction certificates](support.json)

Set the environment variable BSD_GP to a trusted GP executable or put GP on PATH. From this directory run the following commands. Each Python driver applies a separate 70- or 75-second timeout to each GP process.

~~~powershell
python -B run.py
python -B absolute.py
python -B control.py
python -B support.py
python -B reciprocity.py
python -B moved.py
python -B attempt.py
~~~

## Comparing the two argument orders

Let \(A_i,B_j\) be the five oriented edge differences in the two cycles. Normalize \(F_X,F_Y\) with coefficient \(-1\) at \(XY\), zeros \(-A_i,-B_j\), respectively, and pole \(5[O]\). Apply Weil reciprocity to \(f(P)=F_X(P)\), \(g(P)=F_Y(-P)\). At their finite zeros the product of tame symbols is \(\prod_jF_X(B_j)/\prod_iF_Y(A_i)\). The functions have disjoint finite zero sets here. At \(O\), in the parameter \(t=-X/Y\), the leading terms are \(t^{-5}\) and \(-t^{-5}\). The tame symbol there is \((-1)^{25}(-1)^{-5}=1\). Consequently
\[
  N_\sigma c_{xy}=\frac1{\prod_j F_X(B_j)}
              =\frac1{\prod_i F_Y(A_i)}=N_\tau c_{yx}
              \quad\text{in }K^\times .
\]
The GP certificate norms the original archived scalar down to \(K\), embeds the result into the row-11 splitting tower with the specified common quadratic embedding, and independently multiplies the reversed row-5 function on the five row-11 differences. The product with the embedded norm is exactly one. On 196794cd1 the corresponding independently interpolated row-8 and row-2 functions gave equal norm products for all 16 step pairs at each of three split primes. On 2834 the rational norms of the *reduced* forward target \(c_*\) and the reversed target \(c_0=c_{yx}/(v-u)^5\) obey \(N(c_*)/N(c_0)^6=58868992^{60}\). Both contain 740713 in their reduced denominators; the saved trial factoring leaves another composite cofactor. The reciprocity identity compares scalar descent data before choosing divisors and hence supplies an independent sign check in constructing the inputs. [Exact degree-48 coordinates and secondary controls](reciprocity.json)
