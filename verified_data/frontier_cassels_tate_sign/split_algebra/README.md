# Two involutions in the 2834d1 divisor calculation

Reversing the two marked rows reduces the divisor norm to a scalar equation over a degree-20 field. It has five unknowns in that field, equivalently one unknown in a nonnormal quintic field of absolute degree 100. The associated **ordinary field norm** has absolute source and target degrees 200 and 40. This distinction matters for implementations of relative norm equations. A solution of either problem recovers the required scalar in the original descent. The computations below eliminate 90 whole families of possible solutions; a global divisor and its local invariant still have to be found.

## The signed edge algebra

Use the conventions and \(g^T_{ij}\) from the [degree-five matrix algebra](../divisor_descent/README.md). The first involution \(\iota\) exchanges the two roots of the second quintic, fixes the first-row roots and sends their second-row difference \(T\) to \(-T\). For row 5 as second argument it sends the quintic generator \(a\) to \(\sigma a\) and the quartic generator \(b\) to \(-(b^3+99b^2+10331b+16833)/10167\). The exact point orbit has size 20, and its abscissa has orbit size 10. [Tower arithmetic](involution.json)

Set \(A=X_j-X_i\) and \(W=P-X_i\). The divisor of \(g_{A,-T}(W)g_{A,T}(W+T)\) is zero. Its value at \(W=O\) is the invariant derivative of \(g_{A,T}\) at \(T\), since the normalized first factor has leading coefficient one there. Subtract the square of the secant line from the Weierstrass cubic, including the \(a_1xy+a_3y\) terms. The resulting monic cubic has the three abscissae \(x(A),x(T),x(A+T)\) as roots. Differentiating at \(x(T)\) gives the invariant derivative \(x(A)-x(T)\). At the first chord zero the invariant derivative instead equals \(x(T)-x(A)\). Applying this latter identity to the reversed edge gives
\[
 g^{-T}_{ij}(P)g^T_{ij}(P+T)=x(A)-x(T),\qquad
 g^T_{ij}(P)g^T_{ji}(P)=x(T)-x(A).
\]

Consequently the \(ij\) coefficient in the adjoint of an equivariant array is \(-\iota(a_{ji})\) off the diagonal and \(\iota(a_{ii})\) on it. Indeed put \(s_{ii}=1,\ s_{ij}=-1\) for \(i\ne j\). The two identities give
\(\iota(c_{ijk})s_{ik}=s_{ij}s_{jk}c_{kji}\) by cancellation, which proves anti-multiplicativity and the order-two property. In the matrix frame with reference \(r\), the adjoint is \(H^{-1}{}^t\!\iota(M)H\) with diagonal entries \(H_r=1,\ H_i=(x(A_{ri})-x(T))^{-1}\) for \(i\ne r\). At 10529 and 39439 GP verified the two chord products on all 20 ordered edges, all 125 anti-multiplication identities and the 25 matrix-unit comparisons. [Specializations](local.json)

A unitary involution alone cannot provide a rank-one element. Over \(k=\mathbf Q(i)\) take the cyclic algebra with maximal cyclic subfield \(k\mathbf Q(\zeta_{11})^+\), a generator \(v\) implementing its order-five automorphism, and \(v^5=(2+i)/(2-i)\). Complex conjugation on this subfield and \(v\mapsto v^{-1}\) define an anti-involution by the crossed-product relations. The Gaussian primes above 5 split in the quadratic field and are inert in the relative quintic. The parameter has valuation one at one of them. Local norms have valuations divisible by five, so the cyclic algebra is nonsplit and, being of prime degree, is a division algebra. [GP polynomial and valuation checks](counter.json)

## The two field reductions

In the cyclic norm calculation let \(M/B\) have degree five and generator \(\tau\), cycling points of the first row. Choose \(A=X_2-X_1\); the five edge differences are \(A_j=\tau^j A\). Let \(F(P)\) be the first orbit function, with zeros at \(-A_j\), pole of order five at \(O\), and coefficient \(-1\) at \(XY\). The stored reciprocal-chord convention gives \(u=1/F(T)\). Put \(x=x(T)\), \(\eta=2y(T)+a_1x+a_3\), \(\zeta=\eta^2\), and \(\kappa=1/(x(A)-x)\). For the reciprocal chords the product with the conjugate translated chord equals \(\kappa\). Equivalently,
\[
 F(T)F(-T)=\prod_j(x(A_j)-x),\qquad
 u\,\iota u=N_{M/B}\kappa .
\]
The zeros and leading coefficients prove the first identity as a function on \(E\). Exact substitution in the forward degree-240 archived scalar verifies its normalization, \(u\ne\pm\iota u\) and its quadratic product. [Original signed scalar](../cyclic_fields/2834-norm.json) · [Exact check](normExact.json)

The first-row reflection \(\nu\) exchanges \(X_1\) and \(X_2\), reverses their cycle, and fixes the second row. Its permutation on five points is even, so it respects the common discriminant quadratic in the forward normal closures. It commutes with \(\iota\) and satisfies \(\nu\tau\nu^{-1}=\tau^{-1}\). Its action on \(F(P)\) is \(-F(-P)\): the zero divisor reverses and the sign restores the coefficient at \(XY\). Hence \(\nu u=-\iota u\). Put \(\beta=\iota\nu\), \(u'=u\eta^5\), \(H=M^\beta,\ D=B^\beta,\ H_0=M^{\langle\iota,\nu\rangle},\ D_0=B^{\langle\iota,\nu\rangle}\). Now \(u'\in D\). For \(\lambda'\in H\), the five \(\tau\)-conjugates compute \(N_{H/D}\lambda'\) even though \(H/D\) is nonnormal.

The original equation \(N_{M/B}\lambda=u\) is equivalent to the ordinary norm equation \(N_{H/D}\lambda'=u'\). In one direction divide a solution in \(H\) by \(\eta\). In the other direction let \(m=\lambda\eta\), so \(N m=u'\). The element \(m\beta m\in H\) has norm \(u'^2\); thus \((m\beta m)^3/u'\) is the required \(H\)-element, since \(2\cdot3-5=1\).

Choose \(U(x),V(x)\) by writing \(F(T)=U(x)+V(x)\eta\). Then \(\iota\) fixes \(U,V\); \(\nu U=-U\) and \(\nu V=V\). Set \(\xi=\eta U(x)\), \(t=\xi^2\). We have \(\xi\in D\), \(\iota\xi=-\xi\), and \(D=D_0(\xi)\). Here \(\xi\ne0\); this follows from the exact test in forward order and from a good specialization in reverse order. The conjugate product of \(u'\) is \(N_{H/D}\kappa'\), where \(\kappa'=-\kappa\zeta=\zeta/(x-x(A))\in H_0\).

Write \(u'=u'_0+u'_1\xi\) over \(D_0\). Multiplying by the conjugate of \(F(T)\) gives
\[
 u'_0=-\frac{\zeta^3 V}{U^2-V^2\zeta},\qquad
 u'_1=\frac{\zeta^2}{U^2-V^2\zeta}.
\]
It suffices to find \(z\in H_0\) such that \(N_{H/D}(z+\xi)/u'\) belongs to \(D_0\). Conversely, a solution in \(H\) is \(h_0+h_1\xi\) with \(h_i\in H_0\). Its norm \(u'\) has nonzero imaginary part, so \(h_1\ne0\). Dividing by \(h_1\) gives the required \(z=h_0/h_1\). Thus this scalar condition is equivalent to the ordinary norm. A witness recovers a solution of the original equation by the formula
\[
 \boxed{\displaystyle
 \lambda=\frac{1}{u'\eta}
 \left(\kappa'\frac{z+\xi}{z-\xi}\right)^3 .}
\]
Indeed the norm of the fraction \((z+\xi)/(z-\xi)\) is \(u'/\iota u'\). Multiplication by \(\kappa'\) makes its norm \(u'^2\), and division after cubing gives \(u\).

The element \(X=x(A)\) generates \(H_0/D_0\). The five conjugate edge abscissae are distinct: an equality at a nonzero cyclic offset would give \(A_{j+k}=\pm A_j\) with the same sign at every cyclic translate; going around the odd cycle would force equality of two of the five distinct \(A_j\). Its monic polynomial is
\[
 P(X)=\prod_j(X-x(A_j))=-F(X,Y)F(X,-Y-a_1X-a_3).
\]
Write \(z=\sum_{i=0}^4 z_iX^i\). Compute \(e_j\) by \(\operatorname{Res}_X(P(X),s+z)=s^5+e_1s^4+e_2s^3+e_3s^2+e_4s+e_5\). Separating the two coefficients of \(1,\xi\) in the scalar condition gives exactly
\[
 \boxed{\quad e_5+e_3t+e_1t^2+\zeta V(x)(e_4+e_2t+t^2)=0.\quad}
\]
Every coefficient lies in \(D_0\). In particular \(t=\zeta(\zeta V(x)^2-P(x))\).

| First orbit | Second difference | \(M/B\), cyclic norm | \(H/D\), ordinary quintic norm | \(H_0/D_0\), single scalar equation |
|---|---|---:|---:|---:|
| Row 11 | Row 5 | 1200/240 | 600/120 | 300/60 |
| Row 5 | Row 11 | 400/80 | 200/40 | 100/20 |

Table entries are absolute degrees. In reverse order the row-11 ordered-pair field has degree 20 and stabilizer \(S_3\). It omits the sign quadratic, so its intersection with the normal row-5 \(F_{20}\) field is trivial: a common subfield lies in the intersection of the two normal closures, which is the sign quadratic. The cyclic row-5 orbit has quartic fixed field. This gives \(400/80\). Here the two involutions act on separate factors, giving the other degrees. The simultaneous fixed base is the compositum of the row-5 quadratic field with the unordered row-11 edge field of degree ten. Reversing the two Selmer arguments changes the sign of the Cassels–Tate pairing.

## Arithmetic tests of the scalar equation

At ten good split primes the GP replay checked the forward reflection identity, the polynomial \(P\), the new scalar equation, and recovery of the original archived norm. These are local witnesses: once the quintic splits into five copies, four components of \(z\) can be set to zero. At 10529 the recovered norm is 737, matching the exact archive. In the intermediate one-involution calculation all 24 elementary geometric candidates already failed at 10529. At 240631 the forward \(u/\iota u\) has residue 190252, whose \((p-1)/5\)-th power is 5317. This excludes every base-field \(z\) in that intermediate norm ratio. [Local phase tests](normLocal.json) · [Reflection and recovery](reflected.json)

For the reverse case put \(a=\zeta V,\ \epsilon=\xi/a\), so \(N(z/a+\epsilon)\) is proportional over \(D_0\) to \(\epsilon-1\). We tested 90 families \(z_i/a=C_i+rD_i\), allowing \(r\) anywhere in the degree-20 field \(D_0\). The offsets and directions use the symmetric coordinates of adjacent row-5 roots, their edge abscissa \(X\), \(d=x-X\), and the difference of the two root coordinates times the invariant ordinate of that edge. For a global \(r\) the following degree-five polynomial must vanish:
\[
 (\epsilon+1)\prod_i(C_i+rD_i+\epsilon)
 +(\epsilon-1)\prod_i(C_i+rD_i-\epsilon).
\]
After division by its leading coefficient this polynomial is defined over \(D_0\) (the unnormalized polynomial changes sign under \(\iota\)). At each witness the original leading coefficient is a unit and all its coefficients are integral; a global root would be integral there. All 90 families have a rootless good reduction. GP checked the gcd with \(r^p-r\) as well. Of the 90 first certificates, 87 occur at 10529 and three at 240631, all three with a constant offset and direction one. This rules out these families even with unrestricted parameters in \(D_0\). [Candidate definitions](plan.md) · [90 certificates](reverseSieve.json)

## The integral minimal-ideal lift

The row-11 chord algebra has dimension 25 over a degree-20 number field. We used its 25 rational coordinate directions: the five diagonal root powers and twenty off-diagonal ordered-pair powers. At \(p=10529\) take the inverse image of matrices whose columns lie on the line spanned by \((1,2,3,4,5)\) modulo \(p^k\). The roots are Hensel-lifted, and the image-line condition has twenty independent rows. PARI constructed the integral lattice of index \(p^{20k}\), applied LLL, and tested the first five reduced columns for each \(k=1,2,4,8\). All twenty global candidates have nonzero determinants modulo 39439. [Coefficients and determinants](lattice.json)

In a full integral order the absolute lattice rank is 500. At a degree-one split place, an element on a lifted image line has \(\mathfrak p^{4k}\mid\operatorname{nrd}(a)\); four columns can be cleared modulo \(\mathfrak p^k\) by elementary operations. This is sharp for \(\operatorname{diag}(1,p^k,p^k,p^k,p^k)\). A strict global bound \(\lvert N_{L/\mathbf Q}\operatorname{nrd}(a)\rvert<p^{4k}\) would certify singularity. The inverse-image lattice has index \(p^{20k}\); taking its 500th root and raising to the degree \(20\cdot5=100\) of the absolute reduced norm gives exactly \(p^{4k}\). Higher precision alone supplies no gain in these exponents. The algorithm of Ivanyos, Rónyai and Schicho uses a maximal order and archimedean matrix embeddings to find a global element. PARI's finite-field \(\mathrm{algsplit}\) addresses the residue algebra. Relative ordinary norm solvers can instead target \(H/D\): Magma documents its \(S\)-unit method and PARI documents \(\mathrm{rnfisnorm}\) for nonnormal as well as normal relative extensions. The equation over \(D_0\) has the additional free scalar described above. [Ivanyos–Rónyai–Schicho](https://arxiv.org/abs/1106.6191) · [PARI algebra routines](https://pari.math.u-bordeaux.fr/dochtml/html/Associative_and_central_simple_algebras.html) · [Magma norm equations](https://magma.maths.usyd.edu.au/magma/handbook/text/418) · [PARI relative norms](https://pari.math.u-bordeaux1.fr/dochtml/ref/Relative_extensions_of_number_fields_and__backslashZ_K_minusmodules.html)

Run `python -B probe.py MODE` here, replacing `MODE` by `involution`, `local`, `counter`, `lattice`, `normExact`, `normLocal`, `reflected`, or `reverseSieve`. Each independent GP subprocess has a 70-second timeout. The [preregistered questions](plan.md) give the search bounds.
