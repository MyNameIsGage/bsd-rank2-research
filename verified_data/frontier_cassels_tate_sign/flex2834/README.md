# Flex hyperplanes on Fisher's first quintic for 2834d1

The 25 geometric flexes of the printed quintic constitute one Galois orbit. Their coordinate field \(A\), the point \(X\in C(A)\), and the hyperplane \(h_X\) cutting exactly \(5[X]\) are explicit. The coefficient of \(x_5\) in \(h_X\) is 1. We also obtained the rational quintic section through all flexes and its exact norm normalization. These constructions use Fisher's actual target quintic in Example 6.7. That example transports the point \(P_1=(-10,109)\) by a multiplier-three congruence. With the Fisher–Sadek differential its class is \(+2V_1\) for the chosen multiplier-two convention. Three split-prime marking checks fix that sign. [Differential and Jacobian](../models196/global-example67.txt) · [Signed marking](../models196/signed-example67.txt) · [Coordinates and linear form](universal.txt) · [Marking comparison](../pairing/README.md) · [Fisher, Example 6.7](https://arxiv.org/pdf/1110.3520) · [Fisher, covering map and its fibre over infinity](https://arxiv.org/pdf/1303.2550)

## Computing the flex field from the target equations

Set \(x_1=1\) and write \((a,b,c,d)=(x_2,x_3,x_4,x_5)\). The \(45\) pivot of the printed alternating matrix equals 1. Three Pfaffians define the curve on this chart. The first gives
\[
 b=a-(a-2d)(1+a)+(a-c-d)^2.
\]
Substitute it into the other two and eliminate \(c\). The resulting equation for \(d\) has degree five with constant leading coefficient 98. Its discriminant has a degree-ten factor of exponent one and a degree-five factor of exponent two, apart from the rational constant. The latter can arise when distinct branches have the same \(d\)-coordinate. The complete equation and both factors are in the transcript. [Chart equations](geometry.gp) · [Elimination](projection.txt)

For rational \(a=a_0\), work in the degree-five fibre algebra in \(d\). The two equations in \(c\) have a linear gcd there. Around the generic point of the fibre put \(a=a_0+t\). Successively cancel the coefficient of \(t^j\) in the two plane equations using their \(2\times2\) Jacobian in \(c,d\). This determines the jets of all five homogeneous coordinates. Let \(W\) be the determinant of the five rows of coefficients of \(1,t,\dots,t^4\). It vanishes exactly when some hyperplane has contact at least five at a regular point of this chart. To interpolate the flex eliminant we multiplied the fibre norm of \(W\) by the tenth power of the degree-ten factor of the projection discriminant. The determinant of the change of differentiation parameter in a four-jet has exponent \(0+1+2+3+4=10\). The interpolated polynomial was primitive of degree 25 and passed three further rational fibres. For the coordinates \(c,d\) we likewise interpolated the three sums \(N(W)\operatorname{Tr}(v/W)\) for \(v=1,c,d\), after the same rescaling. If only one \(W_i\) vanishes, each product in this sum except the cofactor of that branch vanishes. Dividing by the result for \(v=1\) selects the corresponding coordinate. [Wronskian interpolation](interpolate.txt) · [Cofactor and jet implementation](universal.gp)

The final identification is independent of the anticipated pole orders or the interpolation heuristic. The interpolated field polynomial \(f(a)\) is irreducible of degree 25. In \(\mathbf Q[a]/f\), GP verifies the recovered point in all five Pfaffians and the invertibility of the Jacobian in the two eliminated variables. The coordinate jets have ranks \(4,4,5\) through orders three, four, five. The unique line of coefficients annihilating the first four rows therefore annihilates the row of order four and has nonzero coefficient at order five. Its hyperplane section has degree five, so its divisor is exactly \(5[X]\). The elliptic normal quintic has precisely 25 distinct flexes in characteristic zero, as the fibre of its degree-25 covering map over \(O\). The 25 distinct \(a\)-conjugates therefore exhaust them. [Exact point, hyperplane and rank certificate](universal.txt)

## Rational division-fibre coordinates and translations

Let \(F=2834\mathrm c1\), \(S\in F\) with \([5]S=P_1\), and let \(u=x_F(S)\). GP obtains the irreducible degree-25 polynomial for \(u\) from the numerator of \(x_F([5]S)+10\). The two computed field embeddings give \(u\) as a polynomial in \(a\) and \(a\) as a polynomial in \(u\). To recover the ordinate, let \(m(u)=x_F([5]S)\) be the multiplication rational function and \(Y=2y+a_1x+a_3\). Pullback of \(dx/Y\) under \([5]\) gives \(Y(S)=5Y(P_1)/m'(u)\). On the resulting point, both the Weierstrass equation and \([5]S=P_1\) were verified exactly. The compositions of the embeddings are the identity, checked in one direction between equal-degree fields. [Maps in both directions and ordinate](identify.txt)

The geometric identification with the affine group law follows from the marking, not from an arbitrary bijection of 25 roots. Fisher's theta-group transport gives an affine equivariant isomorphism of the two flex sets, where the sets are the corresponding division torsors and the linear part has multiplier 3. Any equivariant set isomorphism between them is unique here. Indeed the irreducible division fibre makes the affine image on the partner transitive, so its order is divisible by 25. Its linear part has order dividing \(\#\mathrm{GL}_2(\mathbf F_5)=480\), divisible by only one power of five. Its translation kernel is consequently nonzero. It is an invariant subspace of the irreducible residual representation and so consists of all translations. A permutation commuting with all translations is itself a translation. Its vector would have to be fixed by the linear image, whose invariants vanish. This proves uniqueness and identifies the computed field isomorphism with the affine one. The oriented target Jacobian identification gives \(+2V_1\) for this example. Its sign fixes the comparison with the chosen \(\phi\). The unordered pair of translates used below is independent of the sign. [Global congruence and residual image](../pairing/README.md) · [Fisher, Theorem 6.3](https://arxiv.org/pdf/1110.3520)

For \(T_F\ne0\) in \(F[5]\) one now obtains \(X_\pm\) globally. Form \(S\pm T_F\), use the inverse polynomial \(a(x_F(S\pm T_F))\), and evaluate the point and hyperplane polynomials at those abscissas. The rational function \(h_{X_+}/h_X\) has divisor \(5([X_+]-[X])\) over the ordered-pair field. The class of the divisor in parentheses is the image of \(T_F\) under the geometric congruence. Because the same scaling rule was used for every \(h_X\), the product over all 25 choices of \(X\) for fixed \(T_F\) is identically 1. The translate permutes every numerator into a denominator. Thus taking that norm loses the direction required by the pairing.

## The rational norm of the flex forms

The homogeneous coordinate space in degree five has dimension 25 by Riemann–Roch and projective normality. Evaluation on seven degree-five fibres modulo 246641 singled out 25 independent monomials. A nonzero minor in the reduction proves their independence in characteristic zero. Evaluation of those sections at the universal flex over \(A\) has a one-dimensional kernel over \(\mathbf Q\). The resulting primitive integral combination \(Z\) has 25 terms. Each row of the receipt gives the exponents of \(x_2,x_3,x_4,x_5\), with the remaining degree supplied by \(x_1\). The 25 conjugates exhaust its divisor because \(5H\) has degree 25. [Coefficients of \(Z\)](quintic_section.txt)

The sections \(\operatorname{Norm}_{A/\mathbf Q}(h_X)\) and \(Z^5\) of \(25H\) have the same divisor \(5\sum_X[X]\). Their ratio is a rational constant on the geometrically integral projective curve. Exact norm evaluation at the two degree-five fibres \(a=0,1\) gives
\[
 \frac{\operatorname{Norm}(h_X)}{Z^5}
 =-\frac{236736367459211723401}
 {12344432915019549309195799921194889216978524396751426654004614060080353534306942976}.
\]
Its valuation at 7 is \(-1\), so the scalar is nontrivial in \(\mathbf Q^\times/\mathbf Q^{\times5}\) for these choices. Scaling an independently normalized form without tracking this constant changes the norm condition. [Exact norm, prime factors and both checks](norm.txt)

## Hyperplanes for a second descent

For each flex \(X\) and each \(T_F\) modulo sign, consider \(3[X]+[X_+]+[X_-]\). Its class equals \(5[X]\sim H\). Thus there is a unique hyperplane with exactly those multiplicities. Globally its coefficients are specified by the kernel of the three jets of orders zero, one, two at \(X\) and the evaluation rows at \(X_+,X_-\). The resulting projective hyperplane is defined over \(\mathbf Q(X,\{\pm T_F\})\). Normalize the last nonzero coefficient to 1. There are \(25\cdot12=300\) such hyperplanes \(L_{X,T_F}\), the second family in Creutz's descent construction. Divisors give the constant relation
\[
 L_{X,T_F}^{5}
 = k_{X,T_F}\,h_X^3 h_{X_+}h_{X_-}.
\]
If \(l_3\) denotes the coefficient of \(t^3\) in \(L_{X,T_F}(X(t))\) and \(h_5\) denotes the coefficient of \(t^5\) in \(h_X(X(t))\), the exact scalar in the first equality is
\[
 k_{X,T_F}=\frac{l_3^5}{h_5^3 h_{X_+}(X)h_{X_-}(X)}.
\]
All ingredients on the right are given by the characteristic-zero field and translation formulas above. [Creutz, second descent and the two hyperplane families](https://arxiv.org/pdf/1209.3085)

At the good prime 246641, the entire affine division fibre and torsion split. In that finite field GP recovered all 300 linear forms and verified the three exact contact orders at their respective points. Each fifth-power scalar from the jet was independently recovered at the nonflex point \([1:1:88821:192344:27508]\). The archived 300 numerical rows are finite-field values. The characteristic-zero construction is given by the kernel and leading-coefficient formulas. [Complete 300-row receipt](second.txt) · [Construction and checks](second.gp)

The first Fisher–Newton argument requires a function over the *field of the single torsion point* with divisor \(5a_T\) and \({\rm sum}(a_T)=T\), together with the power and affine-line norm conditions in their Lemma 1.2. The pair ratio above achieves the divisor with the flex adjoined. Its norm descent gives 1. The flex norm and the mixed-function identities determine different combinations of the data. An actual descent of the divisor class with its compensating principal functions, or a signed arithmetic comparison for a full second descent, remains open here. No local invariant sum is inferred from the fifth-power constants. [Fisher–Newton, Lemma 1.2 and Theorem 1.3](https://arxiv.org/pdf/1306.1410#page=5)

## Moving the flex origin and descending the divisor class

Fix a nonzero marked torsion point \(T\) and put \(K=\mathbf Q(T)\). A flex \(i\) gives the divisor \(D_i=[i+T]-[i]\) and the function \(f_i=h_{i+T}/h_i\). All \(D_i\) represent the same element of \(\mathrm{Pic}^0(C)\). For \(j=i+U\) set \(N=i-U-T\). The divisors
\[
 3[i]+[j+T]+[N],\qquad
 2[i]+[j]+[i+T]+[N]
\]
each have class \(5[i]=H\), including when entries coincide. Form the two hyperplanes by imposing the prescribed zero jets at all entries and normalizing the last nonzero coefficient to 1. Their quotient \(g_{ij}\) has divisor \(D_j-D_i\). The chosen coefficient convention commutes with Galois. One then gets two constant cochains
\[
 b_{ij}=\frac{f_j}{f_i g_{ij}^5},\qquad
 c_{ijk}=\frac{g_{ij}g_{jk}}{g_{ik}}.
\]
Taking divisors proves constancy. Multiplying the defining expressions gives \(b_{ik}=b_{ij}b_{jk}c_{ijk}^5\) and \(c_{ijk}c_{ikl}=c_{ijl}c_{jkl}\). At 246641, GP checked all 15,000 fifth-power relations and 375,000 triples at two independently chosen nonflex points, and the 375,000 quadruples with first origin fixed. For each of the 24 torsion points there were 600 nonidentity \(b\)'s and 14,400 nonidentity \(c\)'s. [All torsion directions](transition.txt) · [Jet and cocycle computation](transition.gp)

Fix \(i\) and let \(\sigma,\tau\) act over \(K\). Write \(g_\sigma=g_{i,\sigma i}\). Then \(c_{i,\sigma i,\sigma\tau i}=g_\sigma\,\sigma(g_\tau)/g_{\sigma\tau}\) represents the obstruction to descending \(D_i\) to an actual divisor over \(K\). The class of this cocycle is zero: \(C\) has a local point at every place of \(K\), so evaluation, or a local divisor chosen away from a finite prescribed support, splits the local obstruction. Injectivity in the Brauer–Hasse–Noether theorem gives the global statement. Its arithmetic trivialization is an additional computation. Explicitly, if \(\lambda_\sigma\,\sigma(\lambda_\tau)/\lambda_{\sigma\tau}=c_{i,\sigma i,\sigma\tau i}\), then Hilbert 90 on the function field produces \(s\) with \(\sigma(s)/s=g_\sigma/\lambda_\sigma\). The divisor \(D_i-\operatorname{div}(s)\) is defined over \(K\), and \(f_i/s^5\) has five times this divisor. Its remaining Galois multiplier is the scalar \(b_{i,\sigma i}\lambda_\sigma^5\). Scalar Hilbert 90 corrects that multiplier. The final Fisher–Newton power and affine-line norm conditions also require consistent choices across torsion points.

There is a direct obstruction to using only the 25 marked flexes as the support of the descended divisor. The flex coordinate field has degree 25, coprime to \([K:\mathbf Q]=24\), so the 25 geometric flexes are still transitive over \(K\). A \(K\)-rational divisor supported on them has equal multiplicities at all 25. Its degree can be zero only if the divisor is zero. A divisor representing the required nonzero \(T\) must therefore involve nonflex support. This applies to ratios of arbitrary products of the hyperplanes above when their divisor is required to descend and remain supported on the flexes.

### A cyclic norm equation

Let \(I=i+\langle T\rangle\) be a five-flex line and \(M=K(I)\), \(L=K(i)\). Translation by \(T\) commutes with the action over \(K\). Transitivity on all 25 flexes gives transitivity on their five lines, so \([M:K]=5\). The stabilizer of a line acts transitively on it and commutes with translation by \(T\); its image is precisely the cyclic translation group of that line. Therefore \(L/M\) is cyclic of degree 5 with generator \(i\mapsto i+T\). In partner coordinates the point of \(F/\langle T_F\rangle\) obtained by applying the Vélu isogeny to \(S\) distinguishes the five lines. Over \(K(\zeta_5)\) the linear action on \(E[5]/\langle T\rangle\) is trivial by the Weil pairing. The action on lines then consists of translations, so their degree-five extension is cyclic there too. This base change has degree dividing four and preserves the degrees five and 25 by coprimality.

The exact field presentation already descends to the sextic field of the cyclic subgroup. With \(U=x_F(T_F)+x_F(2T_F)\), its minimal polynomial is
\[
 U^6+U^5-12140U^4+915360U^3-29018240U^2+438695168U-2590968832.
\]
Writing \(V=x_F(T_F)x_F(2T_F)\), the kernel polynomial of Vélu's isogeny is \(x^2-Ux+V\) with \(V\) explicit in \(U\). The resultant of the degree-25 division polynomial for \(x_F(S)\) and the Vélu abscissa equation is the fifth power of a separable monic quintic after division by its leading coefficient. This quintic gives the abscissa of the line containing \(S\). Its coefficients and the exact generic substitution check are archived. [Sextic field and line quintic](line_field.txt) · [Exact resultant](line_field.gp)

On \(L/M\), compute
\[
 n_I=\prod_{i\in I}g_{i,i+T}\in M^\times.
\]
Its divisor vanishes by telescoping. It is the norm of \(g_{i,i+T}\) on the function-field extension, and the group permutes the factors. A scalar correction at the generator making this function-field norm one is equivalent to the scalar norm equation \(\operatorname{Norm}_{L/M}(\lambda)=n_I\). Local solubility ensures such a scalar exists. At 246641 the five-flex orbits agreed with every Vélu fibre, all 120 cyclic products agreed at both nonflex evaluation points, and 90 of their residues were non-fifth-powers. For example one line at \(T_F=(48067,239418)\) gave \(65731\), whose \((246641-1)/5\)-th power is \(70989\). A fifth power in the line field would reduce to a fifth power at every one of these unit specializations. This rules out solving the generic equation just by choosing a scalar from \(M\) as its own norm preimage. It leaves a genuine relative field norm to compute. No explicit global scalar norm witness, descended \(f_T\), or resulting sum of local invariants is asserted. [All 120 cyclic targets](cyclic.txt) · [Vélu fibres and norm computation](cyclic.gp)

There is a further reduction in the scalar norm calculation. In the numerator for the cyclic step \(i\mapsto i+T\) the divisor \(3[i]+[i+2T]+[i-2T]\) is unchanged on reversing \(T\). Its denominator has divisor \(2[i]+2[i+T]+[i-2T]\). The denominator for \(-T\) based at \(i+T\) has the very same divisor since \(i+3T=i-2T\). The normalized hyperplanes are therefore identical. Multiplication along the line proves \(n_I(T)=n_I(-T)\) exactly. At a second good prime, 448531, GP independently checked all 60 pairs and found 92 of the 120 oriented targets to be non-fifth-powers. [Second split-prime receipt](cyclic_repeat.txt)

Put \(K_0=\mathbf Q(\{T,-T\})\), \(M_0=K_0(I)\), and \(L_0=K_0(i)\). Their degrees over \(\mathbf Q\) are 12, 60 and 300. This follows from the degree-25 transitivity over \(K_0\) and the five invariant lines. As before \(M\) and \(L\) are obtained by adjoining the sign of \(T\), a quadratic extension. The common scalar \(n=n_I(T)\) lies in \(M_0\). A witness for the relative norm from \(L_0\) to \(M_0\) remains a witness after adjoining the sign. Conversely, if \(\mathrm N_{L/M}(\lambda)=n\), then \(v=\mathrm N_{L/L_0}(\lambda)\) satisfies \(\mathrm N_{L_0/M_0}(v)=n^2\), so \(\mathrm N_{L_0/M_0}(v^3/n)=n\). Thus one can search for the first witness over degrees 300 and 60, at the cost of a generally non-Galois quintic extension. This exact reduction does not require any choice or knowledge of the marked pairing value.

## Replay

Run **python -B run.py NAME** in this directory with **BSD_GP** pointing to a PARI/GP executable. The driver gives each process a hard 75-second deadline. The GP kernels are **projection**, **interpolate**, **universal**, **identify**, **quintic_section**, **norm**, **split**, **second**, **transition**, **cyclic**, **cyclic_repeat**, and **line_field**. The later kernels read the archived numeric output of the earlier ones. To regenerate those inputs, save the output of **universal**, **identify**, and **quintic_section** to the corresponding **.txt** files after checking for the final **PASS** line. [Registered hypotheses](plan.md)
