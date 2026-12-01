# The signed cyclic norm target for 196794cd1

The first Fisher quintic in this computation is row 8, marked \(+V_1\). The second is row 2, marked \(-V_2\). We computed the global scalar \(c=1/F(T)\) in a degree-480 number field, including all 480 rational coordinates of its inverse expression. Three independent reductions verified its value using products of five translated chords. The signed Cassels–Tate value still requires a relative norm witness and local invariant evaluations. [Ordered model markings](../models196/signed-196794.txt) · [Exact scalar](inverse.json) · [Split-prime controls](controls.json)

## The two quintic points

| Row | Hyperplane coefficients | Reduced quintic in ascending coefficient order | Field discriminant | Discriminant squareclass |
|---|---|---|---:|---:|
| 8 | \((0,1,-2,2,3)\) | \((-2808,777,87,-40,-1,1)\) | 47,047,995,681 | 47,047,995,681 |
| 2 | \((1,-2,0,2,3)\) | \((6912,-1632,-132,46,-1,1)\) | 477,654,301,953 | 53,072,700,217 |

For each specified row we chose the least absolute number-field discriminant among the archived small-section candidates through height three. The selector does not claim global minimality. Over the chosen reduced quintic GP constructed a point \(R_i(r)\) satisfying the hyperplane equation and all five original Pfaffians. Over the degree-20 algebra of two distinct ordered roots \((u,v)\), a chart centered at \(R_i(u)\) then gives \(D_i(u,v)=R_i(v)-R_i(u)\) on \(E=[1,-1,0,-672055191,-6705708066275]\). The Fisher–Sadek differential determines the sign of this map. We checked the target equation, \(D_i(v,u)=-D_i(u,v)\), \(D_i(u,v)\ne-D_i(u,v)\), and \(5D_i(u,v)\ne O\) exactly. These are ordinary points on the Jacobian representing cocycles of the covering torsors. [Point coordinates, equations and both ordered differences](points.json) · [Signed chart](../models196/marking.gp) · [Hyperplane enumeration](../cyclic_fields/README.md)

Call the normal closures \(N_1,N_2\), keeping row 8 first. GP identifies both groups with \(S_5\). The intersection is Galois, so its group is a quotient of \(S_5\). A nontrivial such quotient is \(C_2\) or \(S_5\). In either case the closures would have the same quadratic subfield, contradicting their distinct discriminant squareclasses. Thus \(N_1,N_2\) are linearly disjoint.

## Reciprocal of the first orbit function

Order the five row-8 roots \(r_i\) cyclically, put \(A_i=D_1(r_i,r_{i+1})\) and \(S_i=R_1(r_i)-R_1(r_0)\). Let \(K_1=N_1^{C_5}\) for this cyclic order. In the four-stage ordered splitting tower of relative degrees \(5,4,3,2\), the five \(A_i\) were distinct with sum zero. Interpolating at their negatives yields \(F\) with
\[
 \operatorname{div}(F)=\sum_i[-A_i]-5[O],\qquad
 F(t)=t^{-5}+O(t^{-4}),\quad t=-X/Y .
\]
The rank of the evaluation matrix on \(1,X,Y,X^2,XY\) is four. The coefficient of \(XY\) is \(-1\). The primitive element \(w=\sum_i r_i r_{i+1}^2\) has 24 linearly independent powers from \(1\) through \(w^{23}\). It is invariant under the cycle so it generates \(K_1\). We computed a relation of degree 24 and checked each coefficient of \(F\) in this basis against its expansion in all 120 ordered splitting coordinates. [Fixed field and five coefficients](orbit.json)

For two row-2 roots \(u,v\), let \(P_2=\mathbf Q(u,v)\), \(T=D_2(u,v)\), and \(B=K_1P_2\). The Jacobian chord function is \(g_{A,T}(Z)=(X(Z)-X(A+T))/\ell_{A,T}(Z)\), where the line through \(A,T\) has coefficient \(+1\) on \(Y\). As a function of \(T\) its divisor is \([Z-A]+[O]-[Z]-[-A]\) and it begins with \(t(T)\) at \(O\) for generic \(Z\). Taking the product of \(g_{A_i,T}(Z-S_i)\) cancels the moving terms around the cycle. The resulting function has divisor \(5[O]-\sum_i[-A_i]\) and leading coefficient \(+1\), so it equals \(1/F(T)\). This also specifies the sign of the reciprocal. [Chord normalization](../cyclic_fields/README.md)

We evaluated \(F(T)\) and inverted it in the tower with defining equations \(g(w)=0,\ f_2(u)=0,\ f_2(v)/(v-u)=0\), where the last expression denotes the polynomial quotient \(f_2(X)/(X-u)\) evaluated at \(v\). Here \([B:\mathbf Q]=24\cdot20=480\) by disjointness. Coefficients are stored with index \(k+24j+120i\) in the basis \(w^ku^jv^i\) for \(0\leq k<24,\ 0\leq j<5,\ 0\leq i<4\), with one denominator for each stored element. GP reconstructed both stored expansions and verified their product equals 1 exactly. At each prime below, two choices of \(Z\) gave the displayed scalar independently. A second argument on \(E\) at each prime supplied two further chord controls. [Denominator](denominator.json) · [Inverse](inverse.json) · [All evaluation points](controls.json)

| Prime | \(c\) |
|---:|---:|
| 34,033 | 14,040 |
| 229,799 | 165,670 |
| 373,453 | 235,491 |

## Reversing the second ordered pair

Let \(\bar{c}=1/F(-T)\). The exact polynomial identity in the variable \(X\) is
\[
 F(P)F(-P)=-\prod_{i=0}^4\bigl(X(P)-X(A_i)\bigr).
\]
Both sides have simple zeros above each \(X(A_i)\), counted with multiplicity, and the coefficient of \(X^5\) is \(-1\). The replay also verifies the identity coefficient by coefficient using \(Y(-P)=-a_1X-a_3-Y(P)\). Consequently
\[
 c\bar c=\operatorname{Norm}_{N_1P_2/B}
       \frac{1}{X(A_0)-X(T)} .
\]
This already gives an explicit norm preimage over the smaller compositum with the *unordered* pair field \(\mathbf Q(\{u,v\})\), since \(X(T)=X(-T)\). The two field degrees in that version are 1200 over 240. Thus the sign-even product can be removed by a known relative norm. The sign-sensitive quotient remains. For instance \(c\bmod 695491=54757\), with fifth-power residue \(54757^{(695491-1)/5}=387562\). At 985871 the corresponding values are 236309 and 111556. This excludes a scalar fifth root as the norm preimage in \(B\). [Independent tests on both conjugates](fifth.json) · [Exact abscissa polynomial](orbit.json)

## A sign-preserving descent by the diagonal involution

Let \(\pi\) reverse the row-8 cycle, fixing \(r_0\), and write \(w'=\pi(w)\). The reversed orbit of differences is \(\{-A_i\}\). Thus the first-orbit function under reversal is
\[
 \pi(F)(P)=-F(-P).
\]
Indeed the zeros on both sides are the \(A_i\) and both Laurent series begin with \(+t^{-5}\). GP verified all five coefficients of this identity in the splitting tower and wrote \(w'\) as a polynomial in \(w\). Let \(\rho\) interchange the second ordered pair \(u,v\). The involution \(\iota=\pi\rho\) of \(N_1P_2\) preserves \(B\), inverts the first cyclic norm generator and sends \(T\) to \(-T\). Consequently \(\iota(c)=-c\). The element \(\delta=v-u\) also changes sign, so
\[
 c_0=\frac{c}{\delta^5}\in B^\iota .
\]
It is important here to remove the known *fifth power* of an anti-invariant element. Removing only one power would introduce an additional scalar norm requirement.

The fixed fields are explicit. Let \(a=w+w'\), \(s=u+v\) and \(\eta=(w-w')(v-u)\). GP established degrees 12 and 10 for \(a,s\) using exact power-basis ranks. Disjointness gives \([\mathbf Q(a,s):\mathbf Q]=120\), and \(\eta\) changes sign under either individual reversal, hence generates the quadratic diagonal fixed field over that compositum. The receipt gives both monic field polynomials and computes \((w-w')^2\) in \(\mathbf Q(a)\) and \((v-u)^2\) in \(\mathbf Q(s)\). Their product is \(\eta^2\). It stores the 240 rational coordinates of \(c_0\) in the basis \(a^ks^j\eta^i\), with index \(k+12j+120i\) for \(0\leq k<12,\ 0\leq j<10,\ 0\leq i<2\). All 240 coefficients with mixed parity vanished in the original tensor product. Re-expanding the other 240 coefficients, then multiplying by \(\delta^5\), recovered the exact original reciprocal. At the three previous split primes the reduced target has values \(5048,5176,82724\), which recover \(14040,165670,235491\) on remultiplication. [Fixed field and exact reduced norm target](diagonal.json)

Set \(X=(N_1P_2)^\iota\) and \(Y=B^\iota\). Their absolute degrees are 1200 and 240. The quintic extension \(X/Y\) takes the place of the cyclic extension of degrees 2400 over 480. Its normal closure over \(Y\) inside \(N_1P_2\) is dihedral of order ten. To check equivalence for the scalar norm, suppose \(\mathrm N_{N_1P_2/B}\lambda=c\). Then
\[
 z=\mathrm N_{N_1P_2/X}(\lambda/\delta)
 \quad\Longrightarrow\quad
 \mathrm N_{X/Y} z=c_0^2,\qquad
 \mathrm N_{X/Y}(z^3/c_0)=c_0 .
\]
Conversely a solution \(\mu\in X\) to \(\mathrm N_{X/Y}\mu=c_0\) gives \(\lambda=\delta\mu\) after base change. This retains the signed target in a quintic norm over the degree-240 field \(Y\). The explicit conjugate product in the preceding section describes a different norm.

On 2834d1 the same descent halves the fields of the previously constructed norm of absolute degrees 1200 over 240 to a quintic norm of degrees 600 over 120. In the first \(S_5\) normal closure, cycle reversal is a double transposition. In the second \(C_5\rtimes C_4\) normal closure take the affine reflection \(j\mapsto1-j\), with the chosen cyclic generator acting by \(j\mapsto j+1\). It swaps the second point and its specified cyclic conjugate and is also a double transposition. Thus each automorphism fixes the common discriminant field \(\mathbf Q(\sqrt{13})\); the paired automorphism belongs to the fiber product. With \(\delta=\sigma(r)-r\), the preceding proof again gives \(\iota(c)=-c\), \(\iota(\delta)=-\delta\), and the same two scalar-norm conversions for \(c_0=c/\delta^5\). The rank-zero reduction in this section is algebraic. The archived 240-coordinate fixed target above is the rank-one computation. [Rank-zero fields, chosen order-five generator and scalar](../cyclic_fields/README.md)

## Remaining arithmetic and sign conversion

Put \(M=N_1N_2\), \(K=N_1^{C_5}N_2^{C_5}\) and \(L=N_1^{C_5}N_2\), choosing the second cycle to send \(u\) to \(v\). Their degrees over \(\mathbf Q\) are 14,400, 576, and 2,880, respectively. The first scalar norm equation is \(\mathrm N_{M/L}(\lambda)=c\). It is equivalent to the norm equation \(\mathrm N_{N_1P_2/B}(\lambda_0)=c\) of degrees 2400 over 480. A solution in the smaller pair remains a solution over the larger one by disjointness. Conversely set \(v_0=\mathrm N_{M/N_1P_2}(\lambda)\). By transitivity its norm to \(B\) is \(c^6\), since \([L:B]=6\). Then \(v_0/c\) has norm \(c\). Local solubility of the first torsor and Brauer reciprocity ensure existence of the norm solution. Its construction, the ensuing Hilbert 90 correction and the sum of the local cyclic-algebra invariants remain outstanding. [Divisor and norm method](https://arxiv.org/pdf/math/0701614) · [Cassels–Tate convention and evaluation](https://arxiv.org/pdf/2208.14977)

Restriction from \(\mathbf Q\) to \(K\) multiplies the pairing by \(576\equiv1\bmod5\). The ordered rows have determinant \(-1\) relative to \((V_1,V_2)\). In the chosen positive local-invariant convention the requested pairing \(\langle V_1,V_2\rangle\) is therefore the negative of the local invariant sum for these two ordered torsors. None of the above scalar residues is itself such a local invariant.

Run **python -B run.py STEP** for **points**, **orbit**, **den**, **inverse**, **controls**, **fifth**, and **diagonal**, in that order, using **BSD_GP** to specify a GP binary if needed. Each GP process has a 75-second hard timeout. [Probe questions](plan.md) · [GP calculations](norm196.gp) · [Driver](run.py)
