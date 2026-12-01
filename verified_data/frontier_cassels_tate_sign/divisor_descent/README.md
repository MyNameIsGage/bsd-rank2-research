# A degree-five matrix algebra for the missing divisor on 2834d1

Write \(K\) for the cyclic quartic field and \(L/K\) for its cyclic quintic extension, so \([L:\mathbf Q]=20\). Write \(Y\in C_y(L)\) for the archived row-5 point, \(\sigma\) for the stored order-five automorphism and \(T=\sigma Y-Y\). Write \(C=C_x\) for row 11 and \(H=\sum_{i=1}^5[X_i]\) for its chosen hyperplane section. Its five geometric points have Galois group \(A_5\) over \(L\). This follows from the known common quadratic field of the row-11 \(S_5\) and row-5 \(F_{20}\) closures and the normal subgroups of \(S_5\). The signed differences \(A_{ij}=X_j-X_i\) and \(T\) have explicit Weierstrass coordinates. [Field and chord receipts](../cyclic_fields/README.md)

## An explicit algebra over the degree-20 field

Set \(D_i=[X_i+T]-[X_i]\). On the generalized Weierstrass model put
\[
 g_{A,T}(W)=\frac{y_A+\lambda(x_W-x_A)-y_W}{x_W-x_{A+T}},
 \qquad \lambda=(y_T-y_A)/(x_T-x_A).
\]
Its divisor is \([A]+[T]-[A+T]-[O]\). Its simple pole at \(O\) has leading coefficient one in the parameter \(-x/y\). Set \(g_{ii}=1\) and \(g_{ij}(P)=g_{A_{ij},T}(P-X_i)\) for \(i\ne j\). Then \(\operatorname{div}(g_{ij})=D_i-D_j\). The constants
\[
 c_{ijk}=g_{ij}g_{jk}/g_{ik}
\]
satisfy \(c_{ijk}c_{ikh}=c_{ijh}c_{jkh}\). For pairwise distinct \(i,j,k\), divide the two normalized poles at \(X_i\) to obtain \(c_{ijk}=g_{A_{jk},T}(-A_{ij})\). Repeated indices give \(c_{iik}=c_{ijj}=1\) and \(c_{iji}=c_{ijk}c_{jik}\) for any third \(k\).

The affine formula has no slope or evaluation exceptions at the generic number-field inputs. A slope degeneracy would make \(T\) equal to \(A_{jk}\) or its negative. An evaluation denominator zero would make \(T=-A_{ik}\) or \(T=A_{ij}-A_{jk}\). The first two types are ruled out by two-transitivity, since \(T\) is \(L\)-rational and the \(X_i\) are distinct. For the last type use transitivity on ordered triples, keeping \(i,j\) fixed and moving \(k\). Equivalently, the existence of one good specialization already certifies these denominators are nonzero. The residues below discard unsuitable specializations.

Let \(\mathcal A\) be the \(L\)-space of Galois-equivariant coefficient arrays \((a_{ij})\), with multiplication
\[
 (a*b)_{ik}=\sum_j c_{ijk}a_{ij}b_{jk}.
\]
The diagonal entries comprise a degree-five étale field over \(L\) and the off-diagonal entries a degree-20 field over \(L\), by transitivity on ordered pairs. The unit has diagonal entries one and all other entries zero. In the splitting field, for any reference index \(r\), the matrix of \(a\) is \(M^{(r)}_{ij}=c_{rij}a_{ij}\). The cocycle identity gives ordinary matrix multiplication in these coordinates. Thus \(\mathcal A\) is central simple of degree five and dimension 25 over \(L\).

Here is the geometric identification needed to extract a divisor. Put \(V_r=H^0(C,H+D_r)\) over the splitting field. Its sections \(b_{i|r}=1/g_{ri}\) have effective divisors \(B_i=H+D_i\). The section with index \(i\) avoids \(X_i\), while the other four contain \(X_i\). Evaluation at the five points proves linear independence. Riemann–Roch makes these sections a basis. Changing reference index \(r\) to \(s\) acts by multiplication by \(g_{rs}\), which sends \(b_{i|r}\) to \(c_{rsi}b_{i|s}\). Writing \(E_{ij}\) for the matrix units in each such frame, the elements \(c_{rij}E_{ij}\) transport to \(c_{sij}E_{ij}\), again by the cocycle identity. Their descent is exactly the stated algebra.

A global element \(a\in\mathcal A\) of reduced rank one has a unique projective image line. A nonzero column \(v\) of \(M^{(r)}\) produces the divisor
\[
 B = H+D_r+\operatorname{div}\!\left(\sum_i v_i/g_{ri}\right),
 \qquad \Xi=B-H.
\]
The reference changes above preserve \(B\). Galois stability of the image line makes \(B\) \(L\)-rational, and \([\Xi]=T\). Conversely a section defining such a \(B\) gives a descended projective line. The \(L\)-pointed projective space is consequently split, so a matrix presentation and rank-one element exist. For this locally soluble curve, the geometric class \(H+T\) has zero local Picard obstruction at every place of \(L\). Brauer–Hasse–Noether gives zero obstruction over \(L\). This proves existence independently of the matrix construction. A global rank-one element or a non-coordinate presentation of the inverse isomorphism is still needed to evaluate \(B\). The structure-constant algorithm of Ivanyos, Rónyai and Schicho is an alternative to the earlier scalar norm equation. PARI's documented \(\texttt{algsplit}\) computes an isomorphism for a finite-field table algebra. [Ciperiani–Krashen, §2](https://arxiv.org/pdf/math/0701614#page=4) · [Ivanyos–Rónyai–Schicho](https://arxiv.org/abs/1106.6191) · [PARI algebra routines](https://pari.math.u-bordeaux.fr/dochtml/html/Associative_and_central_simple_algebras.html)

After constructing \(\Xi\), its norm to \(K\) is principal because \(\sum_{j=0}^4\sigma^j T=0\). An invariant principal divisor has a \(K(C)\)-generator by Hilbert 90. This yields the cyclic Brauer function for evaluation on \(C\), subject to the pairing order and cyclic-algebra convention used in the main report. [Fisher, Lemma 5.1](https://arxiv.org/pdf/2208.14977#page=8)

## Tests of the first matrix candidate

The most direct equivariant array has every entry one. At each of the 19 recorded primes splitting both chosen sections below 400,000, PARI/GP checked all 125 chord constants against a separate evaluation on the curve and all 625 cocycle identities. At 10529 and 39439 the matrix has rank five and a scalar shift has rank at least four. At each of the 19 primes its characteristic polynomial has a simple linear factor. These data alone would suggest looking for a global eigenvector.

At \(p=2297\) the degree-20 center splits and the row-11 quintic is inert. Choosing \((a,b)=(419,425)\) and computing all its five roots in \(\mathbf F_{2297^5}\) gives a reduced characteristic polynomial fixed by Frobenius,
\[
 z^5-5z^4+353z^3+1032z^2+1308z+643 .
\]
PARI factors this polynomial as a single degree-five factor over \(\mathbf F_{2297}\). All chord denominators in the computation are units at this prime. A monic factor over \(L\) would have integral coefficients at the indicated place and would reduce to a proper monic factor. Hence the all-ones element generates a field of degree five over \(L\), and every nonzero element of the polynomial algebra it generates is invertible. Its adjugates and scalar shifts cannot yield the desired rank-one element. [Split-prime tests](fibers.json) · [Inert row-11 tests](inert.json) · [Preregistered questions](plan.md)

## A sieve for elements of any proper reduced rank

We tested 48 Galois-equivariant arrays made from 12 off-diagonal weights in the two root coordinates and the signed chord points, each with four diagonal choices. Changing the diagonal from \(0\) to \(1\) is a scalar shift, giving 12 internal controls and 36 families up to these specified shifts. A good irreducible reduction rules out all nonzero polynomials of proper reduced rank in that candidate. All 48 gave such a witness within 26 degree-one places of the center. For 43 candidates the first witness was above 263 and for the other five it was above 467. Each witness includes both center roots and all reduced-characteristic-polynomial coefficients. In addition to factoring each polynomial \(P\), GP verified \(z^{p^5}=z\) in \(\mathbf F_p[z]/P\) and \(\gcd(P,z^p-z)=1\). Because 5 is prime these are independent irreducibility conditions. Each pair of scalar shifts gave the same witness place and characteristic polynomials related by \(z\mapsto z-1\). This finite family supplies no global zero divisor. [Candidate definitions and bounds](plan.md) · [48 obstruction certificates](sieve.json) · [GP implementation](sieve.gp)

Any nonzero global element \(x\) of reduced rank \(r<5\) would suffice. Solve the linear equation \(xyx=x\) in the known split algebra, giving an idempotent \(e=xy\) of rank \(r\). This equation has a solution because every matrix has a generalized inverse. Replacing \(e\) by \(1-e\) if needed either finishes with rank one or gives \(\operatorname{rank}(e)=2\). In the second case put \(q=1-e\) and take any nonzero \(z\in e\mathcal A q\), a six-dimensional space accessible by linear algebra. It has rank one or two. In rank two, solve \(zhz=z\) with \(h\in q\mathcal A e\), which amounts to choosing a section of the surjective map \(z:qV\to eV\). Then \(hz\) is a rank-two idempotent inside \(q\mathcal A q\), so \(q-hz\) is a rank-one idempotent. Ranks in these steps can be read off as one fifth of the ordinary rank of left multiplication on the 25-dimensional algebra.

For a non-scalar candidate whose reduced characteristic polynomial is reducible, some polynomial in the element is a nonzero zero divisor. Indeed if the minimal polynomial is irreducible then it defines a subfield whose degree divides five by its action on the five-dimensional space. The degree must therefore be five for a non-scalar, forcing the reduced characteristic polynomial to be irreducible as well. A reducible minimal polynomial gives a zero divisor by applying any irreducible factor to the element. This explains why testing a characteristic factor of any degree would have sufficed.

## Which hyperplane shortcuts fail

With \(H_y=\sum_j[\sigma^jY]\), write \(W=[5Y-H_y]\in E(L)\) and \(s=\sigma\). Expanding \(\sigma^jY-Y\) in successive conjugates of \(T\) gives
\[
 W=-(4+3s+2s^2+s^3)T=(s-1)(2+3s+3s^2+2s^3)T.
\]
The equality uses \((1+s+s^2+s^3+s^4)T=0\). Thus the available row-5 hyperplane yields the zero class in \(H^1(\langle s\rangle,E(L))\), whereas \(T\) represents the restriction of \(y\) to \(K\). The latter is nonzero since \([K:\mathbf Q]=4\) is prime to five.

More generally, choose compatible geometric flex origins in the marked twists \(C_x,C_y,C_{x+b y}\), so the addition of twists sends their coordinates to the usual sum on \(E\) and their hyperplane classes are \(5[O]\). The \(L\)-isomorphism \(P\mapsto P+bY\) from \(C_x\) to \(C_{x+b y}\) then pulls the latter hyperplane back to a class differing from \(H\) by \(-bW\). Replacing the isomorphism by translation through \(R\in E(L)\) changes that difference by \(-5R\). If the resulting class has trace zero then \(5N_{L/K}R=0\); in this example \(E(K)[5]=0\), hence \(N_{L/K}R=0\). The class of \(5R\) in \(H^1(\langle s\rangle,E(L))\) vanishes since this cohomology group is killed by five. Thus these pointed isomorphisms supply no replacement for \(T\). If \(x\) stays nonzero over \(L\), equality between the underlying torsor of \(a x+b y\) and that of \(x\) as marked \(E\)-torsors requires \(a=1\bmod5\). If an explicit \(L\)-rational point \(X\) on \(C_x\) is found, \([X+T]-[X]\) supplies the divisor at once.

A fifth root of the hyperplane class on \(C_x\) defined over \(L\) would give a flex in \(C_x(L)\). Indeed a geometric degree-one class has one effective point, hence an invariant degree-one class gives an \(L\)-rational point. Here every nonzero marked class has a single flex orbit of size 25 over \(\mathbf Q\). On the minimal model \(c_4=389217\) and \(v_2(\Delta)=1\), giving a transvection by multiplicative Tate uniformization. At 3 the trace is 3 and the characteristic polynomial has nonsquare discriminant 2 modulo 5. Frobenius moves the transvection's fixed line. Taking its conjugate gives two transvection subgroups on distinct lines, generating \(\mathrm{SL}_2(\mathbf F_5)\), and the cyclotomic determinant gives \(\mathrm{GL}_2(\mathbf F_5)\). For \(V=E[5]\), the central scalar \(-I\) annihilates \(H^1(\mathrm{GL}_2,V)\) via the cocycle identity (its action minus one is invertible). Thus a nonzero class in \(H^1(\mathbf Q,V)\) remains nonzero over the linear torsion field by inflation–restriction. Its translations there form a nonzero invariant subspace, necessarily \(V\). The 25 flexes are one orbit. No degree-25 point field embeds in the degree-20 field \(L\). The linear image is also transitive on the 24 nonzero torsion points, proving \(E(K)[5]=0\). [Residual image arithmetic](residual-image.json) · [Fisher on marked 5-coverings and flexes](https://arxiv.org/pdf/1110.3520)

## Replay

Run `python -B replay.py` from this directory for the split primes. The flags `--inert`, `--imageWitness`, and `--sieve` replay the three other receipts. Each invocation calls PARI/GP under a 75-second watchdog. Python reads the archived curve data and formats the GP output. The proof gives the descent algebra and a criterion for extracting the divisor. The actual global element and the resulting Cassels–Tate sign remain open.
