# Quintic splitting fields for the marked pairing

On 2834d1 the ordered Fisher models 11 and 5 have independent signed markings of determinant one. They have explicit quintic points over fields whose normal closures have a common quadratic subfield. The cyclic-algebra construction can therefore use a common base of degree 48. The signed local invariant sum remains unevaluated. [Point coordinates and cyclic generator](2834-points.json) · [Fisher model rows](../models196/fisher2834.json) · [Signed markings](../models196/signed-2834.txt)

| Fisher row | Signed marking | Hyperplane coefficients | Reduced quintic for the point | Field discriminant | Galois group |
|---|---|---|---|---:|---|
| 11 | \(-(1,4)\) | \((1,1,2,1,2)\) | \(x^5-4x^3-8x^2+4x-4\) | 3,679,312 | \(S_5\) |
| 5 | \(-(2,4)\) | \((0,1,1,1,1)\) | \(x^5-2x^4+22x^3+8x^2-14x-22\) | 621,803,728 | \(C_5\rtimes C_4\) |

The degree-5 point coordinates are polynomial coefficient lists in ascending degree in the appropriate quintic generator, with one common denominator per point. The replay substitutes the five coordinates into the linear hyperplane and all five original Pfaffians. The signed specialization at 4931 gives minus signs on both rows, so the determinant is \(4-8=1\bmod5\). The signs for the original published matrices use the Jacobian action specified in the marking calculation. [Replay](certificate.py) · [Source model catalogue](https://www.dpmms.cam.ac.uk/~taf1000/g1data/order5.html)

## The cyclic extension

Let \(M_1\) and \(M_2\) be the respective normal closures. The signed discriminants have squareclass 13. Thus each contains \(\mathbf Q(\sqrt{13})\). The intersection is Galois, and the only proper nontrivial quotient of \(S_5\) is \(C_2\). Since \([M_2:\mathbf Q]=20\), the intersection is exactly this quadratic field. The compositum \(M\) has degree \(120\cdot20/2=1200\). A Sylow-5 subgroup is \(C_5\times C_5\): both coordinate cycles are even, so the whole product belongs to the fiber product over \(C_2\). Its fixed field \(K\) has degree 48.

The fixed field of the normal \(C_5\) in \(M_2\) is cyclic quartic, with polynomial \(b^4-b^3+431b^2+433b+14589\) and discriminant 38,862,733. Over this quartic field the row-5 quintic is cyclic. For a root \(a\) of the row-5 polynomial, the JSON supplies a generator \(\sigma(a)=\sum c_{i,j}a^i b^j/d\). The coefficient index is \(i+5j\) starting at zero, with \(0\le i<5\) and \(0\le j<4\). The replay verifies preservation of the polynomial and order exactly five in the relative number field. This action extends to \(L=KM_2=K(a)\), with \([L:K]=[M:L]=5\). The full compositum has absolute degree 1200 and \(L\) has absolute degree 240.

Write \(R_2\) for the row-5 point and take \(T=\sigma R_2-R_2\). On the first torsor choose the point \(R_1\) and set \(D=[R_1+T]-[R_1]\). For \(\tau\) generating \(\operatorname{Gal}(M/L)\), compute \(g\) with \(\operatorname{div}g=\tau D-D\). This is a reciprocal chord function on the first torsor with origin \(R_1\). Solving the scalar norm \(N_{M/L}\lambda=N_{M/L}g\) and \(\tau h/h=g/\lambda\) gives the \(L\)-divisor \(\Xi=D-\operatorname{div}h\). The norm equation is solvable because the divisor-class obstruction locally vanishes on a locally soluble torsor and \(\operatorname{Br}L\) injects into the direct sum of its local Brauer groups. [Ciperiani–Krashen, equation (13) and Theorem 5.4](https://arxiv.org/pdf/math/0701614#page=15)

With \(\operatorname{div}f=N_{L/K}\Xi\), the cyclic algebra convention is \(v^5=f,\ vu=\sigma(u)v\). Use Fisher's divisor cocycle \(T=\sigma R_2-R_2\), evaluate on the row-11 torsor, sum the local invariants over \(K\), and multiply by \(48^{-1}=2\bmod5\) on the order-five target. Reversing the generator requires changing the point cocycle as well. The right-hand side of the row-11 norm equation is explicit below. Finding its norm preimage, constructing \(f\), and evaluating its local invariants remain open. [Fisher, equation (10) and Lemma 5.1](https://arxiv.org/pdf/2208.14977#page=8)

## The marked second cocycle

We computed \(T=\sigma R_2-R_2\) exactly on \(E=[1,-1,1,-8109,-279017]\) in the degree-20 field \(M_2=\mathbf Q(a,b)\). Construct the Weierstrass chart with origin \(R_2\) over \(\mathbf Q(a)\), determine the Fisher–Sadek differential scale, and evaluate the two coordinate ratios at \(\sigma R_2\). The two exported coordinates have common denominator 699053872881 in the same \(a^ib^j\) basis as the cyclic generator. For \(k=1,2,3,4\), the exact elliptic sum \(\sum_{i<k}\sigma^iT\) agrees with an independent chart evaluation at \(\sigma^kR_2\). The fifth sum is \(O\), all five conjugates are distinct, and \(5T\ne O\). [Marked coordinates and normalized function](2834-cocycle.json) · [Computation](cocycle.gp)

The orbit imposes four independent linear conditions on \(L(5[O])\). The unique function with coefficient one at \(XY\) has basis \((1,X,Y,X^2,XY)\) and lies in the cyclic quartic field. The JSON lists each coefficient as a denominator and four numerators in ascending powers of \(b\). Exact substitution verifies all five simple zeros, and the \(XY\) term gives a pole of order five at \(O\). This proves its divisor is \(\sum_{i=0}^4[\sigma^iT]-5[O]\) on the marked Jacobian. Fisher's Brauer function still requires the divisor \(\Xi\) on the row-11 torsor.

The row-11 chord parameter \(A=R_1(v)-R_1(u)\) also has explicit coordinates. For the row-11 reduced quintic \(p\), choose distinct roots \(u,v\) and a 5-cycle \(\tau\) sending \(u\) to \(v\). The field \(\mathbf Q(u,v)\) has degree 20 since the ordered-pair stabilizer in \(S_5\) is \(S_3\). The output uses the basis \(u^iv^j\), index \(i+5j\) starting at zero. Independent chart evaluations in opposite orders give \(A(v,u)=-A(u,v)\), and direct multiplication gives \(5A\ne O\). The field of the two chord parameters is contained in \(\mathbf Q(u,v)M_2\) of degree 400. Indeed \(\mathbf Q(u,v)\) omits the sign quadratic because its point stabilizer contains odd permutations. The complete norm can involve the other three row-11 roots. [First chord parameter](2834-first-chord.json)

## An explicit scalar norm equation

Let \(r_i\) be the five row-11 roots in the order of a chosen 5-cycle, \(S_i=R_1(r_i)-R_1(r_0)\), and \(A_i=S_{i+1}-S_i\), with indices modulo five. The reciprocal chord \(g_{A,U}(z)=v_{A+U}(z)/\ell_{A,U}(z)\) uses \(v_D(z)=x(z)-x(D)\) and \(\ell_{A,U}(z)=y(z)-y(A)-m(x(z)-x(A))\). As a function of the variable \(U\) its divisor is \([z-A]+[O]-[z]-[-A]\). The extra common zero at \(-z-A\) cancels. For generic fixed \(z\), the expansion at \(O\) begins with \(t(U)=-X(U)/Y(U)\), since the slope is asymptotic to \(-1/t(U)\). Substituting \(z=Z-S_i\) makes the moving zeros and poles telescope. The product and the reciprocal of the function \(F\) below thus have the same divisor and the same leading coefficient. In particular the scalar sought is

\[
 c=N_{M/L}g=\prod_{i=0}^4g_{A_i,T}(Z-S_i)=1/F(T),\qquad
 \operatorname{div} F=\sum_{i=0}^4[-A_i]-5[O].
\]

The coefficient of \(XY\) in \(F\) is \(-1\), so its Laurent series begins with \(+t^{-5}\). In the ordered splitting tower of degrees \(5,4,3,2\), we verified all five zeros, the rank-four interpolation matrix, and the exact descent of each coefficient to the 24-dimensional space spanned by \(1,w,\ldots,w^{23}\), where \(w=\sum_i r_i r_{i+1}^2\). We verified the primitive polynomial of \(w\) and found \(d=\sqrt{13}\) in the same basis by the oriented Vandermonde. [Degree-24 polynomial and function coefficients](2834-first-orbit.json)

The chosen common-quadratic embedding has \(b^2-(d+1)b/2+50d+217=0\). It defines \(K=\mathbf Q(w,b)\) of degree 48. Adjoining the previous row-5 generator \(a\) gives \(L\) of degree 240. The JSON stores the exact scalar in the basis \(w^kb^ja^i\), with index \(k+24j+48i\). Rebuilding the 240 coordinates and multiplying by \(F(T)\) gives 1. At three totally split primes two different choices of \(Z\) gave the same direct product. The three residues of \(c\) were 737 modulo 10529, 23897 modulo 39439, and 33630 modulo 47869. A second choice of the variable \(U\) at each prime also satisfied the reciprocal identity at two points. This specifies the remaining equation \(N_{M/L}\lambda=c\), where \(M=L(r_0)\). [Exact scalar](2834-norm.json) · [Finite control values](2834-norm-controls.json) · [Computation](norm.gp)

## Search and reproduction

For every model the search enumerates primitive integral hyperplane coefficient vectors up to common sign. It forms the degree-five multiplication algebra of the hyperplane section, extracts a separable quintic and tests irreducibility. Good-prime factor degrees \((2,3)\) or \((1,1,1,2)\) certify \(S_5\) among transitive quintic groups. A 3-cycle with two fixed points certifies \(A_5\) or \(S_5\) according to the discriminant. All remaining groups and each reported special field receive an exact PARI `polgalois` test. To match quadratic subfields a signature reduces the discriminant squareclass at 101 through 253 over the primes, followed by an exact test that the product of the two discriminants is a square. This filter cannot distinguish equal squareclasses. [GP implementation](search.gp) · [Search plan](plan.md)

All 97,932 sections through height three on 2834 were irreducible. Of these, 97,931 had group \(S_5\), and one had the order-20 Frobenius group. There were eight pairs of hyperplanes on independently marked rows with the same quadratic resolvent. The groups and quintic discriminants rule out a common quintic field in every one. Rows 7 and 10 also share the quadratic resolvent of row 5. [Complete pair list](2834-shared.json)

At conductor 196794 the full height-four family has 334,092 sections. Extending vectors with exactly two nonzero coefficients through height 16 and those with exactly three through height 6 raised the total to 430,092. Every field had group \(S_5\). No two sections on independently marked rows had equal discriminant squareclasses. In this bounded family the two normal closures on independent rows consequently have trivial intersection, so their joint Sylow fixed field has degree 576. These bounds apply to the enumerated hyperplanes. [196794 census](196794-shared.json)

The `*-height-*.json` files give exact-height counts per model and sample small fields. The samples rank the primitive polynomial discriminants first and then reduce the short list. Their absolute field discriminants need not be minimal among all sections. `resolvents.py` checks every primitive section in its stated family for both exceptional groups and pairs on independent markings. Each GP subprocess has a 75-second wall timeout. The scripts read the shared geometry code and numeric tables from `../models196`. [196794 model data](../models196/fisher.json)

```powershell
$dir = 'verified_data/frontier_cassels_tate_sign/cyclic_fields'
foreach ($height in 1..3) { python -B "$dir/run.py" --height $height --workers 4 }
python -B "$dir/resolvents.py" 2834 --height 3
python -B "$dir/resolvents.py" 196794 --height 4 --sparse-two 16 --sparse-three 6
python -B "$dir/certificate.py"
python -B "$dir/cocycle.py"
python -B "$dir/norm.py"
```
