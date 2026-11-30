# Real certificates for two positive analytic Sha benchmarks

30 November 2026. In the two minimal models write \(D=L''(E,1)/2\), \(\Omega=\int_{E(\mathbb R)}|\omega|\), and \(R\) for the full Mordell–Weil regulator in the \(x\)-coordinate canonical-height convention. With \(t=\#E(\mathbb Q)_{\rm tors}\) and \(c_T=\prod_p c_p\), the enclosures of \(D t^2/(\Omega R c_T)\) are \(4\pm10^{-62}\) and \(9\pm10^{-62}\), respectively. The endpoints bound real quotients. Exact identification with the full order of the arithmetic Tate–Shafarevich group requires the refined BSD formula. These are new executions on published examples, with no priority claim.

## Replay and shared inputs

Run the following from this directory with Python 3.13 and an existing PARI/GP 2.19.1 executable. Supply its actual path.

~~~powershell
python certify.py --gp C:/path/to/gp.exe --label 194040.cu1 --output 194040.cu1.json
python certify.py --gp C:/path/to/gp.exe --label 53295337.a1 --output 53295337.a1.json
python saturation_194040.py
~~~

The Python intervals use outward-rounded fixed-point arithmetic at 370 decimal places, integer square roots, and correctly rounded Decimal logarithms and exponentials, enlarged outwards by a floating-point neighbour. The calculation adapts the archived ten-curve project's AGM, projective duplication, and modular Mellin implementations. Model coefficients, points, finite local data and the modular form attached to each curve are shared with the direct PARI computation. PARI supplies exact Dirichlet coefficients using ellan. A second implementation counts points directly over the prime fields, forms Euler factors and confirms every coefficient \(a_1,\ldots,a_{2000}\) in each case. The remaining coefficients rely on PARI. The coefficient hashes in the JSON are over a comma-separated ASCII list starting at \(a_1\) and ending with a newline. The enclosures are computed directly from these inputs. [Python Decimal](https://docs.python.org/3/library/decimal.html) · [PARI elliptic curve functions](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html)

## The leading term

In both cases two independent rational points give algebraic rank at least two. Modularity and the rank-zero/rank-one implications of Gross–Zagier and Kolyvagin force \(L(1)=L'(1)=0\). The sign of the functional equation is \(+1\) in each case. With \(c=2\pi/\sqrt N\), let \(g(u)=e^u\sum_{n\ge1}a_n\exp(-cne^u)\). Modularity gives \(g(-u)=g(u)\) and the completed Mellin transform gives

\[
D=c\int_0^\infty u^2g(u)\,du.
\]

The half-line trapezoid with step \(h=1/32\) uses \(u=kh\), \(1\le k\le416\). Its uncomputed analytic errors are enclosed by \(10^{-67}\). The following bounds hold in both cases and use \(|a_n|\le d(n)\sqrt n\le2n\) from the Euler factors and Hasse bounds.

* Throughout, \(0.0008<c<0.02\). On each edge of \(|\operatorname{Im}u|\le1\), let \(b=c\cos(1)>0.0004\), \(x=\operatorname{Re}u\ge0\), and \(t=e^x\). Then \(|g(u)|\le2t e^{-bt}/(1-e^{-b})^2\). Using evenness on \(x<0\), the sum of the two edge integrals of \(|u^2g(u)|\) is at most \(8(2/b^3+1/b)/(1-e^{-b})^2<10^{19}\). Poisson summation and a contour shift to the strip edges bound the full-line mesh error by \(10^{19}/(e^{64\pi}-1)<10^{-68}\), before multiplying by \(c/2\).
* At \(u\ge13\) the positive envelope \(2u^2e^u e^{-ce^u}/(1-e^{-c})^2\) is decreasing. The omitted half-line mesh sum is bounded by its integral from 13. With \(T=e^{13}>440000\), using \((\log t)^2\le t^2\) gives the bound \(2e^{-cT}(T^2/c+2T/c^2+2/c^3)/(1-e^{-c})^2<10^{-128}\).
* At each included \(u\), set \(d=ce^u\). Retain \(m=\lfloor 220/d_{\rm lo}\rfloor+1\) coefficients. The geometric tail is at most \(2e^{-220}((m+1)/(1-e^{-d})+1/(1-e^{-d})^2)<3\cdot10^{-87}\), since \(m<275002\) and \(1-e^{-d}>0.0007\). The total \(ch\sum u^2 e^u\) weight is below \(2\cdot10^7\).
* Horner evaluation at the integer fixed-point argument of scale \(10^{110}\) differs from evaluation at the true \(r=e^{-d}\) by at most \((m+25\cdot10^9)10^{-110}\). The input error is at most \(2\cdot10^{-110}\), the derivative of the truncated polynomial has magnitude at most \(2(1+r)/(1-r)^3\), and every rounded multiply adds less than \(10^{-110}\). This error enters the interval at every node.

The positive enclosures of \(D\) also show that the central order is exactly two.

## Full real period and heights

The roots of \(4x^3+b_2x^2+2b_4x+b_6\) are enclosed by exact rational bisection. If \(e_1>e_2>e_3\) are three real roots, the full period is \(2\pi/\operatorname{AGM}(\sqrt{e_1-e_3},\sqrt{e_1-e_2})\). If \(e\) is the single real root, put \(d^2=3e^2+b_2e/2+b_4/2\) and \(k^2=(1+(3e+b_2/4)/(2d))/2\). The period is \(\pi/(\sqrt d\,\operatorname{AGM}(1,k))\), from the substitution \(x=e+u^2\) in the real period integral. The geometric and arithmetic iterates enclose their common limit. Machin's alternating arctangent formula bounds \(\pi\).

For primitive \(x=A/B\), define the height \(h_x(P)=\lim_{n\to\infty}4^{-n}\log H(x(2^nP))\), \(H(A/B)=\max(|A|,B)\). With \(m=c_T\), \(mP\) specializes to the nonsingular subgroup at every finite place. The code checks the initial nonsingularity at every bad prime. This subgroup is closed under doubling. At good primes the duplication polynomials have no common projective zero. At bad primes these polynomials can have a common zero only above a singular affine reduction. Indeed \(G(x,1)=(2y+a_1x+a_3)^2\) on the curve, and with \(G=0\), \(F(x,1)=(3x^2+2a_2x+a_4-a_1y)^2\). At infinity \(F(1,0)=1\). Hence there is no finite cancellation throughout the exact duplication of \(mP\).

Write \(\Phi=(F,G)\) for the homogeneous degree-four duplication on the \(x\)-line from the code and form the real vectors recursively by normalizing after each \(\Phi\) in the supremum norm. The telescoping sum for \(h_x(mP)\) starts at \(\log H(x(mP))\) and adds \(4^{-j}\log\|\Phi(v_{j-1})\|_\infty\). It is divided by \(m^2\) to obtain \(h_x(P)\). A common tail bound after \(j=120\) is \(\log(8\cdot7!H^7)/(3\cdot4^{120})\), before division, with \(H\) an upper bound for the absolute coefficients of \(F,G\) as in the code. The upper estimate is \(\|\Phi(v)\|_\infty\le5H\) on unit vectors. For the lower estimate, the degree-seven homogeneous Sylvester map from the pair of cubic multipliers of \(F,G\) is invertible since the curve is nonsingular. Its integer determinant has magnitude at least one, and its cofactors have magnitude at most \(7!H^7\). It expresses \(X^7\) and \(Z^7\) as combinations of \(F,G\) with each of the eight coefficients bounded by \(7!H^7\). Evaluating the expression for the coordinate of magnitude one gives \(\|\Phi(v)\|_\infty\ge(8\cdot7!H^7)^{-1}\). Polarization on \(P,Q,P+Q\) yields the Gram determinant in the JSON.

## Full saturation for 194040.cu1

For this minimal model \((a_4,a_6)=(-456382227,-3752677112114)\), PARI returns \(c_2,c_3,c_5,c_7,c_{11}=1,2,1,2,1\). The rational torsion group is generated by \(T=(-12334,0)\) of order two. PARI ellrank gives upper rank two, and the certified positive Gram determinant of \(P,Q\) supplies the lower rank.

For any non-torsion rational \(U\), the point \(S=2U\) specializes to the nonsingular group at all finite primes and belongs to the identity component at the real place. Its \(x\)-coordinate is at least the largest cubic root, which lies strictly between 24667 and 24668. For \(x(S)=X/Z\) in lowest terms, \(X>Z>0\). The invariants \(b_4,b_6,b_8\) are all negative, so \(F(X,Z)=X^4-b_4X^2Z^2-2b_6XZ^3-b_8Z^4\ge X^4\). Every further doubling stays in these finite and real components and introduces no common factor. Consequently \(h_x(S)\ge\log X\ge\log 24667>10\), hence \(h_x(U)>5/2\).

Let \(I\) be the free-lattice index of \(P,Q\). The full lattice covolume is \(\sqrt{R_{P,Q}}/I\), with \(R_{P,Q}<108\). The dimension-two Hermite bound is \(\lambda_1^2\le(2/\sqrt 3)\operatorname{covol}\), where \(\lambda_1^2\) denotes the least positive canonical height. This follows by extending a shortest primitive vector to a lattice basis and subtracting its nearest multiple from the second basis vector, giving an angle between 60 and 120 degrees. Thus \(I<(2/\sqrt3)\sqrt{108}/(5/2)=4.8\).

The separate finite-field script exhausts every \(iP+jQ+tT\) with \((i,j)\ne(0,0)\) modulo \(q=2,3\), with \(t=0,1\) for \(q=2\). At \(q=3\), torsion is already 3-divisible. Each indicated reduction lies outside \(qE(\mathbb F_\ell)\), which the script computes by enumerating and multiplying every point of the good reduction. Primes 17 and 23 exclude all six cases for 2. Primes 19 and 41 exclude all eight for 3. The index is therefore one. The companion proof in the parent benchmark treats 53295337.a1 separately. [Cremona curve table and field descriptions](https://johncremona.github.io/ecdata/)
