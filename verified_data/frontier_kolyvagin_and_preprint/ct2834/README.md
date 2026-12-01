# The Cassels–Tate square on Fisher's marked pair for 2834d1

Let \(F=2834\mathrm c1=[1,0,0,-607,5721]\), \(P=(-10,109)\), \(Q=(-28,45)\), and \(E=2834\mathrm d1=[1,-1,1,-8109,-279017]\). Let \(\phi:F[5]\to E[5]\) be Fisher's indirect congruence and \(V_1,V_2\) the images of the Kummer classes of \(P,Q\). Write \(\langle V_1,V_2\rangle_{\rm CT}=t/5\) in \(\mathbf Q/\mathbf Z\). The independent cyclotomic computation gives **\(t^2=1\) in \(\mathbf F_5\)**. The sign of \(t\) depends on the marking. For example, multiplying \(\phi\) by two negates \(t\) and preserves its square. The comparison with the earlier tame prediction takes place after the computation. [Fisher, Example 6.7](https://www.dpmms.cam.ac.uk/~taf1000/papers/invenqI.pdf#page=20) · [Marked Selmer classes and independence](../../frontier_calibration_and_iwasawa/calibration/README.md)

## Ordinary measure and visible height

Write \(\Lambda=\mathbf Z_5[[T]]\), \(T=\gamma-1\), \(\chi_{\rm cyc}(\gamma)=6\) on the pro-5 quotient. Let \(L(T)=\sum c_jT^j\) be the trivial branch of the ordinary 5-adic \(L\)-function of \(E\). PARI's exact plus symbol at zero gives \(L(E,1)/\Omega=25\). Here the positive and full real periods coincide. The unit root \(\alpha\) satisfies \(\alpha\equiv a_5=2\pmod5\), hence \(c_0/25=(1-\alpha^{-1})^2\cdot25/25=4\bmod5\). For each unit \(u\) modulo 25 taken up to sign, the disk mass is formed from the two signed-equal cusp terms and their parents,
\[
 2\big(\alpha^{-2}[u/25]^+ -\alpha^{-3}[u/5]^+\big).
\]
Collect by \(u^4=6^{4j}\bmod25\). For \(j=0,\ldots,4\) the sums are \((4,2,4,0,0)\bmod5\). The coefficient of \(T^i\) is their binomial moment for \(i<5\) because \((1+T)^5-1=T^5\bmod5\). This gives \((c_0,c_1,c_2,c_3,c_4)\equiv(0,0,4,0,0)\). [Fresh GP output](vertical.txt)

In the basis \(P,Q\) the ordinary height matrix divided by \(\log_5 6\) is \(\left(\begin{smallmatrix}556&364\\364&250\end{smallmatrix}\right)\bmod625\). Its determinant is \(254\equiv4\bmod5\). GP obtained these values at two input precisions. An independent exact-rational check multiplies \(P,Q,P+Q\) by \(m=36\), which clears component groups of orders \(12,2,1\) and the reduction of order 9 at 5. For \(U=mP\), put \(t_U=-x(U)/y(U)\), \(d_U^2=\operatorname{den}(x(U))\). The bilinear self-height in \(\gamma\)-coordinates is, up to the common orientation sign,
\[
 \frac{2}{m^2}\frac{\log_5(d_U/\sigma(t_U))}{\log_5 6}.
\]
Integrality of the canonical sigma series and \(\sigma(t)/t=1+a_1t/2+O(t^2)\) give the unit in the logarithm modulo 25. For a 5-adic unit \(u\), \(\log_5 u/\log_5 6\equiv ((u^4-1)/5)/4\bmod5\). Polarization gives \(\left(\begin{smallmatrix}1&4\\4&0\end{smallmatrix}\right)\bmod5\). The factor 2 is the one relating the diagonal of the bilinear height to the quadratic sigma height. Besser's comparison and the ordinary unit-root splitting identify this bilinear height on rational Kummer classes with the cohomological one. [Python rational check](verify.py) · [Mazur–Stein–Tate, §§2.6–2.8](https://www.wstein.org/papers/pheight/pheight.pdf#page=10) · [Besser, Theorem 1.1](https://arxiv.org/abs/math/0209006) · [Balakrishnan–Besser, Corollaries 4.2–4.3](https://arxiv.org/pdf/1201.6016#page=10)

## Why the two coefficients determine a CT square

1. Both curves satisfy Mazur–Rubin, Corollary 7.13, over \(\mathbf Q\). The discriminant valuations at \(2,13,109\) are respectively \(1,1,3\) on \(E\) and \(12,2,1\) on \(F\). Both are good ordinary at 5, with \(a_5\equiv2\). The local component products are 1 and 24. Their principal polarizations identify their two-term Selmer complexes with skew-Hermitian presentations. Let \(M\) be the minimal matrix of \(E\), in source coordinates lifting \(V_1,V_2\) and target coordinates dual under the Weil pairing. Its size is the residual Selmer dimension, two. The rational rank is zero and \(\Sha(E)[5^\infty]\simeq(\mathbf Z/5)^2\). Thus \(M(0)=5A\) with \(A\) integral alternating and invertible. [Mazur–Rubin, Theorems 7.5, 7.7 and Corollary 7.13](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=23) · [Prior Selmer and ordinary order computations](../../../synthesis/preprint_claude_audit.md)

2. The specialization modulo \((5,T^2)\) is functorial in the residual representation here. In the Selmer mapping cone use the cyclotomic deformation of \(E[5]\), the ordinary inertia-cyclotomic line at 5, and unramified local complexes away from 5. At 5 the ordinary quotient has Frobenius \(2\ne1\) and the inertia characters on the ordinary line and quotient are distinct, so \(\phi\) respects that line. At every bad prime the Tate curve over the unramified quadratic extension has nontrivial residual monodromy, since \(5\nmid v_\ell\Delta\). Hence reduction of integral inertia invariants is the full residual inertia-invariant line. The cyclotomic deformation is unramified at these primes. At all other finite primes away from 5 unramified reduction commutes with invariants as well. Thus termwise reduction of the integral local data gives the same residual Selmer complex and its first cyclotomic deformation under \(\phi\). The global and local cochains commute with these coefficient quotients (continuous cochains lift along quotient maps with continuous sections on underlying coefficients). Cup product followed by the local/global trace scales by the Weil multiplier \(d\) of \(\phi\) and the connecting homomorphism is natural. In particular the coefficient \(B=[T]M\bmod5\) pairs classes by the transferred first Bockstein form; in the marked basis \(B=\pm d\,H_F\bmod5\). We use only its determinant \(d^2\det H_F=4\cdot4=1\). [Nekovář, §§6.1, 7.1.2, 11.1 and 11.3](https://www.numdam.org/item/AST_2006__310__R1_0.pdf) · [Mazur–Rubin, derived cup product (7.7)](https://www.math.uci.edu/~krubin/preprints/organization.pdf#page=25)

3. To check which matrix measures CT, a residual source class \(x\) maps to the torsion cokernel by \(x\mapsto M(0)\tilde x/5=A\tilde x\). This is the connecting homomorphism for division by 5. On the cokernel, the linking form uses \(M(0)^{-1}\) modulo integers. Substituting \(A\tilde x,A\tilde y\) into it gives \(\pm \tilde x^{\,t}A\tilde y/5\). Equivalently the order-5 Bockstein paired with a second residual class is the first graded CT form. This is the induced classical pairing under Mazur–Rubin Theorem 7.7(iii), using the Kummer map from the marked classes. Nekovář compares the connecting classes of the discrete Selmer cocycles with the torsion cup product in Proposition 10.8.7, fixing this identification up to sign. It follows that \(t^2=\det A\bmod5\). [Nekovář, §§10.8.3–10.8.7](https://www.numdam.org/item/AST_2006__310__R1_0.pdf)

4. The characteristic ideal of the ordinary dual Selmer group is generated by \(\det M\). Integral Kato divisibility gives \(L=u\det M\) with \(u\in\Lambda\). To check full image, the Frobenius polynomial at 3 has discriminant \(2\bmod5\); it is irreducible over \(\mathbf F_5\). Type \(I_1\) at 2 supplies a transvection by Tate uniformization. Its conjugates generate \(\mathrm{SL}_2(\mathbf F_5)\), since irreducibility supplies a second fixed line, and cyclotomic determinants are surjective. Surjectivity lifts at \(5\). Now \(v_5(\det M(0))=2=v_5(c_0)\); hence \(u(0)\) is a unit. The two leading terms of the **same** series give
\[
  c_0/25\equiv u(0)\det A,\qquad
  c_2\equiv u(0)\det B\pmod5.
\]
The second equality uses that every matrix entry modulo 5 is a multiple of \(T\). Dividing eliminates the unknown unit and gives \(t^2=4\cdot1/4=1\). This proof uses Kato divisibility and the classical comparison of the two derived pairings. Its inputs are independent of the horizontal calibration formula. [Stein–Wuthrich, Proposition 7.2 and Theorem 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22)

## Replay

From this directory, run the following with Python and an existing PARI/GP binary. Each GP invocation has a hard 75-second deadline.

~~~text
python -B run.py /path/to/gp
python -B verify.py
~~~
