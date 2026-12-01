# The geometric three-cochain and the total norm

The shared scalar \(C=N_\sigma c_x=N_\tau c_y\) gives a weaker arithmetic target than either prescribed partial norm. An explicit \(\lambda\in M^\times\) with \(N_{M/K}\lambda=C\) supplies a primitive for the geometric three-cochain after the correction below. A global preimage and the evaluation of the local two-cocycles remain open.

Use the \(\sigma\)-first periodic tensor resolution and the formula for \(d(h,\lambda,k)\) in the [cochain calculation](../split_algebra/reciprocity-cochains.md). Here \(\tau\) permutes the edges \(A_i\) of the first torsor and \(\sigma\) permutes the edges \(B_j\) of the second. Put \(A=A_0,\ B=B_0\). The group is their direct product, and each cyclic sum of edges is \(O\). Use \(F_X,F_Y\) with zeros at \(-A_i,-B_j\) and leading term \(t^{-5}\), where \(t=-X/Y\). Then \(c_x=1/F_X(B)\) and \(c_y=1/F_Y(A)\).

## Moving the correspondence away from the supports

Write \(m(P,Q)=P+Q\) on the Jacobian \(E\). Choose \(u=(k-Y)/(X-h)\) so that its finite zeros and poles are simple and avoid the points \(A_i,B_j,A_i+B_j\) and each other. There are only finitely many excluded values or algebraic conditions, so \(h,k\) can be chosen over the infinite field \(K\). At \(O\) the function \(u\) has a simple pole of leading coefficient one. Put \(L=[O]+\operatorname{div}u\), a degree-one divisor supported away from \(O\), and use the correspondence \(D=m^*L\). On \(B\mapsto[B]-[O]\), its induced map into \(\operatorname{Pic}^0(E)\) sends \(B\) to \([-B]-[O]\): each summand \([Z]\) in \(L\) contributes \([Z-B]-[Z]\), and \(\deg L=1\). Thus its local-invariant sum computes the **negative** of the ordered pairing using the identification \(B\mapsto[B]-[O]\) in the covering computation. In Poonen–Stoll's notation this correspondence induces their positive polarization \(\phi_{[O]}(B)=t_B^*[O]-[O]\). [Poonen–Stoll, §§2, 12.1 and Proposition 33](https://arxiv.org/pdf/math/9911267#page=35) · [Fisher, §§4–5](https://arxiv.org/pdf/2208.14977#page=7)

Lift the first cocycle at \(\tau^i\sigma^j\) to \(a=\sum_{l<i}([A_l]-[O])\), using \(0\le i,j<5\), and lift the second to \(a'=\sum_{l<j}([B_l]-[O])\). The coboundary \(da\) is zero unless the \(\tau\)-exponents carry, in which case it equals \(\operatorname{div} f_X\) for \(f_X(Z)=F_X(-Z)\). The same description holds for \(da'\) with \(\sigma,f_Y\). The moved correspondence makes all the required evaluations well-defined.

For \(B=B_0\), put \(\Phi_B(Z)=f_X(Z-B)/f_X(Z)\). Pairing \(\operatorname{div}f_X\) against \([B]-[O]\) using \(D\) evaluates \(\Phi_B\) on \(L\). Its divisor is
\[
 \operatorname{div}\Phi_B=\sum_i([A_i+B]-[A_i])-5[B]+5[O].
\]
At \(O\), \(f_X\sim-t^{-5}\), so \(\Phi_B\sim-F_X(B)t^5\). The tame symbol of \((\Phi_B,u)\) there is \(1/F_X(B)\), including the sign \((-1)^{-5}\). Weil reciprocity now gives, for \(w=u(A+B)/(u(A)u(B))\),
\[
 \Phi_B(L)=F_X(B)\frac{\prod_i u(A_i+B)}{u(B)^5\prod_i u(A_i)}
          = F_X(B)\,N_\tau w .
\]
Interchanging the roles of the edges gives \(\Phi_A(L)=F_Y(A)N_\sigma w\). Both formulas apply to every conjugate input. GP tested the ten identities from each pair of five-cycles for two distinct moved divisors at each of three split primes on each curve, 120 evaluations in total. [GP implementation](moved.gp) · [Values of both evaluations and correction factors](moved.json)

## The signed coboundary

Use the normalized bar comparison \(e_1\mapsto[g]\), \(e_2\mapsto\sum_{j=0}^4[g^j\mid g]\) on each periodic factor, followed by the signed shuffle for the direct product. The degree-three cochain is \(da\cup a'-a\cup da'\). Its pure components vanish. In bidegree \((2,1)\) only the ordering \(\tau,\sigma^j,\sigma\) contributes, at \(j=4\). Its shuffle sign is \(+1\) and the second cup product is subtracted. The action of \(\tau\) fixes \(f_Y\). In bidegree \((1,2)\) only \(\tau^j,\tau,\sigma\) contributes, at \(j=4\). Its shuffle and cup-product signs are both \(+1\), and the first two elements multiply to the identity. Hence, in descending \(\sigma\)-degree, the pulled-back geometric three-cochain is
\[
 (1,c_y/N_\sigma w,\ c_x^{-1}N_\tau w,1)
   =(1,c_y,c_x^{-1},1)\,d(1,w^{-1},1).
\]
For a total norm witness the two cyclic Hilbert–90 calculations give a primitive \((h,\lambda,k')\) of the scalar cochain. The geometric primitive on this resolution is therefore \((h,\lambda/w,k')\). This comparison supplies the correction left open in the earlier algebraic note. In using a different resolution for the local calculation one must transport both the primitive and the geometric local terms along the comparison. Poonen–Stoll's local formula still requires local trivializations and invariant evaluation. For the ordered rows (11,5) over the degree-48 field, converting the sum for this moved correspondence back to the marked rational pairing uses \(-48^{-1}=-2\bmod5\). This sign is specific to the moved correspondence and the stated identification of \(\operatorname{Pic}^0\).
