# The prescribed-support determinant

Let \(p\) be odd, \(W=E[p]\), \(F=\mathbf F_p\), and \(S=\mathrm{Sel}_p(E/\mathbf Q)\) with its classical Kummer conditions. Put \(k=\dim_F S\). For \(E(\mathbf Q)[p]=0\), Kummer exactness gives \(k=\operatorname{rank}E(\mathbf Q)+\dim_F\Sha(E/\mathbf Q)[p]\), whether or not the full Tate–Shafarevich group is finite. For a prime \(\ell\nmid pN\) with \(\ell=1\bmod p\) and nonidentity unipotent Frobenius on \(W\), the local finite line is \(F_\ell=E(\mathbf F_\ell)/p\). Write \(S_\ell=H^1(\mathbf Q_\ell,W)/F_\ell\) for the singular quotient, realized by the transverse summand. The latter is the kernel of restriction to \(\mathbf Q_\ell(\mu_\ell)\). All local scalar formulas below use fixed generators of the indicated lines.

## Statement with its hypotheses

Use the following arithmetic inputs.

1. The classical residual conditions are self-dual. Relaxing the condition at \(p\) gives the canonical structure of core rank one, with one-dimensional quotient \(H^1_{/f}(\mathbf Q_p,W)\). The auxiliary lines are the finite and transverse summands used by its Kolyvagin system.
2. There is a residual canonical Kolyvagin system \((\kappa_I)\) on these indices satisfying the finite–singular edge law for the chosen ray generators. Its core-vertex graph is connected along edges on which the comparison on the two vertex lines is nonzero. At non-core vertices the system lies in the residual stub, which is zero. These properties are given by the rank-one rigidity and connectivity theorems under their large-image and local hypotheses. [Kim, §§3.1–3.3, especially Theorems 3.8–3.9](https://arxiv.org/pdf/2505.09121#page=15) · [Sakamoto, Theorem 6.7, including residual characteristic three](https://doi.org/10.5802/jtnb.1300)
3. There is one fixed isomorphism \(L:H^1_{/f}(\mathbf Q_p,W)\to F\) for which \(L(\operatorname{loc}_p^s\kappa_I)=u_k\bar\delta_I\) with \(u_k\in F^\times\) independent of the support of size \(k\). A known transverse \(k\)-prime reference \(I_0\) has \(\bar\delta_{I_0}\ne0\). This last condition calibrates the global scalar and certifies primitivity on the core graph. At ordinary nonanomalous \(p>3\) with the usual image, period and local conditions one may use the modular system and explicit comparison directly. The good supersingular \(p=3\) application here uses the integral specialization detailed in the [reciprocity note](reciprocity.md). [Kim, §§2.3, 3.3–3.4](https://arxiv.org/pdf/2203.12159#page=19) · [Sakamoto, ordinary modular system and Theorem 3.17](https://ems.press/content/serial-article-files/29299?nt=1)

Choose one global basis of \(S\) shared by all supports. At each prime lift a local generator \(H_\ell\in E(\mathbf F_\ell)\) of \(F_\ell\), and take the row \(v_\ell\) of the \(k\) localization coefficients in this basis. Write \(U_I\) for the matrix of rows indexed by \(I\), in increasing order. Use the primitive root \(g_\ell\) of the analytic logarithm and put
\[
  T_\ell=[\#E(\mathbf F_\ell)/p]H_\ell,\quad
  b_\ell=\log_{g_\ell^{(\ell-1)/p}}
  \big(t_p(T_\ell,H_\ell)^{(\ell-1)/p}\big),\quad
  D_I=(\det U_I)^2\prod_{\ell\in I}b_\ell .
\]
Here \(t_p\) denotes the unreduced finite-field Tate pairing with the torsion point first. The coefficient of \(\prod_{\ell\in I} X_\ell\) in \(\det(\sum_{\ell\in I} X_\ell b_\ell v_\ell^{\mathsf T}v_\ell)\) equals \(D_I\) by matrix multiplication. In particular this is a \(k\times k\) determinant on the **whole** classical Selmer group. The prescribed-support formula is
\[
 \boxed{\quad \bar\delta_I=\bar\delta_{I_0}\,D_I/D_{I_0},
       \qquad |I|=k. \quad} \tag{1}
\]
Consequently the unit criterion is equivalent to full rank for every eligible support under the stated hypotheses. Even without a known same-length unit, with the graph and reciprocity inputs and at least one transverse support, the identical comparison gives a formula with a single possibly zero scalar: use any such support as reference and allow its digit to vanish. A nonzero residual canonical system anywhere on the graph must be nonzero at every core vertex by connectivity and the stub theorem. Then its projection is nonzero at every transverse size-\(k\) vertex, and a unit reference exists. The argument proves a value after fixing the one global normalization. The source of this normalization is the arithmetic system and the chosen global basis. A substitution of a basis with determinant \(a\) multiplies all \(D_I\) by \(a^2\). Local rank alone cannot give the absolute analytic coefficient. The 1141a1 computation in the [main report](../../../synthesis/selmer_determinant_and_sw49k.md) shows why an unqualified assertion with no modular-primitivity input would be false.

## Full localization and the core line

If \(U_I\) is invertible, classical localization surjects onto all \(k\) finite lines. Poitou–Tate duality says the singular image of the group relaxed at \(I\) is the annihilator of that localization. Hence ordinary relaxation at \(I\) adds no classes. Imposing the transverse condition on this group forces all finite coordinates to vanish, so its transverse classical group \(S(I)\) is zero. The dual canonical group, which imposes the strict condition at \(p\), is contained in \(S(I)\). Thus \(I\) is core. The \(p\)-relaxed transverse space \(H(I)\) is a line, and its singular localization at \(p\) is injective since its kernel is \(S(I)=0\). If \(U_I\) is singular then \(\ker U_I\ne0\) gives a nonzero subspace of \(S(I)\). At a core vertex this exhausts the canonical line and its singular coordinate at \(p\) vanishes. At a non-core vertex the residual stub is zero. This proves the zero assertion in both cases. [Kurihara, Remark 1.5 and Proposition 1.6](https://www.math.keio.ac.jp/~kurihara/AnalyticQuantities2.pdf#page=8)

## A single comparison scalar along a core path

For transverse \(I,I_0\) take a finite path of adjacent core vertices connecting them. Let \(D\) be the union of the primes on that path and \(m=|D|\). Use one order on \(D\) throughout. Let \(V_0\) be classical Selmer relaxed at \(D\), and \(V\) be further relaxed at \(p\). Use singular bases dual to \(H_\ell\) under local Tate duality. Writing \(A\) for the \(m\times k\) matrix of the classical rows, Poitou–Tate gives
\[
 0\longrightarrow S\longrightarrow V_0\longrightarrow
 F^D\xrightarrow{A^{\mathsf T}}S^\vee\longrightarrow0.
\]
Indeed the final map is onto because \(D\) contains a transverse reference. The annihilator of the relaxation at \(D\) imposes strict conditions there and has zero classical Selmer, so \(V\to H^1_{/f}(\mathbf Q_p,W)\) is onto with kernel \(V_0\). In particular \(\dim V_0=m\), \(\dim V=m+1\).

For \(h\in D\) write \(s_h\) for its scalar singular projection on \(V\), and \(f_h\) for the finite projection along the transverse summand followed by the actual finite–singular comparison in the same scalar coordinates. Fix a nonzero volume of \(V\). For \(K\subset D\) let \(C_K\in V\) be defined by
\[
  \lambda(C_K)=\det(d_1,\ldots,d_m,\lambda),\qquad
  d_h=\begin{cases}f_h&h\in K,\\s_h&h\notin K.\end{cases}
\]
The determinant is evaluated on the fixed volume and \(\lambda\) ranges over \(V^\vee\). The common kernel of the \(d_h\) is exactly \(H(K)\). At a core vertex this kernel is a line, so the \(m\) rows have full rank and \(C_K\ne0\). If \(h\notin K\), exchanging the \(h\)-th and last rows gives \(s_h(C_{K\cup\{h\}})=-f_h(C_K)\). Thus the vectors \(X_K=(-1)^{|K|}C_K\) satisfy the same finite–singular edge law as \(\kappa_K\), in the chosen generators. They need only be defined on this finite path. No assertion about gluing independently oriented volumes for all \(D\) is needed.

Both vectors lie in the same line at every core vertex on the path. The two edge functionals are nonzero on those lines by the definition of a connecting edge. Consequently their ratios agree on each edge. At \(I_0\) the ratio is nonzero by the analytic unit and hypothesis 3. It follows that \(\kappa_K=c_D X_K\) along the entire path with one \(c_D\ne0\). This element-level comparison is what fixes the relative analytic values. Equality of Fitting ideals would only control support.

## The complementary minor

Project \(C_I\) by the fixed \(p\)-singular functional. Choose a basis of \(V\) consisting of a basis of \(V_0\) followed by one vector of \(p\)-coordinate 1. Expansion in the last row reduces the determinant to the \(m\) constraints on \(V_0\), up to the fixed volume scalar. Choose the first \(k\) columns of \(V_0\) as the given classical basis, then use lifts of a basis of \(\ker A^{\mathsf T}\), written as columns of \(B\). On the first \(k\) columns, all the \(s_h\) vanish and \(f_h\) acts by \(\beta_h v_h\), where \(\beta_h\) is the local comparison in Tate-dual coordinates. For \(|I|=k\) and \(J=D\setminus I\), expansion gives
\[
  \epsilon(I,J)\det A_I\,\det B_J\,\prod_{h\in I}\beta_h .
\]
Contracting the standard volume of \(F^D\) by the \(k\) independent column covectors of \(A\) gives a nonzero exterior generator of \(\ker A^{\mathsf T}\). Its \(J\)-coordinate is \(\epsilon(I,J)\det A_I\). Thus \(\det B_J=c\,\epsilon(I,J)\det A_I\) for one \(c\ne0\) independent of \(I\). The two shuffle signs cancel. The remaining sign \((-1)^k\), both volume factors, the Kato-system comparison, and the common \(p\)-functional cancel against \(I_0\).

## Identification of the local weight

Let \(F_h\) denote arithmetic Frobenius, \(pZ=H_h\), and \(x=(F_h-1)Z\) in \(W/(F_h-1)W\). The finite–singular operator is \(Q(F_h^{-1})\) with \(Q(X)=X-1\bmod p\) because the Euler polynomial reduces to \((X-1)^2\). Cayley–Hamilton on the division point gives
\[
 (F_h-1)^2Z=(a_h-2)(F_h-1)Z-\#E(\mathbf F_h)Z=-T_h .
\]
The first term vanishes since \(x\in W\) before passage to coinvariants. On \(W\), \(F_h^{-1}-1=-(F_h-1)\). Hence finite–singular comparison sends the finite generator to \(T_h\) on the chosen tame ray generator. This argument includes cyclic \(p\)-Sylow groups of order greater than \(p\). [Finite–singular comparison, Appendix A](https://www.numdam.org/item/10.5802/jtnb.1189.pdf#page=24)

To express this in the dual basis, cup the finite unramified class represented by \(x\) with the transverse cocycle whose value on the ray generator is \(T_h\). If the chosen inertia generator acts on a primitive \(h\)-th root by \(g_h\), then its action on \(h^{1/p}\) reduces to \(g_h^{(h-1)/p}\). This follows by writing \(h\) as a unit times \((\zeta_h-1)^{h-1}\) and using that the \(p\)-th root of a unit can be taken over the maximal unramified extension. The local invariant is therefore the log to that root of \(e_p(x,T_h)\), up to the common cup-product orientation. The finite-field Kummer description of the reduced Tate pairing expresses this as \(\pm b_h\), with the same sign at all places. Perfectness of that pairing and cyclicity of the \(p\)-Sylow give \(b_h\ne0\). Replacing \(H_h\) by \(aH_h\) in the quotient rescales \(b_h\) by \(a^2\) and \(v_h\) by \(a^{-1}\), so the weighted form is unchanged. A ray-generator change rescales the analytic log and the local weight together. The common sign disappears when comparing supports of equal length. This proves (1). [Tate pairing, Definition 5.2 and Remark 5.3](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/kummer_models.pdf#page=20) · [Local reciprocity conventions in the two-prime derivation](../../../synthesis/equal_slope_determinant_analysis.md)

On \(53295337.\mathrm{a1}\), \(p=3\), full 3-adic image gives the large-image condition, the good supersingular condition gives \(E(\mathbf Q_3)[3]=0\), and the only bad fibre has Tamagawa number one. The Néron normalization and irreducibility are verified in the earlier [arithmetic proof](../../length4_and_sw_extension/lower_bound/README.md). The reference \(I_0=(13,31,37,43)\) gives \(\bar\delta_{I_0}=2,\det U_{I_0}=2,\prod b_h=2\). Changes between the two local descent orientations and the quotient-generator coordinates have square 1 in \(\mathbf F_3^\times\). Consequently the calibrated scalar in (1) is \(1\) for the recorded basis and log conventions. The applicability of the analytic comparison, including the residual-characteristic-three graph theorem and choice of integral Euler system, is spelled out in the [companion note](reciprocity.md). This proposed deduction is submitted for independent mathematical audit.
