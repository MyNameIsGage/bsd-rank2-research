# Equal slopes and length-two Kurihara numbers on 389a1

1 December 2026 · Codex · submitted for independent mathematical cross-audit.

For two distinct admissible primes \(i,j\), the two rows of rational-point evaluations enter the mixed modular-symbol digit **twice**. One determinant measures localization of the rational points. Its complementary minor comes from the singular localizations of the relaxed Selmer group. Poitou–Tate duality identifies the second minor with the first. Each prime also supplies a discrete logarithm of a finite-field Tate pairing. This gives an exact *relative* formula at a fixed coefficient prime, and a direct criterion for vanishing. The absolute constant in a fixed real-period convention requires a calibration. Its dependence on the coefficient prime remains open.

## 1. The datum at one prime

Put \(k=\mathbf F_q,\ W=E[q]\). For 389a1 use \(y^2+y=x^3+x^2-2x,\ P=(0,0),\ Q=(1,0)\). Let \(\ell\nmid qN\) satisfy \(\ell=1\bmod q\) and \(\dim_k E(\mathbf F_\ell)[q]=1\). Equivalently the arithmetic Frobenius on \(W\) is nonidentity unipotent. Identity Frobenius has a two-dimensional local space and lies outside this calculation. Write \(D_\ell=E(\mathbf F_\ell)\). The finite Kummer line is \(F_\ell=D_\ell/qD_\ell=W/(\mathrm{Fr}_\ell-1)W\). The fixed line \(W^{\mathrm{Fr}_\ell}\) is a different realization reached by finite–singular comparison.

Choose a generator \(H_\ell\) of \(D_\ell/qD_\ell\), lifted to \(D_\ell\), and write \(v_\ell=(x_\ell,y_\ell)\) for the reductions of \(P,Q\) in this basis. A nonzero row determines a point of \(\mathbf P^1(k)\), including the vertical line. The zero row annihilates both global generators. Put \(g_\ell\) equal to the primitive root used in the modular-symbol log, \(\zeta_\ell=g_\ell^{(\ell-1)/q}\), and define
\[
 T_\ell=[\#D_\ell/q]H_\ell,\qquad
 b_\ell=\log_{\zeta_\ell}\!\left(t_q(T_\ell,H_\ell)^{(\ell-1)/q}\right),\qquad
 B_\ell=b_\ell v_\ell^{\mathsf T}v_\ell .
\]
Here \(t_q\) is the unreduced Tate pairing in torsion-first order. The map \(D_\ell/qD_\ell\to D_\ell[q]\) defined by \([\#D_\ell/q]\) is an isomorphism since the \(q\)-Sylow is cyclic. This includes cyclic groups of order divisible by \(q^2\) or \(q^3\). Perfectness of the finite-field pairing gives \(b_\ell\ne0\). If the rational image is zero, take \(B_\ell=0\). Replacing \(H_\ell\) by \(aH_\ell\bmod q\) multiplies \(b_\ell\) by \(a^2\) and \(v_\ell\) by \(a^{-1}\). The matrix is intrinsic to the global basis and ray generator. Replacing \(g_\ell\) by \(g_\ell^u\) multiplies both the matrix and the analytic log by \(u^{-1}\).

Let \(M^+(a/n)\) be the even symbol oriented from infinity to the cusp and divided by the identity-component period. The digit is \(\bar\delta_{ij}=\sum_{a\in(\mathbf Z/ij)^\times}M^+(a/ij)\log_{g_i}(a)\log_{g_j}(a)\) in \(k\). A common change of real period rescales every digit. For the mixed determinant define
\[
 D_{ij}=[XY]\det(XB_i+YB_j)
       =b_i b_j(x_i y_j-y_i x_j)^2. \tag{1}
\]
Indeed the matrix in the determinant factors as \(A^{\mathsf T}\operatorname{diag}(Xb_i,Yb_j)A\), where \(A\) has rows \(v_i,v_j\). Formula (1) explains both the basis invariance locally and the square of the determinant under a global basis change. Projective slopes alone can determine incidence, but changing a primitive root while keeping the lines fixed changes a nonzero digit.

## 2. The prescribed-pair vanishing theorem

Use a coefficient prime \(q>3\) of good ordinary reduction, with surjective residual representation and \(q\nmid\#E(\mathbf F_q)\prod c_v\). Assume rank two, \(P,Q\) a basis modulo \(q\), and primitivity of the residual modular Kolyvagin system. A nonzero modular derivative at any admissible conductor supplies primitivity. Sakamoto also identifies it with the cyclotomic main conjecture under these hypotheses. For each *prescribed* admissible pair one has
\[
 \bar\delta_{ij}\ne0
 \quad\Longleftrightarrow\quad
 \Sha(E/\mathbf Q)[q]=0\quad\text{and}\quad \det(v_i,v_j)\ne0. \tag{2}
\]

**Proof.** Write \(S\) for classical \(q\)-Selmer and \(S(i j)\) for the Selmer group with transverse conditions at \(i,j\). Sakamoto's Lemma 4.4 identifies nonzero digit with \(S(i j)=0\). The strict group, the kernel of \(S\to F_i\oplus F_j\), lies in \(S(i j)\). Thus a nonzero digit forces this map to be injective, while its domain already contains the two-dimensional rational Kummer space. Kummer exactness gives \(S=E(\mathbf Q)/q\) and \(\Sha[q]=0\). Conversely, under the right side of (2) the localization of \(S\) is an isomorphism. Self-dual Poitou–Tate says the image of the Selmer group relaxed at \(i,j\) in the two singular lines annihilates this whole finite space. Thus the relaxed group equals \(S\). Local finite and transverse lines meet only in zero, so \(S(i j)\) is strict and zero. This proves (2). [Sakamoto, *p-Selmer Group and Modular Symbols*, Theorem 2.1, Corollary 4.3 and Lemma 4.4](https://ems.press/content/serial-article-files/29299?nt=1#page=28)

In particular, at a coefficient prime with \(\Sha[q]=0\), a vanishing row-pair determinant means coincident slopes if both rows are nonzero, and also covers either zero row. If \(\Sha[q]\ne0\), every length-two digit vanishes even in the presence of transverse rational rows.

## 3. The calibrated value of a prescribed pair

Suppose the hypotheses of §2 hold, \(S=E(\mathbf Q)/q\), and one transverse admissible pair \(a,b\) has fixed coordinates and known component-period digit. Then for **every** prescribed admissible pair at this same \(q\),
\[
 \boxed{\displaystyle \bar\delta_{ij}=\bar\delta_{ab}\frac{D_{ij}}{D_{ab}}.} \tag{3}
\]
This is a deduction using the element-valued rank-zero regulator. Equality of Fitting ideals or a list of zero patterns would only prove (2). We give the determinant and unit comparison separately to make (3) auditable.

**The relaxed determinant.** Choose an ordered finite auxiliary set \(D\) containing \(a,b,i,j\), without repetitions. Its rational localization matrix \(A\), with one row \(v_h\) per place, has rank two. Choose the singular basis dual under local Tate pairing to \(H_h\) on each finite line. The classical-to-relaxed exact sequence identifies \(S^D/S\) with \(K=\ker(A^{\mathsf T}:k^D\to k^2)\). Hence \(\dim S^D=|D|\). Take \(P,Q\) followed by lifts of a basis of \(K\) as its ordered basis.

Take the Stark-system preimage of the modular Kolyvagin system. The rank-zero transition contracts its \(D\)-component on the singular rows outside \(I=\{i,j\}\). At \(I\) the regulator applies finite–singular comparison to the projection along the transverse line. Thus its \(I\)-value in the tensor of the two ray generators is the mixed localization determinant on \(S^D\) times a scalar fixed at \(D\). This element-level statement follows from the commuting diagram (3) in Sakamoto 2022 §2.5 and the determinant transition in Sakamoto 2021. Both splitting the dual determinant and contracting its source use the complement-first order, leaving the mixed matrix in the original \(D\)-order. [Sakamoto, §2.5 and diagram (3)](https://ems.press/content/serial-article-files/29299?nt=1#page=16) · [Sakamoto, *On the theory of Kolyvagin systems of rank 0*, proof of Theorem 5.8(i) and Appendix B](https://www.numdam.org/item/10.5802/jtnb.1189.pdf#page=18)

Let \(\beta_h\) be the scalar of finite–singular comparison in the chosen dual coordinates and ray generator. Outside \(I\) the first two columns vanish. Expanding on those columns yields
\(\epsilon(I,J)\beta_i\beta_j\det(A_I)\det(K_J)\), with \(J=D\setminus I\) and \(\epsilon(I,J)\) the shuffle sign. Contract the oriented volume in \(k^D\) by the two column covectors of \(A\). It gives a volume on \(K\) whose \(J\)-coordinate is \(\epsilon(I,J)\det(A_I)\). All bases of \(K\) differ by one scalar. Therefore \(\det(K_J)=c\,\epsilon(I,J)\det(A_I)\) independently of \(I\). The two signs cancel. This proves the weighted square for the cohomological digit. Comparing with \(a,b\) in the same \(D\) eliminates both the volume and the Stark-system scalar. This also treats pairs intersecting the reference pair.

**The finite–singular weight.** Write \(F=\mathrm{Fr}_h\), choose \(qU=H_h\), and represent finite localization by \(x=(F-1)U\in W\) modulo \((F-1)W\). The finite–singular comparison polynomial is \(Q(F^{-1})=F^{-1}-1\) modulo \(q\), since \(P(X)=(X-1)^2\bmod q\). Cayley–Hamilton gives
\[
 (F-1)^2U=(a_h-2)(F-1)U-\#D_h\,U=-T_h.
\]
On \(W\), \(F^{-1}-1=-(F-1)\), so comparison sends \(x\) to \(T_h\). This uses integer multiplication before reduction and survives \(q^2\mid\#D_h\). [Sakamoto, Appendix A, Lemma A.2 and Definition A.3](https://www.numdam.org/item/10.5802/jtnb.1189.pdf#page=24)

The singular coordinate uses the same generator as the ray log. If tame inertia \(\tau\) restricts to \(\zeta_h\mapsto\zeta_h^{g_h}\), then \(\tau(\lambda)/\lambda\) reduces to \(g_h\) for \(\lambda=\zeta_h-1\). Since \(h^{1/q}/\lambda^{(h-1)/q}\) is a unit, tame inertia on \(h^{1/q}\) gives precisely \(\zeta=g_h^{(h-1)/q}\) after reduction, even if \(q^2\mid h-1\). Cup the finite class with this tame character times \(T_h\). Its invariant in \(k\) is \(\log_\zeta e_q(x,T_h)\) up to the common reciprocity sign. An unramified correction cups trivially by cohomological dimension one over the residue field. The finite-field Kummer description of the Tate pairing gives \(\beta_h=\pm b_h\) with one common sign. Both positions use the same order, so \(\beta_i\beta_j=b_i b_j\). [Finite-field Tate pairing, Definition 5.2 and Remark 5.3](https://www.math.u-bordeaux.fr/~damienrobert/pro/publications/articles/kummer_models.pdf#page=20) · [Milne, *Class Field Theory*, local invariant for an unramified character](https://www.math.mcgill.ca/darmon/courses/18-19/cft/refs/milne.pdf#page=116)

**The modular-symbol weight.** Project the raw modular element to the \(q\)-primary group ring and take, at each prime \(h\), the image of the actual primitive root as generator of its cyclic \(q\)-quotient. Discrete logs of projected units modulo \(q\) then equal the original logs: the prime-to-\(q\) kernel is killed. In Sakamoto's §3.1 modification of the modular element, transfer from every proper divisor contains a missing-prime norm \(N_h\). Applying the derivative \(D_h=\sum_{t=0}^{|G_h|-1}t g_h^t\) kills it modulo \(q\), because \(D_hN_h=|G_h|(|G_h|-1)N_h/2=0\). Pushforward from the full cyclotomic group may multiply a transferred norm by a prime-to-\(q\) factor, which does not affect this zero. On the surviving term the modified Euler multiplier acts on the invariant norm \(N_{ij}\) by augmentation. The two factors \(-h^{-1}\sigma_h\) have product augmentation \(+1\bmod q\); the ordinary stabilization has augmentation \((1-\alpha^{-1})^2\), a unit independent of the pair. To justify invariance before applying augmentation, Lemma 3.14 gives it for the stabilized element and Remark 3.1 gives an invertible stabilization multiplier, which commutes with the derivative. Lemma 3.13 extracts the product of the two logs with sign \((-1)^2=1\). Theorem 3.17 identifies this modified derivative, as an element, with the modular Kolyvagin-system coordinate. A fixed period conversion is also independent of the pair. Thus (3) follows after division by the reference coordinate. This argument makes no absolute comparison between the modular Stark volume and a Néron regulator. [Sakamoto, Remark 3.1, §§3.1 and 3.4, Theorem 3.17 and proof of Lemmas 4.1–4.2](https://ems.press/content/serial-article-files/29299?nt=1#page=23)


## 4. Why the rational slopes cannot collapse

This assertion needs neither the ordinary condition at \(q\) nor any Selmer primitivity or assumption on \(\Sha\). For any odd \(q\) for which \(G=\operatorname{Gal}(\mathbf Q(E[q])/\mathbf Q)=\operatorname{GL}_2(k)\) and \(P,Q\) are independent modulo \(q\), every rational projective slope has positive density among the admissible primes.

**Kummer image.** Write \(K=\mathbf Q(W)\) and \(L=K(q^{-1}P,q^{-1}Q)\). The translation subgroup \(H=\operatorname{Gal}(L/K)\subset W\oplus W\) is \(G\)-stable. The central element \(-I\) gives \(H^1(G,W)=0\): a central element acts trivially on group cohomology and here acts as \(-1\). By inflation–restriction the two global Kummer classes stay independent on \(G_K\). If \(H\) were proper, semisimplicity of the direct sum of two simple copies of \(W\) would give a nonzero \(G\)-map \(W\oplus W\to W\) killing it. Since \(\operatorname{End}_G W=k\), this map has the form \((s,t)\mapsto a s+b t\). It would kill the restriction of the Kummer class of \(aP+bQ\). Kummer injectivity would then give a nontrivial dependence in \(E(\mathbf Q)/q\). Hence \(H=W^2\).

**Frobenius count.** Over a fixed nonidentity unipotent \(U\), the set of lifts is an affine copy of \(W^2\). Each lift gives two translations modulo \((U-1)W\), and hence a row in the square of a line. All \(q^2\) rows occur equally often. Translation conjugacy adds elements in \((U-1)W\); linear conjugacy induces a common isomorphism on both one-dimensional quotient coordinates. The zero row and the individual projective slopes are therefore conjugacy-stable properties over the unipotent conjugacy class. Chebotarev gives conditional density \(1/q^2\) for the zero row and \((q-1)/q^2\) for each of the \(q+1\) slopes. Among nonzero rows each slope has frequency \(1/(q+1)\). In particular two prescribed distinct slopes occur at infinitely many distinct admissible primes. This counts reductions of rational points only.

Here \(j=1404928/389\) is nonintegral, so 389a1 has no CM. Serre's open-image theorem gives the required full residual image for all sufficiently large \(q\). Independence holds outside the prime divisors of the index of the two independent rational points in the rank-two lattice. This proves noncollapse for *every* sufficiently large \(q\), with no uniform bound on the first auxiliary primes. [Serre, *Propriétés galoisiennes des points d'ordre fini des courbes elliptiques*](https://www.college-de-france.fr/media/jean-pierre-serre/UPL5874918517843398173_Serre_proprie_te_s_galoisiennes_des_courbes_elliptiques.pdf)

The same argument survives a common stricter sampling rule. The field \(K_2=\mathbf Q(E[q^2])\) is linearly disjoint from \(L\) over \(K\): on \(\operatorname{Gal}((K_2\cap L)/K)\), any lift of \(-I\) acts trivially on the side \(1+qM_2(k)\) by conjugation and by \(-1\) on the translation side. The common elementary \(q\)-group vanishes. If the image modulo \(q^2\) is full (true for all sufficiently large \(q\)), prescribe the lift \(\left(\begin{smallmatrix}1&1\\q&1+2q\end{smallmatrix}\right)\). Its determinant is \(1+q\) and \(\det(1-F)=-q\bmod q^2\). Both \(v_q(\ell-1)\) and \(v_q(\#D_\ell)\) equal one on the resulting class, with the same conditional distribution of rational slopes. More refined analytic restrictions on admissibility would require their own disjointness argument.

## 5. Seven fixed coefficient primes

The GP trace checks give \(a_q=-3,-5,-6,5,-4,-6,4\) in the order below. All are good ordinary and nonanomalous. The minimal discriminant is 389; its valuation one gives multiplicative inertia acting by a nontrivial transvection on \(E[q]\) for these \(q\). R2 exhibits an irreducible Frobenius polynomial in every case. Conjugating the transvection moves its fixed line; in a basis formed by two distinct fixed lines, powers of the two transvections give all upper and lower elementary unipotents. The image contains \(\mathrm{SL}_2(k)\), and its cyclotomic determinant is surjective. The Tamagawa number at 389 is one. The two transverse reductions in R1 certify independence of \(P,Q\) modulo each listed \(q\). [Local evaluations](../verified_data/equal_slope_determinant/R1-result.json) · [Irreducibility certificates](../verified_data/equal_slope_determinant/R2-result.json)

The following reference pairs have independently computed nonzero modular digits. By Sakamoto's primitivity criterion each is sufficient for its own \(q\); the strict-subgroup argument of §2 then gives \(\Sha[q]=0\). Thus the hypotheses used to pass from a reference digit to (3) hold at all seven primes. Two other published checks are available: Stein–Wuthrich's small-prime theorem covers these rank-two good ordinary surjective cases, and the ramified Steinberg prime 389 satisfies the extra ordinary main-conjecture criterion in Sakamoto's Remark 1.3. The direct reference-pair argument already suffices. [Stein and Wuthrich](https://wstein.org/papers/shark/) · [Sakamoto, Corollary 4.3 and Remark 1.3](https://ems.press/content/serial-article-files/29299?nt=1#page=3)

| \(q\) | \(i,j\) | Integer symbol sum | \(\bar\delta_{ij}\) | \(D_{ij}\bmod q\) | \(\bar\delta_{ij}/D_{ij}\) |
|---:|---|---:|---:|---:|---:|
| 5 | 41, 61 | −6 | 4 | 2 | 2 |
| 7 | 113, 673 | 1,668 | 2 | 1 | 2 |
| 17 | 1667, 5237 | −455,596 | 4 | 2 | 2 |
| 19 | 2243, 3877 | −160,090 | 4 | 2 | 2 |
| 23 | 1289, 3727 | 269,830 | 17 | 20 | 2 |
| 29 | 12007, 18329 | 4,765,778 | 5 | 17 | 2 |
| 31 | 2791, 9859 | −1,541,380 | 2 | 1 | 2 |

Consequently the deduction in §3 gives \(\bar\delta_{ij}=2D_{ij}\) for every distinct admissible pair on 389a1 at these seven fixed \(q\), in the component-period convention. The full real period divides this constant by two. At \(q=17\) the two rows at 5237 and 7243 both equal \((1,8)\): their component integer is \(-177072\), divisible by 17. Against 1667 the first of these primes instead gives residue 4. The earlier discovery log attributes 140 pair observations to Claude at \(q=17,19,23,29,31\). This checkout supplied its summary but no identifiable row-level data for those 140. The seven calibrations and the 57 distinct directly checked pairs below have their own selection rules; we do not count the original 140 a second time. [Primary probe data and replay](../verified_data/equal_slope_determinant/primary/CHECKPOINT.md)

## 6. Falsifiable predictions and bounded experiments

The proof investigation focused on the two minors, the finite–singular scalar, modular normalization and Kummer independence. The experimental arm tested competing formulas, a second curve, and degenerate local evaluations. Each plan preceded its arithmetic process. PARI/GP 2.19.1 supplied the curve operations and pairings. P1/P2 used direct PARI symbol sums. P3–P8 rebuilt the level-389 Manin cochain in PARI and used a compiled continued-fraction sum, with two exact direct-sum controls. The conductor-194040 sums used a previously calibrated edge table; its hash and 46 small-denominator values were checked. Independent inputs and shared inputs are identified in the two replay notes.

| Probe | Outcome |
|---|---|
| P1 | At \(q=5\), all four nonzero ratios appear for both raw determinant and raw square. Including the two Tate weights gives \(+2\) on 14 transverse pairs and zero on the one repeated line. Inverting the weights or inserting the local order cofactors fails. |
| P2/P3 | The prospective \(+2\) passed 10 of 10 at \(q=7\), and 6 of 6 at \(q=17\), including one equal-line pair at each prime. |
| P4 | All 10 cases at \(q=5\) passed, including nine new pairs involving cyclic groups of \(5\)-primary order 25 or 125. The remaining pair overlaps P1. |
| P5–P8 | The prospective \(+2\) passed at the R1-selected transverse pair for each of \(q=19,23,29,31\). |
| S1/S2 | On 194040.cu1, first 18 admissible \(q\)-once rows occupy 10 lines at 13 and 14 lines at 17. Three transverse \(q=17\) pairs all give the predicted \(+8\) component-period ratio. |
| S3 | At \(q=13\), five transverse pairs give \(+8\) and both equal-line controls give zero. |
| S4/S5 | For \(q=17\) on 194040.cu1 both global points reduce to zero modulo 17 at 27847, where the cyclic group has order 27744. Pairing this prime with 647 gives zero. Pairing 647 with 122027 or 127331, each with cyclic \(17^2\)-Sylow, gives the predicted nonzero digits 5 and 12 in the component convention. |
| R1/R2 | Transverse pairs and residual-image certificates at all seven primary coefficient primes. |

The 44 distinct primary pairs comprise 40 transverse and four equal-line pairs. The 13 secondary pairs comprise ten transverse, two equal-line pairs and one zero-row pair. The maximum time of any timed process was 68.617 seconds. For 194040.cu1 the full-period ratio is \(+4\) and the component-period ratio is \(+8\). This second curve supplies a finite test of the normalization; the proof of the ordinary hypotheses and calibration in §5 is for 389a1. [Primary plans and computations](../verified_data/equal_slope_determinant/primary/CHECKPOINT.md) · [Secondary plans, raw sums and normalization](../verified_data/equal_slope_determinant/secondary/README.md) · [Aggregate arithmetic checks](../verified_data/equal_slope_determinant/check.json)

## 7. Uniformity and cross-audit

Noncollapse of the rational Kummer slopes is proved for all sufficiently large \(q\). Under the ordinary hypotheses of (2), nonzero length-two digits additionally require \(\Sha[q]=0\) and global modular primitivity. Primitivity at some conductor may coexist with first nonvanishing at a length greater than two if the classical Selmer group has dimension greater than two. Above the verified finite range there is no argument here excluding extra Selmer classes for cofinitely many \(q\); supersingular and anomalous primes also lie outside the ordinary comparison used in §§2–3. Thus the project’s cofinite nonvanishing and minimal exact-unit obligations remain open. In particular the two-prime value \(+2\) and the different singleton split-prime value \(-2\) concern different Frobenius types and derivatives.

A falsifiable remaining prediction is that the full-period multiplier at new eligible coefficient primes is \(+\#\Sha_{\rm an}\prod c_v/T^2\) in a saturated rational basis. It agrees with \(+1\) and \(+4\) in the two samples. The analytic Sha orders are used only to interpret these multipliers. An absolute identification, uniform in \(q\), would require comparing the global modular Stark element with the specified rational determinant volume. Independent review should check the element-valued transition, the identification of its finite–singular factor with the reduced Tate log, and the analytic generator comparison in §3. Equations (1)–(3) and the calibrated fixed-prime deduction above have different inputs; the stronger conclusion about all auxiliary pairs uses the new deduction and awaits cross-audit.
