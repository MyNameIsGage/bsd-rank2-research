# When does a split prime detect rank two on 389a1?

30 November 2026. We use the minimal curve $E:y^2+y=x^3+x^2-2x$, the integral Mordell–Weil basis $P=(0,0),Q=(1,0)$, and $W=E[q]$. An eligible $r$ is a prime of good reduction, different from $q$, splitting in $\mathbf Q(W)$, with $q^2\mid r-1$. Write $h_r$ for the quadratic coefficient of the primitive even Mazur–Tate element modulo $q$.

**Conclusion.** For $q>3$ of good reduction with full $q$-adic image and unit Manin constant on this curve, the following are equivalent, using the determinant results specified below:

1. Some eligible $r$ has $h_r\ne0$.
2. $\Sha(E/\mathbf Q)[q]=0$.
3. A positive-density set of eligible primes has $h_r\ne0$.

The implication from 2 to 3 is the substantive step. It uses primes at which the two Kummer classes are independent and an order-$q$ character supplies a twist with zero Selmer group. The determinant main conjecture fixes the valuation of the primitive twisted value. This is a deduction from the cited theorems, including recent preprints, and has not undergone independent external review. For the ordinary cyclotomic premise in the question, a **finite** equality of the two valuations gives condition 2 by the leading-term bound. It therefore gives infinitely many tame witnesses. This does not identify the leading unit at a specified prime. We give an arithmetic formula for the tame discriminant and state separately the conjecture that identifies the unit. The earlier audit compared these conditions at three fixed primes. Its repository commit is 8a1e048. [Earlier audit](ota_rubin_audit.md) · [Cyclotomic normalization and bound](prime16231_certificate.md)

## The arithmetic quantity and the analytic coefficient

Fix a primitive root $g\bmod r$, the associated ray generator $\sigma$, $Y=\sigma^{-1}-1$, and $\zeta=g^{(r-1)/q}$. Identify $\mu_q(\mathbf F_r)$ with $k=\mathbf F_q$ by $\log_\zeta$. In the convention assigning the basis symbol at $a=g^j$ to $\sigma^j$, the unhalved sum over all units gives exactly

$$
 h_r=\sum_{a\in\mathbf F_r^\times} M^+(a/r)
       {-\log_g(a)\bmod q\choose 2}\quad\text{in }k .
$$

Here $M^+$ is the primitive even symbol in the positive Néron component-period normalization used in the audit. For rank two the augmentation is zero, and the order-of-vanishing theorem below gives zero linear coefficient modulo $q$ in its range. Inverting the ray generator preserves the quadratic digit in that situation. Replacing $g$ by $g^b$ scales the digit by $b^{-2}$. Quotienting the ray group onto its order-$q$ quotient preserves all three digits for $q>2$.

Set $D=E(\mathbf F_r)$, $A=E(\mathbf Q)$, $B=\ker(A\to D)$, and $J=\#(D/\bar A)$. For $R=P,Q$ let $u_R=(F_r-1)(R/q)\in W$, where $F_r$ is arithmetic Frobenius and $R/q$ is any division point of its reduction. Frobenius fixes $W$, so this evaluation is well defined. The finite-field Kummer map $D/qD\to W$ is an isomorphism by Lang's theorem. Define

$$
 w_r=\log_\zeta e_q(u_P,u_Q),\qquad
 \boxed{\ J\,\operatorname{disc}^{MT}_r(P,Q)=w_r^2\ \text{in }k.\ }
 \tag{1}
$$

The discriminant on the left uses an oriented integral basis of $B$ in the second argument. A raw height matrix on $P,Q$ in both arguments need not be defined at an eligible prime. The local condition is at the good prime $r$; the component group at 389 and rational torsion are trivial. Here and below, discriminants denote coefficients of $Y^2$. [Mazur–Tate, §§I–II](https://doi.org/10.1215/S0012-7094-87-05431-7) · [Darmon, §§2.2–2.4](https://www.math.mcgill.ca/darmon/pub/Articles/Research/06.Euler-systems/paper.pdf#page=7)

**Proof of (1).** If the reductions fail to span $D/qD$, then $q\mid J$ and both sides vanish. Otherwise the columns of an oriented basis of $B$, expressed in $P,Q$, form a matrix $U$ with $U\equiv0\bmod q$ and $\det U=[A:B]$. For each basis vector $B_j$ let $S_j=\overline{B_j/q}\in D[q]$; division here is in the rational Mordell–Weil lattice. Modulo $q$, the $ij$ entry of the height matrix equals $\log_\zeta e_q(u_{P_i},S_j)$ up to a simultaneous sign.

For this identification, take the extension by $\mathbf G_m$ given by the Poincaré biextension at $P_i$. The pullback to the integral section $B_j/q$ admits an integral trivialization: at 389 the component obstruction vanishes and $\operatorname{Pic}(\mathbf Z)=0$. Multiplication by $q$ in its second argument gives a section over $B_j$. The local unramified splittings away from $r$ contribute zero valuations. The remaining tame value is the $q$-multiple of a lift of $S_j$ in the reduced extension, modulo $q$-th powers and sign. In the divisor description, if $D_S$ represents $S_j$ and $qD_S=\operatorname{div}f$, pushing $qD_S$ to zero multiplies the trivialization by the evaluation of $f$ on the degree-zero divisor for $\bar P_i$, or its inverse under the opposite splitting convention. Raising to $(r-1)/q$ is the reduced Tate pairing, equal to the Weil pairing with the Frobenius Kummer class. Simultaneous inversion has determinant sign $+1$ in rank two. The same reduction can be tested against the four-denominator formula on actual rational points, as below. [Tan, §§2.1–2.4](https://www.numdam.org/article/AIF_1995__45_2_317_0.pdf) · [Bruin, Theorem 4.1](https://www.numdam.org/articles/10.5802/jtnb.764/) · [Portillo-Bobadilla, formula (18)](https://arxiv.org/pdf/1709.01204#page=9)

In a compatible symplectic basis of $L=T_qE$, put $C=F_r-I$. Here $\det C=\#D$. Represent the $q$-primary parts of the reductions by the columns of $C^{-1}V$ in $C^{-1}L/L$. The columns of $V\bmod q$ are the two $u$'s. Those of $C^{-1}VU\bmod q$ represent $S_1,S_2$ in $W=L/qL$: to represent $B_j/q$ in $q^{-1}L/L$ first divide its integral column by $q$. The symplectic matrix has determinant one. Thus the determinant of the height entries is the reduction of
$$
    \det V\,\det(C^{-1}VU)
      =(\det V)^2 [A:B]/\#D.
$$
In the full-rank case $J=\#D/[A:B]$ is a $q$-unit, proving (1) without a restriction on $v_q(\#D)$. On the common stratum $\#D=q^2m,\ q\nmid m$, a shorter computation sets $T_R=m\bar R\in W$. Since $u_R=m^{-1}((F_r-I)/q)T_R$ and $\det((F_r-I)/q)=m$, one gets $w_r=m^{-1}\log_\zeta e_q(T_P,T_Q)$. Applying this shortcut when $q\mid m$ can lose the entire discriminant.

**What is conjectural.** In these conventions the refined Mazur–Tate prediction at a singleton, assuming finiteness of $\Sha$, is
$$
                      h_r=-2\,\#\Sha(E/\mathbf Q)\,w_r^2\bmod q . \tag{2}
$$
The sign follows equation (8) of Burns–Kurihara–Sano, Remark 2.7, which uses $(-1)^{\nu(r)}=-1$ for the regularized symbols. Darmon’s earlier display has a plus sign. Darmon's symbol has a half in the all-unit sum. The period over both real components is twice the positive component period used here. These describe the same factor of two. For prime conductor the regularization correction is a multiple of the trivial norm with coefficient the level-one symbol, which vanishes here. Torsion, Tamagawa product and the optimal Manin constant are one. Even if $\Sha[q]=0$, its hypothetical finite order could be a unit different from one modulo $q$. No numerical agreement below proves (2) for other primes. BKS Hypothesis 2.2(iii) excludes these split primes in their general comparison theorem. Bullach–Honnor Remark 1.8(b) explains the remaining positive-rank height comparison. [BKS, equations (7)–(9)](https://arxiv.org/pdf/2103.11535#page=9) · [Bullach–Honnor, Remark 1.8](https://arxiv.org/pdf/2511.07203#page=4)

## Why the matched primes give 0 and 5

Use $q=7$ and the common primitive root 28. Both primes have $a_r=-8034$, residual Frobenius $I$, and characteristic polynomial $X^2+1$ for $(F_r-I)/7\bmod7$. The following Kummer vectors use the respective symplectic bases recorded in the receipt. The middle determinant is intrinsic in those synchronized logarithms.

| $r$ | $u_P$ | $u_Q$ | $w_r$ | $J\operatorname{disc}^{MT}_r$ | Direct $h_r$ |
|---:|---:|---:|---:|---:|---:|
| 29,827,183 | (0,0) | (3,4) | 0 | 0 | 0 |
| 27,992,819 | (1,5) | (6,1) | 6 | 1 | 5 |

Here $m=\#D/49\equiv1\bmod7$ in both cases. The height matrices on $7mP,7mQ$ have rows $(0,0),(0,3)$ and $(6,5),(5,2)$, respectively. The first prime kills the reduction of $P$ in $D/7D$, forcing the analytic zero by the necessary condition below. At the second prime the reductions form a basis. The exact symbol sum yields $5=-2\cdot1\bmod7$. Thus the missing Frobenius data are the translations in the division fields of the two rational points. The magnitude 5 was determined independently of the arithmetic formula. [Symbol and height receipts](../verified_data/mt_converse/regulator_receipt.jsonl) · [Kummer coordinates and torsion bases](../verified_data/mt_converse/kummer_receipt.jsonl)

## Choosing a prime with independent reductions

Let $K_0=\mathbf Q(W)$ and take $q\ge5$ with full image. Over $K_0$, the joint image on $q$-division points of $P,Q$ is $W^2$. Indeed a proper submodule of the semisimple module $W^2$ is killed by a nonzero equivariant map $W^2\to W$. Its coefficients lie in $k$. The resulting linear combination of the two Kummer classes restricts to zero over $K_0$, hence is zero globally by inflation–restriction and the central scalar $-I$, contradicting their independence in $A/qA$.

This translation field is disjoint over $K_0$ from $\mathbf Q(E[q^2])$ and from its compositum with $K_0(q^{1/q},389^{1/q})$. The central $-I$ acts trivially on the matrix kernel by conjugation and on the radical kernel through its determinant, but by minus one on the translations. The radical extension itself is disjoint from the matrix layer: some scalar $aI$ has $a^2\ne1$, and acts by $a^2$ on the radical kernel and trivially on matrices. For $q\ne389$, prescribe identity on these radicals, $I+q\,\operatorname{diag}(1,-1)$ on $E[q^2]$, and any basis as the two translations. Chebotarev gives a positive-density set of primes with these properties (take the conjugacy saturation). They are eligible, have $v_q(\#D)=2$, and the degree-$q$ field $F\subset\mathbf Q(\mu_r)$ splits completely at $q,389$, since both are $q$-th powers modulo $r$. All these conclusions are prime-by-prime and require no assumption on $\Sha$.

Even without the last splitting prescriptions, the relative density of $w_r\ne0$ among eligible primes is $|\mathrm{GL}_2(k)|/q^4=(1-1/q)(1-1/q^2)$, by disjointness. This counts nondegenerate **arithmetic** regulators. The existential argument only needs positive density for the narrower set with all the prescribed conditions.

## A necessary condition at every eligible auxiliary prime

In the cohomology sections write $W=E[q]$, $A=E[q^\infty]$, and let $F$ be the unique degree-$q$ subfield of $\mathbf Q(\mu_r)$. Assume $q>3$ is good, the image on $T_qE$ contains $\mathrm{SL}_2(\mathbf Z_q)$, and $r\nmid 389q$ splits on $W$ with $q^2\mid r-1$. Write $G=\operatorname{Gal}(F/\mathbf Q)$, and let $h_q(r)$ denote the stated quadratic coefficient. Projection to $G$ preserves coefficients through degree two modulo $q$, because the new relation is $Y^q=0$. Put $d_q=\dim_{\mathbf F_q}\Sha(E/\mathbf Q)[q]$. Then

$$
 h_q(r)\ne0\quad\Longrightarrow\quad d_q=0
 \quad\text{and}\quad
 E(\mathbf Q)/q\xrightarrow{\ \mathrm{red}_r\ }\widetilde E(\mathbf F_r)/q
 \text{ is an isomorphism}.
$$

Here and below $\mathrm{Sel}^r$ relaxes the usual local condition at $r$ only. Large image implies $E(F)[q]=0$, so global restriction identifies $H^1(\mathbf Q,W)$ with $H^1(F,W)^G$. For $v\ne r$ the extension is unramified. At a good prime, the local norm on points is onto in an unramified extension. At $389$ the geometric component group is trivial (type $I_1$), so the same holds. These assertions include the local field at $q$: the norm on connected reduction is onto by Lang's theorem and the formal-group norm is onto by lifting the surjective residue traces. Local Tate duality then gives an injection on local $H^1(v,E)$, so the pullback of the Kummer condition is the original one. At $r$, inertia acts trivially on $W$, and its $q$-primary tame quotient is procyclic. Restricting to the totally ramified degree-$q$ local extension kills every $W$-valued inertia homomorphism. The good-reduction Kummer condition there is exactly the unramified condition. Thus

$$
 \mathrm{Sel}_q(E/F)^G=\mathrm{Sel}^r(\mathbf Q,W).
$$

Let $s=\dim_{\mathbf F_q}\mathrm{Sel}_q(E/\mathbf Q)=2+d_q$, and let $l$ be the dimension of its image in the local Kummer plane $U=H^1_{\rm ur}(\mathbf Q_r,W)\simeq\widetilde E(\mathbf F_r)/q$. Finite Poitou–Tate duality identifies the image of $\mathrm{Sel}^r/\mathrm{Sel}_q$ in $H^1(\mathbf Q_r,W)/U=U^\vee$ with the annihilator of that image. Consequently $\dim\mathrm{Sel}^r=s+2-l$. [Vavasour–Wuthrich, Lemmas 7–8 and Proposition 9](https://www.maths.nottingham.ac.uk/plp/pmzcw/download/mwgm.pdf#page=6).

Let $X_F=\mathrm{Sel}_{q^\infty}(E/F)^\vee$. Since $E(F)[q]=0$, $X_F/qX_F$ is dual to $\mathrm{Sel}_q(E/F)$. Over $B=\mathbf F_q[G]=\mathbf F_q[Y]/(Y^q)$, the zeroth Fitting ideal of a finite module of $\mathbf F_q$-dimension $m$ is $(Y^m)$, with this ideal zero if $m\ge q$, by the elementary-divisor decomposition. Bullach–Honnor Theorem 1.4(b) puts the image of $\theta_F$ in $\operatorname{Fitt}_B^0(X_F/qX_F)$; their Remark 1.5(a) allows either involution here. Their Hypothesis 1.2 allows anomalous $q$ since $F$ contains no primitive $q$th root of unity. Nonzero quadratic coefficient forces $m\le2$, whence $2\ge m\ge s+2-l\ge s\ge2$. Thus $d_q=0$ and $l=2$. [Bullach–Honnor, Theorem 1.4 and Remark 1.5](https://arxiv.org/pdf/2511.07203#page=2).

### An independent converse under Kurihara's hypotheses

Suppose $d_q=0$ and reduction on the rational plane is an isomorphism. Then $\mathrm{Sel}_q(E/F)^G$ consists precisely of the rational Kummer classes. Localization $\mathrm{Sel}_q(E/F)\to E(F_w)/q=\widetilde E(\mathbf F_r)/q$ is an isomorphism on that fixed plane, since $F_w/\mathbf Q_r$ is totally ramified. Its kernel is $G$-stable with zero invariants and hence zero for this finite $q$-group in characteristic $q$. Thus $\mathrm{Sel}_q(E/F)$ is this plane. Kummer theory gives rank two over $F$, $\Sha(E/F)[q^\infty]=0$, and the rational points generate the $q$-completion over $F$. They also generate the local completion $E(F_w)^\wedge_q$ by Nakayama. At every $q^n$, finite Poitou–Tate now says that relaxing at $w$ adds no classes, since the global Kummer classes already surject onto $E(F_w)/q^n$. The dual of the relaxed $q^\infty$-Selmer group is therefore a trivial $G$-module $\mathbf Z_q^2$ with zeroth Fitting ideal $(Y^2)$.

For ordinary nonanomalous $q$ satisfying Kurihara's full standing hypotheses (surjective $q$-adic representation, vanishing cyclotomic algebraic $\mu$, $q$ prime to Tamagawa factors) and the integral cyclotomic main conjecture, his finite-layer equality (2.14) identifies this Fitting ideal with $(\xi_{F,\{r\}})$. In (2.12) the sole lower-conductor term vanishes by $L(E,1)=0$; the ordinary Euler multiplier of (2.4) is a unit. Therefore $(\theta_F)=(Y^2)$, which gives $h_q(r)\ne0$. Under these hypotheses the preceding necessary condition is an equivalence for every eligible $r$. [Kurihara, Theorem 2.2.2(2), equations (2.4), (2.12), (2.14)](https://kurihara.math.keio.ac.jp/StrSelmer3.pdf#page=16).

## The finite-character Selmer calculation

Now suppose $d_q=0$, reduction of the rational plane at $r$ is bijective, and $q$ and $389$ split in $F$. For either faithful character $\chi$ or its inverse, write $\mathcal O=\mathbf Z_q[\zeta_q]$, $\pi=\zeta_q-1$, $e=q-1$, $T_\chi=T_qE\otimes\mathcal O(\chi)$, $V_\chi=T_\chi[1/q]$ and $A_\chi=V_\chi/T_\chi$. Use the Bloch–Kato conditions on $V_\chi$, their image in $A_\chi$, and inverse image in $T_\chi$. Choose an identification $A_\chi[\pi]\simeq W$. At $q$ and $389$, $\chi$ is locally trivial, so the residual inverse image from $A_\chi$ is the usual Kummer condition. Explicitly, the inclusion on the residual representation is the usual $W\subset A$ followed by the coefficient vector $q/\pi\in\mathcal O$, primitive as a vector over $\mathbf Z_q$. The finite condition commutes with this flat coefficient extension. Outside $q,r,389$ a global class unramified away from this set already satisfies the good-prime residual condition.

At $r$, inertia acts on $T_\chi$ by a nontrivial order-$q$ scalar. Thus $H^0(\mathbf Q_r,V_\chi)=H^0(\mathbf Q_r,V_{\chi^{-1}})=0$, and local duality and the Euler characteristic give $H^1(\mathbf Q_r,V_\chi)=0$. Moreover $H^0(\mathbf Q_r,A_\chi)=A_\chi[\pi]=W$, since $W$ is locally trivial and $\chi(\tau)-1$ generates $(\pi)$ for a suitable inertia generator $\tau$. Therefore $H^1_f(\mathbf Q_r,A_\chi)=0$, while

$$
 H^1(\mathbf Q_r,T_\chi)=H^1_f(\mathbf Q_r,T_\chi)\simeq W,\qquad
 \ell_{\mathcal O}H^2(\mathbf Q_r,T_\chi)=2.
$$

The residual inverse image of $0\subset H^1(\mathbf Q_r,A_\chi)$ is the image of the connecting map from $H^0(\mathbf Q_r,A_\chi)/\pi=W$ for multiplication by $\pi$. For $x$ in this source, choose a $\pi$-division point of $x$; evaluation of its boundary on $\tau$ is $(\chi(\tau)-1)x/\pi$. This is an invertible scalar on $W$. Thus this boundary plane intersects the unramified plane only in zero. The same transversality follows from the norm description of the residual Kummer condition of the order-$q$ abelian twist. [Mazur–Rubin, Proposition 5.2 and Lemma 5.5](https://annals.math.princeton.edu/wp-content/uploads/annals-v166-n2-p08.pdf#page=14)

By the preceding dimension calculation every residual class with the usual conditions away from $r$ belongs to $\mathrm{Sel}^r(\mathbf Q,W)=E(\mathbf Q)/q$, and the localization of this plane is an isomorphism onto $U$. Its intersection with the new condition at $r$ is zero. Also $H^0(\mathbf Q,A_\chi)=0$ since its $\pi$-torsion is $W^{G_{\mathbf Q}}=0$. It follows from the multiplication-by-$\pi$ exact sequence that $\mathrm{Sel}_f(\mathbf Q,A_\chi)[\pi]=0$, hence the whole discrete Selmer group vanishes. The argument applies also to $\chi^{-1}$. A class in $H^1_f(\mathbf Q,V_\chi)$ maps into this zero discrete Selmer group. All its scalar multiples would therefore lie in the image of the integral cohomology lattice, forcing the class to be zero. Since $H^0(\mathbf Q,A_\chi)=0$, the compact $H^1_f(\mathbf Q,T_\chi)$ also vanishes.

Let $S=\{\infty,q,389,r\}$. Apply compact/discrete Poitou–Tate with the finite conditions and their orthogonals on the inverse twist. Over $\mathbf Z_q$ the Cartier dual involves the inverse different of $\mathcal O$; this free rank-one fractional ideal can be trivialized over $\mathcal O$ and leaves the dual Selmer vanishing and local lengths unchanged. The zero discrete dual Selmer group, the zero compact Selmer group, and $H^0(\mathbf Q,A_{\chi^{-1}})=0$ give

$$
 H^1(G_{\mathbf Q,S},T_\chi)\ \xrightarrow[\mathrm{loc}_q]{\ \sim\ }\
 H^1(\mathbf Q_q,T_\chi)/H^1_f(\mathbf Q_q,T_\chi),\qquad
 H^2(G_{\mathbf Q,S},T_\chi)\ \simeq\
 \bigoplus_{v=q,389,r}H^2(\mathbf Q_v,T_\chi).
$$

Indeed all compact $H^1$ at $r$ and $389$ is finite-condition; at $389$ this follows from local Euler characteristic and the vanishing of rational invariants for the Tate curve and its dual. For the second assertion the kernel of global-to-local $H^2$ is dual to the locally trivial discrete $H^1$, which is zero, and the cokernel is dual to the zero global $H^0$. The singular quotient at $q$ is free of rank one by Kim's integral dual exponential formula and flat base change. Local duality at the split places gives

$$
 \ell_{\mathcal O}H^2(G_{\mathbf Q,S},T_\chi)
 =2+e(t_q+t_{389}),\qquad t_v=v_q\#E(\mathbf Q_v)[q^\infty].
$$

Here $t_{389}=v_q(388)$ by split multiplicative reduction with geometric component group of order one. The good-prime term $t_q$ is retained even when $q$ is anomalous. In the primitive differential normalization, $\exp_{\omega_E}^*$ takes the singular quotient at $q$ to $\#\widetilde E(\mathbf F_q)/(q\,\#E(\mathbf Q_q)[q^\infty])\,\mathcal O$. The analogous compact/discrete descent and determinant-length calculation for a cyclotomic twist is given by Castella–Sano. [Kim, Lemma 3.3](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=17) · [Castella–Sano, Proposition 2.3.1 and (2.13)](https://web.math.ucsb.edu/~castella/Kurihara.pdf#page=10).

## Determinant descent and valuation at a tame character

Let $E=389\mathrm{a}1$, $N=389$, $q>3$ a good prime, $T=T_qE$, and $\mathrm{SL}_2(\mathbf Z_q)\subseteq\operatorname{im}(\rho_{E,q})$. Use the Néron differential and its real period, with a $q$-unit period ratio for the modular symbols used to define $\theta_r$. Let $r\nmid qN$ be prime, $q^2\mid r-1$, let $F$ be the degree-$q$ subfield of $\mathbf Q(\zeta_r)$, and let $\chi$ be a nontrivial character of $G=\operatorname{Gal}(F/\mathbf Q)$. Write $\mathcal O=\mathbf Z_q[\zeta_q]$, $\pi=\zeta_q-1$, $v_\pi(\pi)=1$, and $e=q-1$. Assume $\chi(q)=\chi(389)=1$. For the finite cohomology calculation assume $s=\dim_{\mathbf F_q}\operatorname{Sel}_q(E/\mathbf Q)=2$, $E[q]\subseteq E(\mathbf F_r)$, and the two rational classes reduce independently in $E(\mathbf F_r)/q$. We use the local calculation in the preceding section for both twists $\chi^{\pm1}$.

**The integral determinant generator.** Put $S_0=\{\infty,q,389\}$ and $S=S_0\cup\{r\}$. Write $\Lambda=\mathbf Z_q[[\operatorname{Gal}(\mathbf Q_\infty/\mathbf Q)]]$, $R=\Lambda[G]$, and $T_B=T\otimes B$ with the inverse natural Galois action on the group-ring factor. The integral cyclotomic main conjecture at the base supplies a basis of $\det^{-1}_\Lambda R\Gamma(\mathbf Z_{S_0},T_\Lambda)$ whose cohomological image is the $389$-imprimitive Kato class. For good ordinary $q$, Burungale–Castella–Skinner Theorem 1.1.2(b) gives the integral equality: large image supplies irreducibility and an element of determinant one with a rank-one free coinvariant module. Castella–Sano Proposition 2.2.3 and the proof of their Theorem B identify the Kato and ordinary formulations. Independently, their Theorem B proof records the signed-to-Kato base result for good supersingular $q$ with squarefree $N$, under its stated surjectivity and prime-to-$q$ Manin constant hypotheses. This gives a separate base input for the supersingular branch when those hypotheses hold. [Burungale–Castella–Skinner, Theorem 1.1.2](https://web.math.ucsb.edu/~castella/BCS-print.pdf#page=2) · [Castella–Sano, Theorem B and its proof](https://web.math.ucsb.edu/~castella/Kurihara.pdf#page=3) · [Castella–Sano, §2.2](https://web.math.ucsb.edu/~castella/Kurihara.pdf#page=9)

At the base, enlargement from $S_0$ to $S$ tensors this determinant with the inverse determinant of $R\Gamma(\mathbf F_r,T_\Lambda(-1))[-1]$. The two-term local complex has the same free module in degrees one and two. Its canonical determinant basis maps over the fraction field to
$$
D_r=\det(1-r^{-1}F_r\gamma_r^{-1}\mid T_\Lambda)
   =1-(a_r/r)\gamma_r^{-1}+r^{-1}\gamma_r^{-2},
$$
where $F_r$ is arithmetic Frobenius on $T$ and $\gamma_r$ its image in the cyclotomic group. Thus the enlarged determinant basis maps to $D_r z_{\mathbf Q_\infty,S_0}$. This equals the corestriction of the upper class by the Kato norm relation. In particular $D_r$ is allowed to lie in the maximal ideal of $\Lambda$. All further maps use the same $S$. [Kataoka, (4.4) and Lemma 4.6](https://ir.library.osaka-u.ac.jp/repo/ouka/all/87486/ojm59_02_417.pdf#page=20) · [Bullach–Burns, Theorem 9.2(i)](https://dominikbullach.github.io/bb.pdf#page=128)

For all the stated good primes, Bullach–Burns Theorem 9.4 gives $z_{F_\infty,S}\in\operatorname{im}\Theta$. Here the dual compact-support complex includes a free rank-one archimedean factor. The Artin–Verdier triangle and evaluation on the integral positive Betti generator identify its determinant map with the cohomological map from $\det^{-1}_R R\Gamma(\mathbf Z_S,T_R)$. This identification follows over the total ring of fractions from passage to cohomology and integrally on determinant lines from the same triangle. The Betti factor commutes with corestriction in this totally real tower. In the base cyclotomic tower the cohomological map is injective by weak Leopoldt, so a Bullach–Burns determinant lift specializes to the enlarged base generator just described. Since $R$ is local and $R\to\Lambda$ is a local surjection, Nakayama makes the lift an $R$-basis. This is the determinant argument behind Kataoka Proposition 7.4. The direct argument uses Bullach–Burns for the lift and the global perfect complex for base change, also when there is local $q$-torsion at $q$. It uses neither an equivariant Selmer main conjecture at $F$ nor a vanishing $\mu$-invariant. [Bullach–Burns, (8.17), §9.2 and Theorem 9.4](https://dominikbullach.github.io/bb.pdf#page=129) · [Bullach–Honnor, Lemma 3.5 and the Betti evaluation](https://dominikbullach.github.io/MazurTate.pdf#page=25) · [Kataoka, Propositions 7.3–7.4](https://ir.library.osaka-u.ac.jp/repo/ouka/all/87486/ojm59_02_417.pdf#page=29)

**Finite specialization.** Apply the character homomorphism $R\to\mathcal O$ sending the cyclotomic group generator to $1$ and $g\in G$ to $\chi(g)$. Derived base change of the perfect global complex identifies its specialization with $C_\chi=R\Gamma(\mathbf Z_S,T\otimes\mathcal O(\chi^{-1}))$. Explicitly, one may specialize the matrices of a free two-term model. The signed maximal minors defining its determinant-to-cohomology map commute with specialization. The image of the specialized basis is the corresponding finite Kato class $z_{\chi,S}$. This construction uses character evaluation on the integral group ring. In particular it introduces no factor $1/q$ from a rational character idempotent. [Bullach–Burns, Proposition 3.46(iii)](https://dominikbullach.github.io/bb.pdf#page=42) · [Kataoka, Proposition 3.3 and Lemma 4.6](https://ir.library.osaka-u.ac.jp/repo/ouka/all/87486/ojm59_02_417.pdf#page=20)

Put $t_v=v_q(\#E(\mathbf Q_v)[q^\infty])$ for $v=q,389$, so $t_{389}=v_q(388)$. The finite local calculation gives a free rank-one $H^1(C_\chi)$, an integral isomorphism from it to the singular local quotient at $q$, and
$$
\operatorname{length}_{\mathcal O}H^2(C_\chi)=d=2+e(t_q+t_{389}).
$$
Smith normal form gives $\mathcal O z_{\chi,S}=\pi^d H^1(C_\chi)$. Indeed, the nonzero diagonal entries of the differential generate a product ideal of valuation $d$, and the remaining basis vector generates its kernel. This also proves that the finite class and its singular localization are nonzero.

**Explicit reciprocity.** Since $\chi(q)=1$, the localized representation is $T\otimes\mathcal O$. Kim's Lemma 3.3 identifies the dual-exponential image of the integral singular quotient with
$$
\frac{\#E(\mathbf F_q)}{q\cdot q^{t_q}}\mathcal O .
$$
The $q$-Euler factor in the $S$-truncated Kato reciprocity law is $\#E(\mathbf F_q)/q$. The $389$-factor is $1-1/389$ since the reduction is split multiplicative and $\chi(389)=1$. At $r$ the twist is ramified and its local Euler factor is $1$. The $q$-adic analytic valuation can be taken after extending scalars to include $\zeta_r$, an unramified extension. A primitive Gauss sum at $r$ has valuation zero because its product with the inverse-character Gauss sum is $\chi(-1)r$. Equivalently, the conjugates of $\operatorname{Tr}_{\mathbf Q(\zeta_r)/F}\zeta_r$ are an integral normal basis, being the orbit sums of the freely permuted basis $\{\zeta_r^a:1\le a<r\}$. Its character resolvent is the primitive Gauss sum. Thus comparison of the specialized dual exponential with the usual Mazur–Tate interpolation introduces only a unit in addition to the two displayed Euler factors. [Kim, Lemma 3.3](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=17) · [Kataoka, Theorem 6.1](https://arxiv.org/pdf/2008.02422#page=40) · [Bullach–Honnor, (2.3) and Theorem 2.8(c)](https://dominikbullach.github.io/MazurTate.pdf#page=9)

Consequently, writing $\theta_r$ for the Néron-period-normalized element, with either full or half sum changed only by a $q$-unit,
$$
\begin{aligned}
v_\pi(\chi(\theta_r))
 &= d + v_\pi\!\left(\frac{\#E(\mathbf F_q)}{q\cdot q^{t_q}}\right)
       -v_\pi\!\left(\frac{\#E(\mathbf F_q)}q\right)
       -v_\pi(1-1/389)\\
 &= d-e t_q-e t_{389}=2 .
\end{aligned}
$$
The calculation covers $q=97$ in the $389$-factor and possible local $q$-torsion at an anomalous ordinary prime. It determines the exact valuation. The value of the resulting leading coefficient in $\mathbf F_q^\times$ requires an additional unit comparison.

More explicitly, the trace pairing in Otsuki's formula is a product of two **unnormalized** character resolvents. Distributing the trace in the group-ring sum gives the resolvent of the local normal-basis element times the inverse-character resolvent of the dual exponential. The latter is the local image of the integral Shapiro specialization; since $q$ splits in $F$, the local factors are simply permuted. On the primitive character, the conductor-lowering term is constant and disappears. The other resolvent is $\tau_r(\chi)/\mathrm{Eul}_q(1)$; converting the $389$-imprimitive Kato class to the primitive form divides by $1-1/389$. This also explains why the possible denominators do not disturb the valuation above. [Bullach–Honnor, Theorem 2.8, (2.13), and Proposition 2.27](https://arxiv.org/pdf/2511.07203#page=22)

Finally write the projected element as a polynomial in $Y$ with integral coefficients and degree less than $q$. At a faithful character, $Y=\chi(\sigma)^{-1}-1$ has valuation 1 and $v_\pi(q)=q-1>2$. A first coefficient nonzero modulo $q$ in degree 0, 1, or 2 contributes exactly that valuation, with every other term of strictly higher valuation once the preceding coefficients are divisible by $q$. If all three vanish modulo $q$, the evaluation has valuation at least 3. Thus valuation 2 proves $h_r\ne0$. This proves the existence and positive-density assertions for the prescribed primes. It does not assert that the existence set itself has a known natural density: it contains a Chebotarev set of positive density.

## What uniform vanishing would mean

Kurihara's usual numbers $\bar\delta_n$ at a squarefree conductor weight the modular symbol with **one** discrete logarithm for each prime dividing $n$. For two distinct primes the weight is a product of two different logarithms. At a single eligible prime the weight here is a divided square, $\binom{-\log_g a}{2}$. There is no allowed substitution $n=r^2$ that turns the first theorem into a theorem about this statistic. The fact that $q^2\mid r-1$ concerns the ray degree, not the conductor. Kurihara's higher Fitting inclusions bound several coefficients at once; by themselves those inclusions cannot exhibit a nonzero quadratic digit. The finite-layer equality above is different and genuinely gives a converse in its stated range. [Castella–Sano, §1.1 and Theorems A–B](https://web.math.ucsb.edu/~castella/Kurihara.pdf#page=2) · [Kurihara, §2.4](https://kurihara.math.keio.ac.jp/StrSelmer3.pdf#page=16)

In the nonanomalous normalization verified in the Ota–Rubin audit, $c_r$ is the descent of $D_{2,r}\bar z_r$, $u_q$ generates the local Kummer line, and $h_r=-\langle u_q,\operatorname{loc}_q c_r\rangle_q$. Universal vanishing is precisely the statement that **every one of these varying classes is finite at $q$** in that setup. A zero digit alone does not show that its global class is zero. The finite-character argument supplies the extra structural conclusion: in the large-image good-prime range, universal vanishing is equivalent to $\Sha[q]\ne0$. It cannot instead be accounted for by universal degeneracy of the tame Mordell–Weil discriminants, because (1) and Chebotarev already produce nondegenerate examples with no Selmer assumption. This also distinguishes these ray-valued regulators from the single cyclotomic $q$-adic height determinant. [Ota, §5.4](https://arxiv.org/pdf/1509.00682#page=30) · [Local hypotheses and exact point-first pairing](ota_rubin_audit.md)

For good **ordinary** $q$, write $c_2=[T^2]L_q(E,T)$ on the trivial branch, $\gamma=1+q$, and normalize $\operatorname{Reg}_\gamma$ by the same generator in both height factors. The full Néron-period convention has rank-two algebraic leading valuation
$$
 v_q(\operatorname{Reg}_\gamma)+v_q(\#\Sha[q^\infty])
           +2v_q(\#E(\mathbf F_q))
$$
on this curve. Indeed $c_2\ne0$ and integral Kato divisibility force the algebraic order of vanishing to equal the rational rank two, hence finiteness of this primary group and nondegeneracy of the height. The displayed valuation is at most $v_q(c_2)$; equivalently one can use the ordinary Euler factor $(1-\alpha^{-1})^2$, since its valuation is $2v_q(\#E(\mathbf F_q))$. Rational torsion and Tamagawa terms are units. Thus a finite equality $v_q(c_2)=v_q(\operatorname{Reg}_\gamma)$ forces $\Sha[q]=0$ and a unit ordinary Euler factor. If that Euler factor has already been divided out of the leading coefficient, the same argument just removes its displayed term. Treating $+\infty=+\infty$ as the premise would give no information. For good supersingular $q$ the tame equivalence uses the separate determinant main conjecture; an ordinary unit-root cyclotomic coefficient is unavailable there. [Stein–Wuthrich, Theorems 6.1 and 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf)

For 389a1 the large-image and semistable period hypotheses hold for all sufficiently large $q$, and the conductor is squarefree. Consequently the implication for every sufficiently large ordinary $q$ **satisfying the cyclotomic premise** needs no varying-prime height conjecture. To assert a tame witness for **every** sufficiently large $q$, the exact remaining arithmetic condition is that only finitely many primes occur in the support of $\Sha(E/\mathbf Q)$. Full finiteness of $\Sha$ would suffice. Neither the support condition nor full finiteness is established here. A separate issue, the exact unit in (2), is also open in this analysis. At $q=16231$ the board's certified leading and regulator valuations are both 1. The argument gives existence of tame witnesses at that prime without searching to an explicit $r$. At $7,11,13$ the published board receipts already contain explicit witnesses. [Fixed-prime certificate](prime16231_certificate.md) · [Bullach–Honnor, Remark 1.3](https://arxiv.org/pdf/2511.07203#page=2) · [Česnavičius, semistable Manin constant](https://arxiv.org/abs/1703.02951)

## Exact verification

Run these commands with PARI/GP 2.19.1. The first outputs one JSON object per case, including the modular-symbol bins of the analytic comparisons. The second computes the Kummer columns in symplectic bases using reduced Tate pairings on the full rational $q$-torsion. The third checks a character satisfying the two additional splitting conditions in the converse proof.

~~~sh
gp -fq verified_data/mt_converse/verify_regulator.gp
gp -fq verified_data/mt_converse/verify_kummer.gp
gp -fq verified_data/mt_converse/verify_character_witness.gp
~~~

At $q=5,r=2{,}715{,}851,g=2$, the fifth powers of 1,374,966 and 237,622 modulo $r$ are $5$ and $389$, respectively. The finite group has invariant factors $542790,5$. The two reductions are independent and $w_r^2=1$. The five exact integral symbol sums are $(-508,336,-82,-82,336)$, giving $h_r=3$. The resultant of their inverse-ray polynomial with $\Phi_5$ is $34{,}158{,}432{,}400$, of 5-adic valuation 2. Since 5 is totally ramified with residue degree one in $\mathbf Q(\zeta_5)$, this independently certifies the predicted uniformizer valuation 2. [Character verifier](../verified_data/mt_converse/verify_character_witness.gp) · [Exact character receipt](../verified_data/mt_converse/character_witness.jsonl)

In addition to the conductor above, thirteen eligible cases at $q=3,5,7,11,13$ give $h_r=-2w_r^2$ by exact symbol sums. Two additional local controls test heights without the eligibility restriction. In particular at $q=3,r=523$, $D\simeq C_{54}\oplus C_9$, the height matrix on $54P,18Q$ is $\left(\begin{smallmatrix}2&0\\1&1\end{smallmatrix}\right)$, the rational weight on this sublattice is $1/2$, and $w_r^2=h_r=1\bmod3$. The calculation checks all four heights using rational denominators. These explicit $q=3$ examples lie outside the determinant theorem’s $q>3$ range. The programs share the minimal model, PARI elliptic arithmetic, ray generators and root conventions. The symbol calculation shares the normalized plus eigensymbol with the historical audit. The translated-divisor and four-denominator height computations check the local Tate implementation differently. All calculations use exact integers, rationals or finite fields; the error bound for the residues is zero. The global theorem deductions are mathematical arguments, independent of these numerical tests. No literature priority is claimed.

[Height and modular-symbol verifier](../verified_data/mt_converse/verify_regulator.gp) · [Kummer verifier](../verified_data/mt_converse/verify_kummer.gp) · [Height and symbol receipt](../verified_data/mt_converse/regulator_receipt.jsonl) · [Kummer receipt](../verified_data/mt_converse/kummer_receipt.jsonl)
