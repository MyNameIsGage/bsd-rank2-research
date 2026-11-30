# Adjoint contraction and two-prime Kolyvagin derivatives on 389a1

30 November 2026

**Neither operation supplies the requested global classes.** The adjoint contraction of two 1-cocycles produces a 2-cocycle. Both Kummer inputs give nonzero degree-two classes in the three examples below. The two-prime Kato derivative descends to a degree-one class with singular residue $(0,0)$ at each split prime. For $q=7,11,13$, a third-prime reciprocity argument proves that the bare descended class itself is zero. With the stated auxiliary factors, the untwisted derivative also vanishes by the Euler-system norm relations.

Throughout, $E:y^2+y=x^3+x^2-2x$, $W=E[q]$, $P=(0,0)$ and $Q=(1,0)$. Write $L_v$ for the local Kummer image. The group $H^1_{A_q,r}$ imposes $L_v$ outside $A_q\cup\{r\}$ and allows arbitrary localizations there. At good $r\ne q$ splitting completely in $\mathbf Q(W)$, $L_r=H^1_{\rm ur}(\mathbf Q_r,W)$. Evaluation on a tame generator identifies $H^1(\mathbf Q_r,W)/L_r$ with a plane over $\mathbf F_q$. Neither argument below uses the order of $\Sha[q]$ or surjectivity of the full relaxed Selmer group. [Project handoff](../ORCHESTRATOR_HANDOFF.md) · [Level-raising report, pp. 4–9 and 12–13](<Level raising on 389a1.pdf>)

## The adjoint contraction

Put $D=\operatorname{ad}^0(W)$ with the conjugation action. The central scalar $-I$ fixes $D$. This removes the scalar obstruction for adjoint coefficients. An actual source of classes is a pair of fixed-determinant lifts with the same residual representation. In compatible bases over $\mathbf Z/q^2$, write $\rho'(g)\rho(g)^{-1}=1+q\,c(g)$. Multiplicativity makes $c$ an adjoint 1-cocycle, and equality of determinants gives trace zero. In a coefficient DVR the same construction uses the first differing uniformizer digit and its residue field. Agreement modulo $q$ suffices for the displayed difference. Full agreement with the seed modulo $q^2$ would make that difference zero, and the archived Steinberg trace tests exclude such agreement at all three levels. The sign branch and the comparison lift matter. [Level-raising report, pp. 5–8](<Level raising on 389a1.pdf>)

For $R=P,Q$ choose $q\widetilde R=R$ and write $b_R(g)=g\widetilde R-\widetilde R$. The natural action $D\otimes W\to W$ gives the inhomogeneous cup representative

$$
(c\smile b_R)(g,h)=c(g)\,g b_R(h),\qquad [c\smile b_R]\in H^2(\mathbf Q,W).
$$

Its meaning is explicit. Give $W\oplus W$ the action $g(u,v)=(gu+c(g)gv,gv)$. The connecting map of this self-extension sends $[b_R]$ to $[c\smile b_R]$, as one sees by lifting $b_R$ to $(0,b_R)$ and taking its coboundary. A nonzero localization therefore obstructs lifting the Kummer class to the self-extension. The residue map $\partial_r$ in the question takes a global **degree-one** class as input. Neither $\partial_r$ nor membership in $H^1_{A_q,r}$ is defined on these cups. [Milne, *Class Field Theory*, II §1, cup-products](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=81)

### Exact local evaluations

Fix arithmetic Frobenius $F$ and a tame $q$-generator $\tau$ at $r$. Let $u,t$ be local characters with $u(F)=t(\tau)=1$ and $u(\tau)=t(F)=0$. They exist since $r\equiv1\bmod q$. Orient $H^2(\mathbf Q_r,\mathbf F_q)$ by taking $t\smile u$ to $1$. Local duality makes this a generator, and $u\smile u=0$ for odd $q$. Both $D$ and $W$ are trivial on $G_{\mathbf Q_r}$. Writing $X=c(\tau)$ and $v_R=b_R(F)$, good reduction gives $b_R|_{G_{\mathbf Q_r}}=v_R u$. Consequently

$$
\operatorname{loc}_r(c\smile b_R)=(Xv_R)(t\smile u).
$$

These are the exact columns for **every** choice of $c$, by multiplying the two tabulated Kummer vectors by its own $X$. The last two columns specialize to one specified global adjoint class per row. Coordinates use the ordered torsion bases in the verification script.

| $q$ | $r$ | $\#E(\mathbf F_r)$ | $v_P$ | $v_Q$ | $\det[v_P,v_Q]$ mod $q$ | $Xv_P$ | $Xv_Q$ |
|---:|---:|---:|---|---|---:|---|---|
| 7 | 281 | 294 | $(4,0)$ | $(1,5)$ | 6 | $(1,6)$ | $(5,2)$ |
| 11 | 258919 | 258456 | $(4,1)$ | $(7,6)$ | 6 | $(4,10)$ | $(7,5)$ |
| 13 | 203659 | 202800 | $(5,1)$ | $(2,5)$ | 10 | $(5,12)$ | $(2,8)$ |

At 281, $X=\left(\begin{smallmatrix}2&2\\5&5\end{smallmatrix}\right)$ is the measured first tame inertia digit of the unique $\mathbf Q_7$-valued full-level eigenform, with the archive's tame normalization, relative to a lift unramified at $r$. The second cup column is five times the first. At 258919 and 203659 we specified $X=\operatorname{diag}(1,-1)$ on the all-positive **weak** mod-$q^2$ branch. The archived two-auxiliary form gives an unramified origin modulo $q^2$ at each $r$, and the signed tangent maps isomorphically to the three tame adjoint coordinates. Thus this choice specifies a global first-order difference. Its invertible $X$ rules out a characteristic-zero Steinberg lift of this weak character, since genuine Steinberg inertia satisfies $(\rho(\tau)-1)^2=0$. No individual embedding or exact ramification at both auxiliary primes is required for these weak examples. [Level-raising report, pp. 5–9](<Level raising on 389a1.pdf>) · [Full-level data](../verified_data/full_level_results.json)

All three Kummer determinants are units. For each fixed $c$ the span of its two **local degree-two values** is therefore $\operatorname{im}X$. Its dimensions in the examples are $1,2,2$. Each displayed column is nonzero, proving global nonvanishing of its corresponding cup. For any genuine nonzero first Steinberg inertia digit relative to a reference unramified at $r$, the same test gives dimension one over the common residue field.

There are two ways one could mistake these numbers for global singular residues. First, the pointwise product $d(g)=c(g)b_R(g)$ has additivity defect $d(\tau F)-d(\tau)-d(F)=Xv_R$, already nonzero in each example. Second, $g\mapsto c(g)v_R$ **is** a local 1-cocycle with tame value $Xv_R$, because $v_R$ is fixed by the local group. Its definition uses evaluation at this particular prime. The global group fixes no nonzero vector of $W$, as $-I$ belongs to the residual image. Giving these local vectors does not construct a global preimage meeting the other local conditions.

### Localizations at $q$ and 389

Local Tate duality and the Weil pairing identify $H^2(\mathbf Q_v,W)$ with the dual of $E(\mathbf Q_v)[q]$. At $q=7,11,13$ the exact orders of $E(\mathbf F_q)$ are $13,16,17$, respectively. Good reduction and the torsion-free formal group on $q\mathbf Z_q$ give $E(\mathbf Q_q)[q]=0$. At 389 the reduction is split multiplicative of type $I_1$. The component group is trivial, the nonsingular reduction has order $388$, and the formal group is pro-389. Hence $E(\mathbf Q_{389})[q]=0$ in each row. **Both degree-two localizations vanish** for every $c$. In degree one, the local Euler characteristic gives dimensions $2$ at $q$ and $0$ at 389. The Kummer line at $q$ has dimension $1$. The vanishing degree-two groups supply no element of that line. [Milne, *Arithmetic Duality Theorems*, I §2](https://www.jmilne.org/math/Books/ADTnot.pdf)

## The two-prime Kato derivative

Let $r_1,r_2$ be distinct good primes away from $q,389,A_q$, splitting completely in $\mathbf Q(W)$. Use the integral, norm-compatible Kato system for $T=T_qE$ in the cyclotomic tower. For integral smoothed elements choose fixed admissible smoothing parameters prime to $389q\,r_1r_2\ell_1\ell_2$. For squarefree $m$, let $K_m$ be the compositum of the maximal $q$-power subfields of $\mathbf Q(\mu_v)$ for $v\mid m$. Let $z_m$ be the conductor-$m$ class traced to $K_m$. In arithmetic Frobenius conventions the norm polynomial at a new good prime $v$ is

$$
C_v(Y)=1-(a_v/v)Y+v^{-1}Y^2.
$$

It acts at the lower conductor with $Y=\mathrm{Fr}_v^{-1}$ in its Galois group. This is the usual Euler factor for $E$ evaluated at $Y/v$. For $i=1,2$ set $d_i=(r_i-1)_q$ (the $q$-part), fix a ray group generator $\sigma_i$, and put $D_i=\sum_{j=1}^{d_i-1}j\sigma_i^j$, $N_i=\sum_{j=0}^{d_i-1}\sigma_i^j$. Then $(\sigma_i-1)D_i=d_i-N_i$. The product acts upstairs. A singular residue over $\mathbf Q_{r_i}$ refers to the descended residual class. [Kato, §13.1 and Example 13.3](https://www.numdam.org/article/AST_2004__295__117_0.pdf) · [Ota, Remark 3.12, explicit norm convention](https://arxiv.org/pdf/1509.00682#page=11)

### The residue with bare conductor $r_1r_2$

Write $\kappa_m$ for Rubin's derivative over $\mathbf Q$ with coefficients $T/qT=W$. At $m=r_1r_2$ its restriction to $K_m$ is $D_1D_2\bar z_m$. For the three residual primes the recorded image is $\mathrm{GL}_2(\mathbf F_q)$. Every abelian extension retains the commutator $\mathrm{SL}_2(\mathbf F_q)$ in the residual image, so $W^{G_{K_m}}=0$. Inflation–restriction gives unique descent from invariant classes. Rubin's admissibility at each $r_i$ holds since $q\mid d_i$, $q\mid C_{r_i}(1)=\#E(\mathbf F_{r_i})/r_i$ in $\mathbf Z_q$, and the base Hilbert layer of $\mathbf Q$ is trivial. Splitting in the other prime's ray field is unrestricted. [Rubin, Definitions 4.1.1 and 4.4.10, Lemma 4.4.13](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=82)

The lower class $\kappa_{r_2}$ is finite at $r_1$. Let $\beta_1$ evaluate that finite class at arithmetic Frobenius $F_1$ modulo $(F_1-1)W$, and let $\alpha_1$ evaluate the top singular class on the compatible lift of $\sigma_1$ to tame inertia. Rubin's local relation, applied with **lower index $r_2$**, gives

$$
\alpha_1(\partial_{r_1}\kappa_{r_1r_2})
 =Q_{r_1}(F_1^{-1})\,\beta_1(\operatorname{loc}_{r_1}\kappa_{r_2}),
\qquad (X-1)Q_{r_1}(X)=\overline C_{r_1}(X).
$$

Here $F_1=I$ on $W$, $r_1\equiv1$ and $a_{r_1}\equiv2\bmod q$. Thus $\overline C_{r_1}(X)=(1-X)^2$, $Q_{r_1}(X)=X-1$ and $Q_{r_1}(F_1^{-1})=0$ on the whole plane. **The residue at $r_1$ is exactly $(0,0)$ modulo $q$.** Interchanging the indices gives $(0,0)$ at $r_2$. The operator $D_2$ changes the lower class entering the comparison, while the local operator at $r_1$ is still applied once. Theorem 4.5.4 applies to the squarefree index. The additional rank-one condition of Corollary 4.5.5 concerns an isomorphism and fails at identity Frobenius. The residue calculation alone leaves the global bare class and its unramified components undetermined. [Rubin, Theorem 4.5.1, Lemma 4.5.2, Definition 4.5.3 and Theorem 4.5.4](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=96)

### Global vanishing at bare conductor for the three coefficient primes

Fix $q\in\{7,11,13\}$, any two eligible distinct split primes, and $m=r_1r_2$. Choose $0\ne\eta$ in the kernel of $E(\mathbf Q)/qE(\mathbf Q)\to L_q$. Such a class exists because the rational Kummer space has dimension two and $L_q$ has dimension one. Its image in $H^1(\mathbf Q,W)$ is nonzero by Kummer theory. We use the same integral Kato system at one further conductor, $mt$.

Suppose $\kappa_m\ne0$. Choose a fresh good prime $t$ where Frobenius acts as a nonidentity unipotent $U=1+J$ on $W$ and both $\kappa_m$ and $\eta$ have nonzero Frobenius values in $W/JW$. To see that this simultaneous choice is possible, restrict both classes to the kernel of the residual representation. Each restriction is a nonzero homomorphism onto $W$. Indeed, central $-I$ kills $H^1(\mathrm{GL}_2(\mathbf F_q),W)$, and $W$ is irreducible. The joint image is an $\mathbf F_q$-subspace of $W\oplus W$ surjecting onto both factors. Translating any lift of $U$ by this subspace, each unwanted zero in $W/JW$ excludes a proper affine hyperplane. Their union cannot exhaust the subspace since $q>2$. Chebotarev applied to the finite quotient defined by the representation and the two cocycles realizes a remaining conjugacy class, away from the conductor, $q$, 389, and the smoothing parameters. We have $t\equiv1$ and $a_t\equiv2\bmod q$, so $t$ is admissible. [Residual image checks](supersingular_ota_sweep.md) · [Prime selection argument](ota_rubin_audit.md)

Now pair $\kappa_{mt}$ with $\eta$ using the Weil pairing and global reciprocity. At each $r_i$, Rubin's local formula applied with lower index $(m/r_i)t$ gives zero singular part because $F_{r_i}=I$. The term at $q$ vanishes by the choice of $\eta$, and the ambient $H^1$ at 389 is zero. At the remaining finite places away from $t$, both localizations are in the self-annihilating Kummer condition. The real place contributes zero for odd $q$. At $t$, Rubin's comparison sends the nonzero finite localization of $\kappa_m$ to a nonzero singular localization of $\kappa_{mt}$. Its middle map is $U^{-1}-1=-J$, an isomorphism $W/JW\to\ker J$. The finite and singular lines pair perfectly, so this term pairs nontrivially with $\eta_t$. This contradicts the zero sum of local invariants. Therefore **$\kappa_{r_1r_2}=0$ globally** for these three $q$. The proof uses the full Euler system, rational points and residual image, independently of the size of $\Sha[q]$. [Rubin, IV.5.1](https://swc-math.github.io/aws/1999/99RubinES.pdf#page=77) · [Rubin, IV.5.3–5.5](https://swc-math.github.io/aws/1999/99RubinES.pdf#page=78) · [Milne, *Arithmetic Duality Theorems*, I §§4, 6](https://www.jmilne.org/math/Books/ADTnot.pdf)

### The conductor $r_1r_2\ell_1\ell_2$ in the question

For a class with coefficients $W$ over $\mathbf Q$, take the untwisted trace from the full conductor to $K_m$, $m=r_1r_2$, before descending. For the specified $A_q$ both $\ell_i-1$ are prime to $q$, so projecting to the trivial character in those directions differs from the trace by a unit. A nontrivial character would give a different coefficient system. The norm relations give

$$
z_m^{[A]}=
C_{\ell_1}(\gamma_{\ell_1}^{-1})C_{\ell_2}(\gamma_{\ell_2}^{-1})z_m,
\qquad \gamma_\ell=\operatorname{Fr}_\ell|_{K_m}.
$$

The two ray directions commute. By Rubin's descent just established, $Y=D_1D_2\bar z_m$ is Galois invariant. One can verify the precise step permitting evaluation at $1$ directly. For $j\ne i$, $D_j\bar z_{r_j}$ is invariant since $(\sigma_j-1)D_j\bar z_{r_j}=-N_j\bar z_{r_j}=-\operatorname{res}(\overline C_{r_j}(1)\bar z_1)=0$. Applying the norm relation again gives

$$
(\sigma_i-1)Y
 =-\operatorname{res}\!\left(\overline C_{r_i}(\mathrm{Fr}_{r_i}^{-1})D_j\bar z_{r_j}\right)
 =-\operatorname{res}\!\left(\overline C_{r_i}(1)D_j\bar z_{r_j}\right)=0 .
$$

Thus $D_1D_2\bar z_m^{[A]}=\overline C_{\ell_1}(1)\overline C_{\ell_2}(1)Y$. The auxiliary cardinalities are $(28,28)$ at $(23,31)$ for $q=7$, $(110,396)$ at $(103,373)$ for $q=11$, and $(13,117)$ at $(7,127)$ for $q=13$. Each scalar is $\#E(\mathbf F_\ell)/\ell=0\bmod q$. Already one auxiliary factor kills $Y$. By injective restriction the untwisted **global** derivative is zero. Consequently its localization is zero at $q$, 389 and both auxiliaries as well as at both split primes. This proof covers every eligible distinct split pair for each of these $q$ and $A_q$.

A raw upstairs class requires a descent before one can take its base-field residue. Even if a derivative formed in the full cyclotomic field descends directly to $\mathbf Q$, its descent here must be zero. The full field has degree prime to $q$ over $K_m$, so tracing the restriction of a rational class to $K_m$ multiplies its restriction there by a unit. If $D_i$ uses a generator of the full cyclic group of order $d_i h_i=r_i-1$, its image in the degree-$d_i$ quotient is $h_iD_i\bmod q$, by grouping exponents modulo $d_i$. Both $h_i$ are units. The trace computation therefore still forces zero.

## Verification and provenance

Run from the repository root with Python 3.10+ and assertions enabled, and with PARI/GP for the direct division-point check. The Python scripts use only the standard library.

~~~sh
python -B verified_data/adjoint_test/verify_local.py
python -B verified_data/adjoint_test/verify_mixed.py
gp -fq verified_data/adjoint_test/verify_division.gp
~~~

The local script enumerates points on the residue curve, certifies two independent rational $q$-torsion points and evaluates reduced Tate pairings by Miller functions. The Weil pairing on the ordered basis sets the discrete-log convention. For $qH=R$, the pairings give the coordinates of $FH-H$. Applying the same procedure to the two basis points recovers **both columns** of the archived $(F-I)/q$ matrix on $E[q^2]$. That matrix is checked only after the calculation. The model, ordered torsion bases, arithmetic Frobenius convention and the measured inertia at 281 are shared historical inputs. The earlier PARI work also used pairings in its checks. The Python calculation does not independently reconstruct the global eigenform or the weak tangent isomorphism. All reported residues and ranks use exact finite arithmetic, with zero rounding error. [Local verifier](../verified_data/adjoint_test/verify_local.py) · [Recorded local output](../verified_data/adjoint_test/verify_local.log)

An independent PARI/GP calculation factors the equation for $x([q]H)=x(R)$ for each of $R=P,Q$. It constructs $H$ over $\mathbf F_{r^q}$, checks $[q]H=R$ and computes $F_rH-H$ by raising both coordinates to the $r$th power and subtracting $H$. All six vectors agree with the pairing calculation. The two methods share the curve, rational points, primes and ordered torsion bases. The PARI calculation uses the expected vectors only for its final comparisons. The local and mixed Python checks passed with CPython 3.13.16, and the independent check passed with PARI/GP 2.19.1. [Direct division-point verifier](../verified_data/adjoint_test/verify_division.gp)

The mixed script tests the norm factors in the full residual product group ring and checks torsion bases at both primes. Each exponent pair below gives $\operatorname{Fr}_{r_1}$ in $K_{r_2}$ followed by $\operatorname{Fr}_{r_2}$ in $K_{r_1}$, using the least positive primitive root at each modulus. The final column is the scalar multiplying $N_1N_2$ in $D_1D_2\overline C_{\ell_1}(\gamma_{\ell_1}^{-1})\overline C_{\ell_2}(\gamma_{\ell_2}^{-1})$. All three operators survive in the group ring. Their action on $\bar z_m$ is zero by the norm relations. No numerical evaluation of a global Kato cocycle enters the proof. [Mixed verifier](../verified_data/adjoint_test/verify_mixed.py)

| $q$ | $(r_1,r_2)$ | $(d_1,d_2)$ | Cross exponents | Norm scalar mod $q$ |
|---:|---|---|---|---:|
| 7 | $(281,38711)$ | $(7,49)$ | $(11,0)$ | 1 |
| 11 | $(258919,886667)$ | $(11,11)$ | $(9,9)$ | 5 |
| 13 | $(203659,232571)$ | $(13,13)$ | $(4,1)$ | 4 |

**Research status, 30 November 2026.** The cohomological grading and Rubin comparison are standard. The authoring tree identified in the handoff already contains the auxiliary mixed-derivative proof in the section “Once at each of two split primes” of its higher-derivatives report. The explicit $P,Q$ cup columns use the archived level-raising measurements. This follow-up adds direct division-point verification and applies the audit's one-prime reciprocity argument to the bare two-prime derivative. The global vanishing is a deduction from the cited theorems. It carries no literature priority claim. The construction of global elliptic classes spanning the required singular planes remains open here. [Earlier board result](https://github.com/MyNameIsGage/bsd-rank2-research/commit/b81ed65b0751aeb64cfec3aaf2e8c7ac7ee7f428) · [Open problems](../OPEN_PROBLEMS.md)
