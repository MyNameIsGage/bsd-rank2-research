# Lifting Kummer classes and differentiating twice at one split prime

30 November 2026 · $E=389\mathrm a1$, $y^2+y=x^3+x^2-2x$, $P=(0,0)$, $Q=(1,0)$

**The adjoint extension obstructs both lifts. The single-prime second derivative has nonzero tame residue.** For the normalized Kato class of bare conductor $r$, the three residues computed below are $(4,2)\bmod7$, $(4,10)\bmod11$ and $(6,7)\bmod13$ in explicitly specified local dual bases. Each descended class fails the Kummer condition at its coefficient prime $q$. Thus these examples answer the nonvanishing question and still leave the proposed relaxed Selmer construction open. All arguments are independent of $\Sha[q]$.

## The four-dimensional extension and its obstruction

Write $k=\mathbf F_q$, $W=E[q]$, $A(g)=\bar\rho_E(g)$ and $c=c_{\rm ad}$. Choose a cocycle representative in $\operatorname{End}_k W$ from the fixed-determinant first difference of the two lifts in compatible bases. For lifts over $\mathbf Z/q^2$ this means $\rho'(g)\rho(g)^{-1}=1+q\,c(g)$. The cocycle law is $c(gh)=c(g)+A(g)c(h)A(g)^{-1}$. Set $V_c=W\oplus W$ with inclusion $u\mapsto(u,0)$, projection $(u,v)\mapsto v$, and let each $g\in G_{\mathbf Q}$ act by the matrix

$$
\rho_{V_c}(g)=
\begin{pmatrix} A(g)&c(g)A(g)\\0&A(g)\end{pmatrix}.
$$

Block multiplication gives $\rho_{V_c}(gh)=\rho_{V_c}(g)\rho_{V_c}(h)$. Changing $c$ by a coboundary conjugates this matrix by a block upper unitriangular matrix. This describes the extension up to the usual equivalence fixing its submodule and quotient. Equivalently it is the action $(1+\epsilon c(g))A(g)$ on the dual-number module, with $\epsilon^2=0$, viewed over $k$. It encodes the **relative deformation**. The underlying group of a free rank-two $\mathbf Z/q^2$ lattice has exponent $q^2$, whereas $V_c$ has exponent $q$. Quotienting the matrix image by central scalars would also discard the action of $-I$ on each copy of $W$.

Write $b_R(g)=g(R/q)-R/q$ for a Kummer cocycle. A lift $(a,b_R)$ is a 1-cocycle precisely if $d a(g,h)=-c(g)A(g)b_R(h)$. Thus the connecting map in the long exact sequence is $\delta[b_R]=[c\smile b_R]$, and lifting is equivalent to $\delta[b_R]=0$ globally. At a split $r$, let $X=c(\tau)$ for the normalized tame generator, and $v_R=b_R(F)$ for arithmetic Frobenius. With the inertia-first orientation of the previous report, the local obstruction is $Xv_R$. At other good primes away from $q,A_q,r$, both cocycles are unramified, so their cup factors through a group of $q$-cohomological dimension one. At $q$ and 389 the local $H^2$ groups themselves vanish in these examples. [Previous computation and local hypotheses](adjoint_and_double_derivative.md)

| $(q,r)$ | Choice of adjoint inertia $X$ | $\operatorname{loc}_r\delta[b_P]$ | $\operatorname{loc}_r\delta[b_Q]$ | Kernel on the $P,Q$ plane at $r$ |
|---|---|---|---|---|
| $(7,281)$ | Rational eigenform, rows $(2,2),(5,5)$ | $(1,6)$ | $(5,2)$ | $k(2P+Q)$ |
| $(11,258919)$ | All-positive weak lift, $\operatorname{diag}(1,-1)$ | $(4,10)$ | $(7,5)$ | $0$ |
| $(13,203659)$ | All-positive weak lift, $\operatorname{diag}(1,-1)$ | $(5,12)$ | $(2,8)$ | $0$ |

Neither $[b_P]$ nor $[b_Q]$ lifts even locally at $r$ in any row. At 11 and 13 this holds for every nonzero combination. At 7 the displayed kernel is a **local** kernel. The test gives no global lift on that line. A lift differing by a coboundary has the same obstruction. No elliptic class with a prescribed tame value follows from the failed lifting equation. Poitou–Tate duality itself requires no vanishing assumption. A proof that the whole relaxed group surjects would require control of the dual localization, a different question. [Affine cocycle check](../verified_data/lifting_test/verify_lifting.py) · [Local–global duality](https://www.jmilne.org/math/Books/ADTnot.pdf)

## Bare conductor $r$ and the correct norm relation

For the derivative take $q=7,11,13$, $r\nmid389q$ split in $\mathbf Q(W)$, $q^2\mid r-1$. Let $K$ be the degree-$d=(r-1)_q$ subfield of $\mathbf Q(\mu_r)$, $\sigma$ a generator of $\operatorname{Gal}(K/\mathbf Q)$, $x=\sigma-1$ and $N=\sum_{i=0}^{d-1}\sigma^i$. Use $T=T_qE$ and the cyclotomic Kato Euler system traced to these ray fields, with the primitive even period normalization specified below. All conductors here are **bare**, with no $\ell_1,\ell_2$ inserted. This changes the input from the auxiliary-projected zero in the [two-prime report](adjoint_and_double_derivative.md).

For the usual Kato norm convention $P_r(X)=1-a_rX+rX^2$, put $C_r(Y)=P_r(Y/r)$. At lower conductor 1 the Frobenius on the field of definition is the identity. The integral identities and their consequence modulo $q^2$ are

$$
\operatorname{cor}_{K/\mathbf Q} z_r=C_r(1)z_1,\qquad
N z_r=\operatorname{res}_{K/\mathbf Q}(C_r(1)z_1),\qquad
C_r(1)=\#E(\mathbf F_r)/r\equiv0\pmod{q^2}.
$$

The divisibility follows from $E[q]\subset E(\mathbf F_r)$. The proposed equation $P_r(r^{-1}\sigma^{-1})z_r=\operatorname{res}z_1$ uses the upper **ramified** ray generator in place of lower-conductor Frobenius and reverses the norm operation. At our primes $C_r(Y)\equiv(1-Y)^2\bmod q^2$, but this polynomial congruence does not give that equation. [Kato, §13.1 and Example 13.3](https://www.numdam.org/article/AST_2004__295__117_0.pdf) · [Ota, Remark 3.12](https://arxiv.org/pdf/1509.00682#page=11)

Set $D_1=\sum_{i=1}^{d-1}i\sigma^i$ and $D_2=\sum_{i=1}^{d-1}\binom i2\sigma^i$. Cyclically shifting the summation index gives the integral identities

$$
xD_1=d-N,\qquad xD_2=\binom d2-\sigma D_1.
$$

In particular $xD_2\bar z_r=-\sigma D_1\bar z_r$ for reduction modulo $q$. The residual image is $\mathrm{GL}_2(k)$ in the three cases. Its commutator survives restriction to abelian $K$, so $W^{G_K}=0$. Inflation–restriction identifies $H^1(\mathbf Q,W)$ with $H^1(K,W)^{\operatorname{Gal}(K/\mathbf Q)}$. Thus $D_2\bar z_r$ descends uniquely precisely when $D_1\bar z_r=0$ in cohomology. The norm alone does not prove this. For instance, in the regular group ring with $z=x$ one has $Nz=0$ integrally but $D_1z=-N\bmod q$. [Exact group-ring controls](../verified_data/lifting_test/verify_second.py)

### Why the first derivative vanishes globally here

The following argument uses the full Euler system. Let $k_r$ be Rubin's degree-one, **first** derivative at $r$, with restriction $D_1\bar z_r$. Since $\dim E(\mathbf Q_q)/q=1$ and $P,Q$ are a rational basis, there exists a nonzero global Kummer class $\eta$ with $\eta_q=0$. It is finite at every place. Suppose $k_r\ne0$.

Choose a good auxiliary prime $t$ with nonidentity unipotent Frobenius $U=1+J$ on $W$ such that both $\eta$ and $k_r$ have nonzero Frobenius evaluations in $W/JW$ at $t$. Here is the existence argument. Put $K_0=\mathbf Q(W)$. The central scalar $-I$ implies $H^1(\operatorname{Gal}(K_0/\mathbf Q),W)=0$. Consequently the restrictions to $G_{K_0}$ of both nonzero classes are nonzero equivariant homomorphisms onto the simple module $W$. Their joint image in $W^2$ is a $k$-space surjecting onto each factor. On the lifts of $U$, each vanishing condition in $W/JW$ therefore cuts out one proper affine hyperplane of translations. Two such hyperplanes cannot cover that space for $q>2$. Chebotarev realizes an allowed lift in the finite extension cut out by the two cocycles and $W$, avoiding the finitely many bad primes. Nonvanishing in the Frobenius quotient is invariant under conjugacy.

The squarefree index $rt$ is Rubin-admissible at modulus $q$. At both primes determinant one gives the required ray-degree divisibility, the Euler factor at 1 vanishes modulo $q$, and the base Hilbert layer is $\mathbf Q$. Apply Rubin's local comparison to $k_{rt}$:

- At $r$, residual Frobenius is $I$, and the comparison operator $F^{-1}-1$ is zero on every input. Thus $k_{rt}$ is finite at $r$.
- At $t$, the same polynomial yields $U^{-1}-1=-J$. It is an isomorphism $W/JW\longrightarrow\ker J$. The lower input is $(k_r)_t$, so $\partial_t k_{rt}\ne0$.

Pair $k_{rt}$ globally with $\eta$. The term at $q$ vanishes by strictness of $\eta$, the term at $r$ by finiteness, and all terms away from $q,r,t$ by Rubin's finite local conditions and Kummer self-duality (at 389 the ambient $H^1$ is zero). At $t$ a nonzero finite vector pairs nontrivially with a nonzero singular vector because both spaces are lines in perfect duality. This contradicts global reciprocity. Hence $k_r=0$, and the second derivative has a unique descent $k^{(2)}\in H^1(\mathbf Q,W)$. This proof uses a single nonzero strict rational Kummer class. It neither counts Selmer classes nor applies a cyclic-coinvariants hypothesis at $r$. [Rubin, Lemma 4.4.13, Theorems 4.5.1 and 4.5.4](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=95) · [Milne, global reciprocity](https://www.jmilne.org/math/Books/ADTnot.pdf)

### Exact tame value

There is a cochain formula even if the rational points do not span the local Kummer plane at a particular $r$. Fix a tame inertia lift $s$ of $\sigma$, let $H=G_K$, and take an integral cocycle $f$ representing $z_r$. Put $(Cf)(h)=s f(s^{-1}hs)$ and $(d_H b)(h)=(h-1)b$. On $H$, $D_1\bar f=d_H b$ for a unique $b\in W$ by the preceding proof. Integral local cocycles on $T$ vanish on inertia at this good prime: a tame inertia value would require a Frobenius eigenvalue $r$ on $T$, whereas the eigenvalues have absolute value $\sqrt r$. In particular $f(s^d)=0$, and $C^df=f$. Choose a representative $k$ of the descent restricting to $D_2\bar f$. The cocycle law gives $d_H k(s)=(C-1)D_2\bar f=-C d_H b=-d_H b$. Thus

$$
\partial_r k^{(2)}(s)=-b
  =\tfrac12(D_1\bar f)(h_0)\quad\text{for any }h_0\in H\text{ acting as }-I\text{ on }W .
$$

Such $h_0$ exists in the commutator image. A change of representative leaves the tame value unchanged. This formula explains why local norm information alone is insufficient. To **evaluate** it in the examples, the following reciprocity calculation uses only modular symbols and rational points.

### Computing the residue by reciprocity

For these $q\ge5$, the residual $\mathrm{GL}_2$ image lifts to an image containing $\mathrm{SL}_2(\mathbf Z_q)$ by the standard lifting lemma, and the cyclotomic determinant is surjective. Thus the $q$-adic image is full. Use the plus Kato class calibrated by Ota's Theorem 5.9 with the Néron differential $dx/(2y+1)$. Ota uses a modified Euler polynomial. At prime conductor, Rubin's change of polynomials adds an integral multiple of $\operatorname{res} z_1$ to the normalized usual class. On this invariant correction $D_j$ acts by $\binom d{j+1}$ for $j=1,2$, zero even modulo $q^2$ since $q\ge7$. This identifies the relevant derivatives across the two conventions. A further rescaling of the Kato system multiplies the residues by the same scalar. [Rubin, Lemma 9.6.1](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=191) · [Ota, §5.3](https://arxiv.org/pdf/1509.00682#page=32)

Write $\langle\ ,\ \rangle_v$ for the point-first local Tate pairing with the Weil pairing and local invariant, using Ota's sign in (5.7). Identify $\frac1q\mathbf Z/\mathbf Z$ with $k$ by $a/q\mapsto a$. At $q$, Ota's formal point $c_1$ has logarithm $q/n_q$, $n_q=\#E(\mathbf F_q)$, and $\operatorname{Tr}_{K/\mathbf Q}c_r=-c_1$ (semilocal trace at $q$). Since $q\nmid n_q$, $c_1$ generates $E(\mathbf Q_q)/q$. Write $\lambda_R=\log_{\widehat E}([n_q]R)/q\bmod q$, so $R=\lambda_R c_1$ locally modulo $q$. For $R=P,Q$ the verifier computes $\lambda_R$ from $-x([n_q]R)/y([n_q]R)$, since the formal logarithm agrees with this parameter modulo $q^2$ on $q\mathbf Z_q$. [Ota, Definition 5.6 and Proposition 5.7](https://arxiv.org/pdf/1509.00682#page=30)

Take $\sigma$ to be the coset of the specified primitive root $g\bmod r$. Let $\theta_r$ be Ota's Mazur–Tate element projected to $\operatorname{Gal}(K/\mathbf Q)$, and put $h_2=[Y^2]\bar\theta_r$, $Y=\sigma^{-1}-1$. Ota's equality $\theta_r=\sum_i(c_r,\sigma^{-i}z_r)\sigma^i$ gives $h_2=(c_r,D_2\bar z_r)$ by binomial expansion in $Y$ modulo $q$. The coefficient is unambiguous in $k[Y]/Y^d$. This equality uses no cyclicity assumption on $E(\mathbf F_r)[q]$. By the projection formula it gives $\langle c_1,k^{(2)}_q\rangle_q=-h_2$. [Ota, Definition 5.11 and Corollary 5.13](https://arxiv.org/pdf/1509.00682#page=33)

Away from $q,r$, the descended class is finite: at good $v$ the ray field is unramified and restriction preserves the inertia subgroup. If the residue field upstairs has size $u$, any nonzero integral tame value would require a Frobenius eigenvalue $u$, while the eigenvalues have absolute value $\sqrt u$. The integral class and its conjugates therefore vanish on inertia. The $389$ and archimedean groups vanish for these $q$. Global reciprocity with the rational Kummer class of $R$ now gives

$$
\boxed{\ \langle b_R,\partial_r k^{(2)}\rangle_r
    =-\langle b_R,k^{(2)}_q\rangle_q=\lambda_R h_2\quad\text{in }k.\ }
$$

Whenever $P,Q$ span $E(\mathbf F_r)/q$, these two evaluations **are coordinates on the entire singular quotient**, by local duality. This convention specifies the tame class without an additional choice of a primitive $q$th root of unity. For other $r$ the boxed equality computes the restriction of its pairing to the rational-point image, and the cochain formula still gives the full tame value.

| $q$ | Eligible $r$ | $g$ | $\#E(\mathbf F_r)$ | $h_2\bmod q$ | $(\lambda_P,\lambda_Q)$ | $\partial_r k^{(2)}$ in the $P,Q$ dual basis |
|---:|---:|---:|---:|---:|---|---|
| 7 | 38711 | 7 | 38906 | 6 | $(3,5)$ | **$(4,2)$** |
| 11 | 2678941 | 2 | 2677367 | 9 | $(9,6)$ | **$(4,10)$** |
| 13 | 6016063 | 3 | 6015893 | 6 | $(1,12)$ | **$(6,7)$** |

In every row $d=q^2$. Writing $\#E(\mathbf F_r)=q^2m$ gives $q\nmid m$. The verified $[m]P,[m]Q$ are independent points of order $q$, which proves both residual splitting and the asserted basis property. The zeroth and first modular-symbol moments vanish modulo $q$ in all three rows, so the quadratic moment in $\sigma-1$ agrees with that in $\sigma^{-1}-1$. At $38711$, for example, the exact symbol sums by exponent modulo seven are $(12,12,-2,-10,0,-10,-2)$. Weighting the bins by $\binom j2$ gives $6\bmod7$.

Every displayed $h_2$ is a unit, proving that the second derivative has nonzero singular localization at **both** $q$ and $r$. It therefore fails membership in $H^1_{A_q,r}$ in every example. In fact, at these $r$ any class finite everywhere outside $r$, including at $q$ and both auxiliaries, has zero tame residue by reciprocity with $P,Q$. The congruence $r\equiv1\bmod q^2$ has relative density $1/q$ among primes split in $\mathbf Q(W)$ for these residual images: the maximal abelian subfield of $\mathbf Q(W)$ is $\mathbf Q(\mu_q)$ by the determinant and commutator, and the additional cyclotomic layer has degree $q$. This counts eligible primes. It gives no density for nonzero residues satisfying the Selmer conditions.

## Reproduction and scope

From the repository root run the following commands. The Python scripts use the standard library. The GP script uses PARI/GP. In Windows PowerShell invoke the executable as `gp.exe`.

~~~sh
python -B verified_data/lifting_test/verify_lifting.py
python -B verified_data/lifting_test/verify_second.py
python -B verified_data/lifting_test/verify_theta.py
gp -fq verified_data/lifting_test/verify_symbols.gp
~~~

The CPython 3.13.16 calculation evaluates the oriented path $\infty\to a/r$ for every $1\le a<r$ using the archived 390-entry level-389 Manin table. PARI/GP 2.19.1 independently evaluates the paths directly with `mseval`. All bins and moments agree. Both calculations use the same curve, primitive roots and PARI normalization of the underlying plus eigensymbol. They sum over **all** units. The positive discriminant gives two real components, so the positive period in Ota's definition is the real identity-component period used by `msfromell`. The odd symbol cancels in the odd-order ray quotient. All inputs for the finite computations are exact integers or rationals, and the rounding error is zero. [Manin table](../verified_data/prime16231/manin_table.json) · [Ota, Definition 2.1](https://arxiv.org/pdf/1509.00682#page=5) · [PARI normalization](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

The previous report establishes the first-order adjoint data and the zero at distinct split primes. The historical authoring report `outputs/Higher Kolyvagin derivatives.md` obtained the bare second-order descent criterion and conditional cochain formula. The strict Kummer argument above proves descent for the three residual primes, and the symbol calculations evaluate three bare tame residues. The [verifiers](../verified_data/lifting_test/) check the arithmetic inputs. Descent and the passage from moments to residues are mathematical deductions. These fixed-prime findings have no external review or priority claim.
