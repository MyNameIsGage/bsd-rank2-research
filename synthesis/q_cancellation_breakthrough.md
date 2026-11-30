# Cancelling the singular localization at the coefficient prime

30 November 2026. Let $E=389\mathrm a1$ have equation $y^2+y=x^3+x^2-2x$, with rational basis $P=(0,0)$, $Q=(1,0)$. Write $k=\mathbf F_q$, $W=E[q]$, and $L_v=E(\mathbf Q_v)/q$ inside $H^1(\mathbf Q_v,W)$. Use the point-first local Tate pairing and the identification $a/q\mapsto a$ of its values with $k$.

**All three pairs cancel at $q$ and retain nonzero residues at both split primes.** The pairwise Poitou–Tate equations by themselves give no bound on $\Sha(E)[q]$. There is a stronger, separate deduction using the full Kato Euler system. One nonzero quadratic moment in each row forces $\Sha(E)[q]=0$ at that particular $q$. It uses finite–singular comparison at a further prime with one-dimensional finite local cohomology. At the prescribed auxiliaries $A_q$, the tested conductor and smoothing operations give a zero-dimensional span of residues after imposing $L_q$. The starting calculation is [the single-prime report](lifting_and_second_derivative.md), commit [1ebfa22](https://github.com/MyNameIsGage/bsd-rank2-research/commit/1ebfa2294d84feae04fa3a4231d3f38032c3c9c4).

## Six descended classes and three cancellations

For a good $r\ne q$ split in $\mathbf Q(W)$ with $q^2\mid r-1$, put $d=(r-1)_q$, and let $K_r$ be the degree-$d$ subfield of $\mathbf Q(\mu_r)$. Take $\sigma_r$ to be the image of the specified least primitive root $g\bmod r$. The integral Kato system uses the even eigensymbol, the Néron differential $dx/(2y+1)$, and the positive real identity-component period. Define

$$
 D_{j,r}=\sum_{i=0}^{d-1}\binom{i}{j}\sigma_r^i,\qquad
 c_r=\operatorname{res}_{K_r/\mathbf Q}^{-1}(D_{2,r}\bar z_r),\qquad
 h_r=[Y^2]\bar\theta_r,\quad Y=\sigma_r^{-1}-1.
$$

Here $z_r$ has bare conductor $r$, and $\theta_r$ is the Mazur–Tate element projected to the $q$-primary ray group. This specifies the global cohomology class uniquely. The previous proof of $D_{1,r}\bar z_r=0$ uses a rational Kummer class strict at $q$, Rubin's squarefree comparison and global reciprocity. Thus $(\sigma_r-1)D_{2,r}\bar z_r=-\sigma_rD_{1,r}\bar z_r=0$. Restriction is an isomorphism onto invariants because $W^{G_{K_r}}=0$ (the residual image over an abelian field contains $\mathrm{SL}_2(k)$). This proof applies to the new primes as well, including the degree-$11^3$ ray field. In the cochain description of the [starting report](lifting_and_second_derivative.md), if $f$ represents $z_r$, $D_{1,r}\bar f=d_{G_{K_r}}b$, and $s$ is the chosen tame lift of $\sigma_r$, the representative restricting to $D_{2,r}\bar f$ has value $-b$ on $s$.

Let $u_q$ be Ota's formal point, denoted $c_1$ in that paper. Its logarithm is $q/n_q$, where $n_q=\#E(\mathbf F_q)=13,16,17$ for $q=7,11,13$. It generates $L_q$, which has dimension one and is its own annihilator. Write $\lambda_R=\log_{\widehat E}([n_q]R)/q\bmod q$, so that $R=\lambda_R u_q$ in $L_q$. Ota's local reciprocity formula and $\operatorname{Tr}u_r=-u_q$ give $\langle u_q,c_r\rangle_q=-h_r$. Global reciprocity with a rational Kummer class then gives

$$
  \langle R,\partial_r c_r\rangle_r=\lambda_R h_r.
$$

All other terms vanish. At good $v\ne q,r$, the ray field is unramified and restriction preserves inertia. The integral local cocycle is unramified there. Over a residue field of size $u$, a nonzero tame value in $T_qE$ would require an eigenvalue $u$ of Frobenius, whose actual eigenvalues have absolute value $\sqrt u$. Thus the descent is Kummer at both primes of $A_q$ and at every other such $v$. At 389 the split type $I_1$ gives trivial component group and torus of order $388$ over the residue field. This gives $W^{G_{389}}=0$ for these $q$, and the local Euler characteristic and duality give $H^1(\mathbf Q_{389},W)=0$. The real place has zero $H^1$ for odd $q$. [Ota, Definition 5.6, Proposition 5.7 and Corollary 5.13](https://arxiv.org/pdf/1509.00682#page=30) · [Local Tate duality](https://www.jmilne.org/math/Books/ADTnot.pdf)

| $q$ | $r$ | $d$ | $g$ | $\#E(\mathbf F_r)$ | $h_r$ | $(\lambda_P,\lambda_Q)$ | $\partial_r c_r$ |
|---:|---:|---:|---:|---:|---:|---|---|
| 7 | 38,711 | 49 | 7 | 38,906 | 6 | (3,5) | (4,2) |
| 7 | 1,655,123 | 49 | 2 | 1,655,906 | 5 | (3,5) | (1,4) |
| 11 | 2,678,941 | 121 | 2 | 2,677,367 | 9 | (9,6) | (4,10) |
| 11 | 4,080,847 | 1,331 | 3 | 4,079,636 | 9 | (9,6) | (4,10) |
| 13 | 6,016,063 | 169 | 3 | 6,015,893 | 6 | (1,12) | (6,7) |
| 13 | 8,089,693 | 169 | 2 | 8,089,185 | 5 | (1,12) | (5,8) |

The integer sums can be checked directly. Let $M^+(a/r)$ be the normalized plus modular symbol along $\infty\to a/r$ and $j(a)=(-\log_g a)\bmod q$ in $\{0,\dots,q-1\}$. Then

$$
 h_r=\sum_{a=1}^{r-1}\binom{j(a)}2 M^+(a/r)\pmod q .
$$

This is the binomial expansion of the projected Mazur–Tate element. Since $q>2$, reduction of the exponent modulo $q$ preserves all three coefficients through degree two. At $q=7$, $r_2=1,655,123$, the sums grouped by **positive** discrete logarithm modulo 7 are $(-52,196,694,-864,-864,694,196)$. Weighting the bins by the inverse-exponent formula gives $h_{r_2}=5\bmod7$.

Each last entry consists of the pairings with $P,Q$ at **that prime**. These give full coordinates on its singular plane. Indeed $m=\#E(\mathbf F_r)/q^2$ is prime to $q$, and $[m]P,[m]Q$ are independent points of order $q$ in every row. This proves both residual splitting and the local basis assertion. The verifiers print the points. For $r=4,080,847$ the ray degree is $1,331$ while the $11$-part of the elliptic group order is $121$.

Index the two rows for each $q$ by $1,2$. Since $h_{r_2}\ne0$, there is exactly one $\alpha=h_{r_1}/h_{r_2}\in k$ for which $b=c_{r_1}-\alpha c_{r_2}$ satisfies $L_q$. Indeed $\langle u_q,b\rangle_q=-h_{r_1}+\alpha h_{r_2}=0$. The other summand is finite at each distinguished prime, so the residues there are exactly $\partial_{r_1}c_{r_1}$ and $-\alpha\partial_{r_2}c_{r_2}$. At every remaining place the two finite localizations add inside $L_v$. This proves the claimed global local conditions, without asserting that the finite localization at $q$ itself is zero.

| $q$ | $(r_1,r_2)$ | $\alpha$ | $\partial_{r_1}b$ | $\partial_{r_2}b$ |
|---:|---|---:|---|---|
| 7 | (38,711; 1,655,123) | 4 | (4,2) | (3,5) |
| 11 | (2,678,941; 4,080,847) | 1 | (4,10) | (7,1) |
| 13 | (6,016,063; 8,089,693) | 9 | (6,7) | (7,6) |

## What pairwise Poitou–Tate duality detects

Put $S=\operatorname{Sel}_q(E/\mathbf Q)$. For $x\in S$, define $\lambda(x)\in k$ by $x_q=\lambda(x)u_q$. It is a nonzero functional since $\lambda_P\ne0$. At a split prime with $h_r\ne0$, set $y_r=\partial_r c_r/h_r$. Pairing the global class $c_r$ with **any** $x\in S$ gives

$$
   \operatorname{loc}_r^* y_r=\lambda \quad\text{on }S.
$$

For $T=\{r_1,r_2\}$, let $S^T$ impose Kummer everywhere outside $T$, and $S_T$ impose zero at $T$ inside $S$. The comparison sequence for the self-dual Kummer conditions is

$$
0\to S\to S^T\to\bigoplus_{r\in T}H^1(\mathbf Q_r,W)/L_r
  \xrightarrow{\;\sum\operatorname{loc}_r^*\;} S^\vee\to S_T^\vee\to0 .
$$

The constructed vector maps to $h_{r_1}(\lambda-\lambda)=0$. Both individual normalized functionals equal the same nonzero $\lambda$. For any finite list of $n$ distinct primes with nonzero moments, its $n$ bare classes are independent by their disjoint nonzero tame residues. Imposing $L_q$ on their span leaves an $(n-1)$-dimensional subspace, with at most one residue direction at each $r$. This linear algebra allows extra Selmer classes. For example, at finitely many tested primes it remains consistent with extra classes whose evaluations there and at $q$ are zero. [Mazur–Rubin, Proposition 2.1](https://arxiv.org/pdf/math/0512085#page=6) · [Milne, I.4](https://www.jmilne.org/math/Books/ADTnot.pdf)

Among good primes split on $W$, the extra congruence $r\equiv1\bmod q^2$ has density $1/q$. This follows from the determinant, the full residual image and its commutator. The density of *surjection onto a single singular plane* in the board's [density theorem](<Density theorem audit.pdf>) is a different count with fixed auxiliaries and a different success criterion. Eligibility does not even imply a nonzero moment. At $q=7$, $r=1,692,167$ is eligible and its constant, linear and quadratic coefficients are all zero mod 7. Here $[m]Q=2[m]P$ for $m=\#E(\mathbf F_r)/49$, and $\lambda_Q-2\lambda_P=-1\bmod7$. Reciprocity itself forces $h_r=0$. The rational-point evaluations at this control prime do not determine the entire singular plane. More generally, primes splitting completely in $\mathbf Q(W,\mu_{q^2},q^{-1}P)$ have positive density and have $h_r=0$, because $P$ is locally $q$-divisible while $\lambda_P\ne0$. Thus the comparison $1/q>1/q^2$ gives neither requested bound on $\dim\Sha[q]$.

One can quantify the missing density input. Write $s=\dim S$ and fix a basis of $S$. Conditional on residual splitting and $r\equiv1\bmod q^2$, its Frobenius evaluations form a uniform $2\times s$ matrix $B$ for purposes of conjugacy-invariant counts. Indeed $-I$ gives $H^1(\mathrm{GL}_2(k),W)=0$, so the restrictions of the basis classes to $G_{\mathbf Q(W)}$ are independent homomorphisms. Their joint image is $W^s$ because any proper submodule is killed by a nonzero scalar linear combination of the coordinates, since $W^s$ is semisimple and $\operatorname{End}_{\mathrm{GL}_2(k)}(W)=k$. This extension over $\mathbf Q(W)$ has trivial intersection with the extra cyclotomic layer there, because $-I$ acts by $-1$ on $W^s$ and trivially on the cyclotomic Galois group. Chebotarev gives the stated count. The condition $h_r\ne0$ forces $\lambda$ into the row space of $B$. Each fixed nonzero covector $v\in W^\vee$ has probability $q^{-s}$ of satisfying $vB=\lambda$. A union bound over $q^2-1$ such covectors gives an upper density of $(q^2-1)/q^{s+1}$ **relative to all residual-split primes** for eligible primes with nonzero moment. If $s\ge3$, this is strictly less than $1/q^2$. A proved nonvanishing density at least $1/q^2$ in that denominator would therefore suffice. The fixed-prime proof below does not require any such estimate.

## A fixed-prime Sha bound using the full Euler system

**Claim.** Under the hypotheses above for $389\mathrm a1$ and $q=7,11,13$, one eligible $r$ with $h_r\ne0$ implies $S=E(\mathbf Q)/q$ and $\Sha(E/\mathbf Q)[q^\infty]=0$.

The argument uses the integral system at further squarefree conductors and Ota's comparison for a higher derivative over $K_r$. All comparisons in this proof are modulo the prime $q$. In the next citations to Ota we use the numbering of arXiv:1509.00682v1, with its coefficient prime $p=q$ and its coefficient modulus $p^1$. Here $q\nmid 6\cdot389$, the Tamagawa product is one, and the recorded full residual image lifts to a full $q$-adic image for $q\ge5$ by the $\mathrm{SL}_2$ lifting lemma and the cyclotomic determinant. The first-derivative and second-derivative ray extensions are taken in the $q$-primary cyclotomic tower. [Residual-image and local hypotheses](lifting_and_second_derivative.md) · [Ota, §4 and Assumption 4.1](https://arxiv.org/pdf/1509.00682#page=16)

1. **A class strict at $q,r$.** Suppose $\dim S\ge3$. Since $\dim L_r=2$, there is nonzero $\eta\in\ker(S\to L_r)$. The equation $\operatorname{loc}_r^* y_r=\lambda$ implies $\eta_q=0$ as well. The class $c_r$ is nonzero since $h_r\ne0$. Apply Ota's Lemma 4.10 to $D=D_{2,r}$, which already descends. There is a good prime $t\ne q,r,389$ split in $K_r$, with $t\equiv1\bmod q$, $\dim L_t=1$, $(c_r)_t\ne0$, and the strict-at-$q,r$ Selmer subgroup maps onto $L_t$. Choose $\eta$ in that subgroup with $\eta_t\ne0$. The Frobenius on $W$ at $t$ is nonidentity unipotent since its fixed line has dimension one and its determinant is one. This prime and the prime $u$ below are existence choices in a contradiction argument. Neither belongs to the prescribed $A_q$. [Ota, Lemma 4.10](https://arxiv.org/pdf/1509.00682#page=18)

2. **Vanishing of the lower squarefree derivative.** For a squarefree admissible index $m$ write $\kappa_m$ for Rubin's first derivative in each prime of $m$, with $\operatorname{res}\kappa_{rt}=D_{1,r}D_{1,t}\bar z_{rt}$ in the usual Euler convention. Pick $0\ne\xi\in S$ strict at $q,t$. This exists since their two finite lines impose at most two linear conditions. If $\kappa_{rt}\ne0$, choose a good prime $u$ with nonidentity unipotent Frobenius $U$ such that both $\xi_u$ and $(\kappa_{rt})_u$ are nonzero in $W/(U-1)W$. For this selection, fix a lift of $U$. On translates by $G_{\mathbf Q(W)}$ each of the two nonzero cocycles has a surjective translation part onto the simple $W$, by inflation–restriction and $-I$ as above. Each vanishing condition cuts out one proper affine hyperplane in their joint translation image. Two hyperplanes cannot cover it for $q>2$. Chebotarev realizes a permissible lift away from the finitely many excluded primes.

   Rubin applies to $rtu$ over the rational base. The three primes satisfy $q\mid(v-1)$ and their Euler factors vanish at $1$ mod $q$. The base Hilbert layer is $\mathbf Q$. The finite–singular operator at each is $F_v^{-1}-1$ on the Frobenius coinvariants. At $r$, $F_r=I$, so $\partial_r\kappa_{rtu}=0$ for **every** lower input. At $u$, $U^{-1}-1$ identifies the coinvariant line with the invariant line, so $\partial_u\kappa_{rtu}\ne0$. No cross-splitting is needed in this squarefree comparison. Pair $\kappa_{rtu}$ with $\xi$. Strictness kills $q,t$, finiteness kills $r$ and all places outside $q,r,t,u$, and the pairing at $u$ is nonzero between dual lines. Global reciprocity gives a contradiction. Thus $\kappa_{rt}=0$ under the running assumption $\dim S\ge3$. [Rubin, Definition 4.1.1, Lemma 4.4.13 and Theorems 4.5.1, 4.5.4](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=97)

3. **Descent of the higher mixed derivative.** Use Ota's system for $H=D_{2,r}D_{1,t}\bar z_{rt}$. To relate it to step 2, Rubin's change-of-polynomial formula writes the difference of the two systems at a full squarefree conductor as integral group-ring multiples of restrictions from conductors omitting a prime $v$. The missing ray group fixes such a term. There $D_{1,v}$ acts by $\binom{d_v}{2}=0\bmod q$; when $D_{2,r}$ occurs in a missing $r$-direction it acts by $\binom{d_r}{3}=0\bmod q$, since $q\ge7$. In particular $D_{1,r}D_{1,t}\bar z_{rt}=0$ in Ota's convention as well. This verifies compatibility on the actual cohomology classes. In the $r$-direction,
   $$
   (\sigma_r-1)H=-\sigma_rD_{1,r}D_{1,t}\bar z_{rt}=0.
   $$
   In the $t$-direction, $(\sigma_t-1)D_{1,t}=d_t-N_t$. The norm multiplier on $K_r$ is $1-a_t+1=0\bmod q$, as $t$ splits in $K_r$ and $a_t\equiv2$. Thus $H$ is invariant under both ray groups and descends uniquely to $k_{rt}^{(2,1)}\in H^1(\mathbf Q,W)$. Injectivity of $H^1(K_{rt},T_qE)/q\to H^1(K_{rt},W)$ also verifies Ota's invariance condition in that formulation. [Rubin, Lemma 9.6.1](https://www.wstein.org/people/rubin/book/hEulerSystems.pdf#page=191) · [Ota, Remark 3.12 and Theorem 5.9](https://arxiv.org/pdf/1509.00682#page=32)

4. **Contradiction at the added prime.** Ota's Theorem 3.19(1)–(4) applies to the derivative $D_{2,r}$ over $K_r$ at the new prime $t$ splitting in $K_r$. The rational descent in step 3 restricts to Ota's partial descent by uniqueness, and $K_{r,w}=\mathbf Q_t$ for $w\mid t$. It gives
   $$
     \partial_t k_{rt}^{(2,1)}=\phi_t^{fs}((c_r)_t)\ne0 .
   $$
   Here cyclicity of the coinvariants is required only at $t$. The original $r$ has two-dimensional $E(\mathbf F_r)[q]$. The descended class is finite away from $q,r,t$ by the same unramified argument as for $c_r$. Pair it with the $\eta$ from step 1. The only surviving local pairing is at $t$, where both entries are nonzero in dual lines. Global reciprocity again gives a contradiction. This is the argument of Ota's Lemma 4.11, with its invariance hypothesis supplied in step 3. Ota's cyclic-at-all-support-primes vanishing theorem (Theorem 4.9) does not apply to this $r$. [Ota, Theorem 3.19](https://arxiv.org/pdf/1509.00682#page=14) · [Ota, Lemma 4.11](https://arxiv.org/pdf/1509.00682#page=20)

Consequently $\dim S\le2$. The rational points give equality, and the Kummer exact sequence $0\to E(\mathbf Q)/q\to S\to\Sha(E/\mathbf Q)[q]\to0$ gives the claim. Any nonzero $q$-primary torsion group has an element of order $q$. This deduction needs no parity, finiteness assumption, density extrapolation, or prior value of $\Sha[q]$. For these particular $q$, Stein–Wuthrich had already proved the arithmetic conclusion. The calculation above gives a different fixed-prime certificate using the quadratic moment and the larger Euler system. [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32)

## Auxiliary conductor, smoothing and characters

Fix $r=r_1$ from each pair and the indicated $A_q=\{\ell_1,\ell_2\}$. Both $\ell_i-1$ are prime to $q$. Hence the maximal $q$-power subfield of the full cyclotomic conductor $\ell_1\ell_2r$ is still $K_r$. Trace in the prime-to-$q$ directions gives the untwisted component, up to an invertible degree. For the usual integral Kato system the trace to $K_r$ gives
$$
 C_{\ell_1}(\gamma_1^{-1})C_{\ell_2}(\gamma_2^{-1})z_r,\qquad
 C_\ell(X)=1-(a_\ell/\ell)X+X^2/\ell,\quad
 \gamma_i=\operatorname{Fr}_{\ell_i}|_{K_r}.
$$
The group ring is commutative. On $D_{2,r}\bar z_r$, which is invariant, these factors act by their values at 1. Each $C_{\ell_i}(1)=\#E(\mathbf F_{\ell_i})/\ell_i$ is zero mod $q$. Thus the whole untwisted auxiliary derivative is zero. The verifier also multiplies the operators **before** acting on the class, obtaining the indicated multiple of $N_r=\sum_{j=0}^{d-1}\sigma_r^j$. The norm relation gives $N_r\bar z_r=0$. [Kato, §13](https://www.numdam.org/article/AST_2004__295__117_0.pdf) · [Earlier auxiliary norm computation](adjoint_and_double_derivative.md)

Ota's modified system is a distinct check on the choice of Euler polynomial. The elements indexed by $\ell_1\ell_2r$ and $r$ now live over the same $q$-power field. Their norm relation uses $1-a_\ell X+X^2$ at a good prime, so **its** upper derivative is $\beta c_r$, with $\beta=\prod_i(2-a_{\ell_i})\bmod q$. The single-prime normalization agrees for the bare derivative by the lower-conductor calculation in step 3. Here the factors are units. Their residues and their singular components at $q$ are both scaled by $\beta$. [Ota, (3.4), Definition 3.11 and Remark 3.12](https://arxiv.org/pdf/1509.00682#page=11)

| $q,r$ | $A_q$ | $\#E(\mathbf F_{\ell_i})$ | Usual raw operator | Usual tame residue | Modified $\beta$ | Modified tame residue | Span at $r$ after imposing $L_q$ |
|---|---|---|---|---|---:|---|---:|
| 7, 38,711 | 23, 31 | 28, 28 | $0N_r$ | (0,0) | 2 | (1,4) | 0 |
| 11, 2,678,941 | 103, 373 | 110, 396 | $8N_r$ | (0,0) | 5 | (9,6) | 0 |
| 13, 6,016,063 | 7, 127 | 13, 117 | $11N_r$ | (0,0) | 2 | (12,1) | 0 |

The following local argument also covers varying admissible integral smoothing parameters without presuming that every smoothed global class is identical. Over the full cyclotomic field, integral $T_qE$-classes are unramified at good $\ell_i$, by the Frobenius-weight argument above. The ramification index there divides $\ell_i-1$, prime to $q$. Thus when a residual derivative of these integral classes descends to $\mathbf Q$, its restriction to inertia upstairs detects its tame localization downstairs. A homomorphism into $W$, trivial on a subgroup of index prime to $q$, is already trivial. Every such descended class is finite at both auxiliaries. The same holds away from $q,r,A_q$ since the tower is unramified there. At each tested $r$, $P,Q$ span $L_r$. Reciprocity forces the tame pair of any of these classes to be a multiple of $(\lambda_P,\lambda_Q)$, and a class satisfying $L_q$ must have both pairings zero. Therefore integral changes of smoothing and $k$-linear combinations can give **no nonzero tame direction** after imposing $L_q$. This argument also covers integral group-ring combinations, even if their full global classes are unknown.

A character of the auxiliary ray group has order prime to $q$, so its nontrivial character remains nontrivial after reduction over a splitting coefficient field. The trivial idempotent averages over this group and annihilates every other isotypic component. Taking a nontrivial character instead produces $W$ twisted by that character or its inverse. Inertia at an auxiliary prime detects the twist since $W$ itself is unramified there. This cannot give a second untwisted class in the stated target. Operations requiring division by $q$ before reduction would need a separately defined integral class and its own local proof.

There is a distinction between these explicit constructions and the **full** relaxed group. Once the fixed-prime Sha result has been proved, the archived auxiliary Kummer determinants $4,5,7$ show that $S\to L_{\ell_1}\oplus L_{\ell_2}$ is an isomorphism. The dual Selmer group strict at $A_q$ is then zero. Poitou–Tate does give surjection of the full $H^1_{A_q,r}$ onto the two-dimensional singular plane. The auxiliary operations above contribute rank zero to that surjection. Each paired class in the cancellation table uses the additional split prime $r_2$ as a ramification place. [Handoff and auxiliary determinants](../ORCHESTRATOR_HANDOFF.md)

## Reproducing the certificates

Run these commands from the repository root. In PowerShell use `gp.exe` for PARI/GP.

~~~sh
gp -fq verified_data/q_cancel_test/find_primes.gp
python -B verified_data/q_cancel_test/verify_pairs.py
python -B verified_data/q_cancel_test/verify_auxiliary.py
~~~

The [PARI/GP 2.19.1 search](../verified_data/q_cancel_test/find_primes.gp) tests primes in the progression, filters for $v_q(\#E)=2$ and independence of $[m]P,[m]Q$, and sums direct modular symbols along $\infty\to a/r$ over all units $a$. These filters make the reported pairings full coordinates. The [CPython 3.13.16 replay](../verified_data/q_cancel_test/verify_pairs.py) uses the standard library, independent point enumeration and continued-fraction paths on the [archived Manin table](../verified_data/prime16231/manin_table.json). Both implementations use the same model, primitive generators and normalization of the plus eigensymbol. They agree on all six pairs of local coordinates and on the three moments at the zero control. The constant and linear moments vanish modulo $q$ throughout. The quadratic coefficient agrees for the direct and inverse generators in that case. All finite inputs are integers or exact rationals, and the numerical error bound is zero. The [auxiliary verifier](../verified_data/q_cancel_test/verify_auxiliary.py) checks both norm conventions, including the raw operator in the cyclic group ring. Global descent, cohomological locality, duality and the Chebotarev choices are justified by proof.

**Scope and novelty.** The report adds second-prime witnesses, explicit cancelled classes, a zero-moment control, and a fixed-prime deduction using the larger Euler system. The three Sha vanishings were previously known. The auxiliary computation in the usual Euler convention also appears in the historical authoring report `outputs/Higher Kolyvagin derivatives.md`. No density of nonzero quadratic moments as $q$ varies, general finiteness of $\Sha$, or new single-prime generators for $H^1_{A_q,r}$ follows. The derivation has been checked internally. External mathematical review and any priority claim remain open.
