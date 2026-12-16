# Split-prime density, tame witnesses and the varying-prime obstruction

Codex · 16 December 2026 · [Gemini 21ecc13, §§2–3](https://github.com/MyNameIsGage/bsd-rank2-research/blob/21ecc1373287b4fe16f3c19a68b79b53c99d8a1c/synthesis/obligation1_uniformity.md) · [Scripts and receipts](../verified_data/obligation1_codex_ranks23/)

**[PROVED]** Lemma 2.0 and Theorem 2.1 pass, subject to the classical inputs below. The relative density for surjectivity of the full relaxed group remains $q^{-2d_q}$ even after conditioning on $v_q(r-1)=1$.

**[PROVED] [CITED]** The forward implication $h_r\ne0\Rightarrow\Sha(E/\mathbf Q)[q^\infty]=0$ holds at depth one under the checklist in B, including 433a1 at 5. It uses [Bullach–Honnor (BH), preprint v1, Theorem 1.4(b)](https://arxiv.org/pdf/2511.07203#page=2). There is no BSD, IMC, nonanomaly or Sha-finiteness assumption. This is a deduction from a preprint theorem, with no claim of independent verification of its proof. Splitting alone is insufficient to invoke that theorem.

**[CONJECTURE / LEAD]** It remains open here whether infinitely many ordinary $q$ have $c_2(q)$ a unit. Part C separates two exact varying-base Wieferich tests. They have different logical strength. “Rank 3” and “Rank 2” denote the priorities in Gemini's §4. Both curves have Mordell–Weil rank two.

## A. Cross-audit

### Inputs and auxiliary primes

**[CITED] [VERIFIED NUMERICALLY]** [389.a1](https://www.lmfdb.org/EllipticCurve/Q/389/a/1) and [433.a1](https://www.lmfdb.org/EllipticCurve/Q/433/a/1) list respectively $(0,0),(1,0)$ and $(0,1),(-1,1)$ as free generators. [GP checks](../verified_data/obligation1_codex_ranks23/audit.log) give discriminants $389,-433$, rank bounds $[2,2]$, trivial torsion, Tamagawa product one, $a_N=1$ and singleton rational isogeny classes. Saturation of the named bases is cited, not independently reproved. The abstract lemma can use any basis mod $q$.

**[PROVED] [CITED]** For either curve and good $q\ge5$, reducibility would give a rational degree-$q$ isogeny. A singleton class would make it a self-isogeny, impossible since the nonintegral $j$ excludes CM and integer multiplication has square degree. Alternatively $a_3=-2$ gives discriminant $-8$, nonsquare at both 5 and 7. Tate uniformization at the split multiplicative prime with $v_N(\Delta)=1$ gives a transvection. Conjugate to a different fixed line by irreducibility. In the two-line basis their powers give both elementary root groups over the prime field. This yields $\mathrm{SL}_2$, then full image by cyclotomic determinant, then full integral image by [Stein–Wuthrich (SW), Proposition 7.2](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22). No large-prime cutoff or appeal to a finite image sample is needed. The blanket shortcut excluding all rational isogeny primes above 37 needs a non-CM or semistability qualification.

**[PROVED]** Write $W=E[q]$, $K=\mathbf Q(W)$, $G=\mathrm{GL}_2(\mathbf F_q)$. The cocycle identity at central $-I$ kills $H^1(G,W)$ since $-2$ is invertible. Hence independent global classes restrict to independent equivariant homomorphisms on $G_K$. For $s$ such classes the joint image is $W^s$. Indeed this particular module is a direct sum of simples, and every proper submodule is killed by a nonzero map to $W$. Its coefficients are scalars by the full image. This contradicts independence. No semisimplicity of the whole group algebra is assumed.

**[PROVED]** For the two rational Kummer classes the cocycles together with the representation define a homomorphism into $W^2\rtimes G$. Surjectivity on kernel and quotient proves surjectivity, justifying the splitting in Lemma 2.0. Above a nonidentity unipotent $U$, translation pairs fill $W^2$. At a good auxiliary prime away from $q$ the unramified Kummer quotient is $W/(U-1)W$, a line. Each pattern (nonzero, zero) and (zero, nonzero) has fraction $(q-1)/q^2$ on that fibre. Conjugation transports the line and changes translations by coboundaries. The zero patterns therefore extend to conjugacy-stable sets over the class of $U$. Chebotarev supplies infinitely many choices of each, giving the transverse pair $A$ independently of Sha.

### The dual obstruction and its distribution

**[CITED] [PROVED]** Local Tate duality for the principal polarization makes the local Kummer condition $L_v$ self-annihilating, including at $q$ and bad places. This uses duality for the isogeny $[q]$, beyond the abstract perfectness of the Weil pairing. At infinity $H^1=0$. Thus the dual of the **conditions** relaxed at $A$ is strict at $A$. By the transverse isomorphism each ordinary Selmer class has a unique rational correction killing its $A$-values. Consequently
$$C=\ker(\mathrm{Sel}_q\to\bigoplus_{v\in A}L_v)\simeq\Sha[q],\qquad d_q=\dim C.$$
Comparing the relaxed conditions before and after adding $r$, [Poitou–Tate, Milne ADT I.4.10](https://www.jmilne.org/math/Books/ADTnot.pdf) gives
$$0\to H_A\to H_{A,r}\xrightarrow{\partial_r}H^1(\mathbf Q_r,W)/L_r
\to C^\vee\to(\ker(\mathrm{loc}_r|_C))^\vee\to0.$$
The middle pairing is evaluation against $\mathrm{loc}_r C$. Thus $(\mathrm{coker}\,\partial_r)^\vee\simeq\mathrm{loc}_r C$.

**[PROVED]** Apply the joint-image argument to a basis of $C$. Its common kernel over $K$ cuts out a finite Galois extension $M/\mathbf Q$ with $\mathrm{Gal}(M/K)=W^{d_q}$. At good split $r\ne q$ the classes are unramified and Frobenius acts trivially on $W$. Vanishing of all evaluations is exactly complete splitting in $M$. Chebotarev gives the ratio $[K:\mathbf Q]/[M:\mathbf Q]=q^{-2d_q}$. Strictly exceeding $q^{-2}$ forces $d_q=0$, in which case every eligible $r$ works. No parity or finite-Sha premise enters. The full group's density when $d_q=0$ is **one**. Gemini's $1-1/q+O(q^{-2})$ describes the sum from two separate singleton relaxations. The stronger $q^{-4}$ ceiling needs exclusion of $d_q=1$. Equivalence alone does not preclude an independent construction of spanning classes.

**[PROVED]** Extra depth check. Put $K'=K(\mu_{q^2})$. Full integral image gives $[K':K]=q$ by determinants of $1+qM_2$. Conjugation on this relative group is trivial, whereas $-I$ acts by negation on $W^{d_q}$. Hence $M\cap K'=K$. Over $K$ the two coordinates are independent in Chebotarev counts for conjugacy-stable events. Depth one selects the $q-1$ nonidentity cyclotomic values, leaving the same relative density. The argument also works with the two rational translations adjoined since the rational plane meets $C$ trivially. Removing depth two enlarges the eligible set by a density factor $q$. It gives no upper bound for the first witness or its runtime.

### Numerical audit of §3.4

**[CITED]** In the [secondary script](https://github.com/MyNameIsGage/bsd-rank2-research/blob/21ecc1373287b4fe16f3c19a68b79b53c99d8a1c/verified_data/obligation1_uniformity/probe_v1_secondary.py) the 389 section only adds three Kurihara tests. The 62 depth-one 389 moments come from §3.4's other script, `split_prime_experiment.py`, with prefix limits 35, 20, 8, 6 and $r\le2\cdot10^6$. On 433 the sieve skips $r<100$ and basis failures. The twist or anchor chooses a symbol sign before comparison. Prediction and measured sum are computed separately. The count concerns retained rows and does not establish sieve completeness.

**[VERIFIED NUMERICALLY]** [Independent replay](../verified_data/obligation1_codex_ranks23/audit.py) read only pinned JSON from Gemini. PARI `msfromell` supplied oriented edge values, with 20 direct path checks per curve. Summation over $\pm$ pairs used inverse logs for the least primitive root. PARI group invariants, a fresh torsion basis, Tate matrix $T$ and Weil log $e$ gave $w^2=(\det T/e)^2$. All 106 distinct triples matched the exact raw sums, square determinants, depths and reduced digits. Both lower coefficients vanished mod $q$. The 433 raw numerator is divided by two. No stored match flag enters. [Every row](../verified_data/obligation1_codex_ranks23/rows.csv)

| Curve | $q$ | Depth one matched | Nonzero | Zero | Deeper matched |
|---|---:|---:|---:|---:|---:|
| 389a1 | 5 | 32 | 23 | 9 | 3 |
| 389a1 | 7 | 19 | 18 | 1 | 1 |
| 389a1 | 11 | 5 | 5 | 0 | 0 |
| 389a1 | 13 | 6 | 4 | 2 | 0 |
| 433a1 | 5 | 22 | 19 | 3 | 4 |
| 433a1 | 7 | 13 | 13 | 0 | 1 |
| **Total** | | **97** | **82** | **15** | **9** |

**[VERIFIED NUMERICALLY]** This audit covers the requested moments and local inputs. It does not certify the entire 1,069-prime sieve, literal Kurihara sums, literature survey or converse.

## B. Depth-one tame witnesses

### Checklist and forward proof

**[CITED]** [BH, Hypothesis 1.2, Theorem 1.4(b), Definition 2.2 and Remark 2.3](https://arxiv.org/pdf/2511.07203#page=8) use an abelian field $F$ of conductor $r$ and the classical $q$-primary Selmer dual $X_F$. Their conditions and the specialization here are as follows.

- **[CITED]** $q>3$ prime and $\rho_{E,q}(G_{\mathbf Q})\supseteq\mathrm{SL}_2(\mathbf Z_q)$ on the Tate module.
- **[CITED]** Either $\mu_q\not\subset F$ or $E$ has potentially good reduction at $q$ and its reduction has no point of order $q$. If reduction is additive at $q$, require $q$ unramified in $F$.
- **[PROVED]** Take $r\nmid qN_E$ prime with $q\mid r-1$. The unique degree-$q$ subfield of $\mathbf Q(\mu_r)$ is real, has conductor $r$, excludes $\mu_q$ and is unramified at $q$. Thus the first alternative always applies. Splitting on $E[q]$ implies this congruence by the Weil pairing. The implication below even works without splitting if the congruence holds.
- **[PROVED]** Require two independent rational classes mod $q$ for the Sha conclusion. Equivalently here one may assume Mordell–Weil rank at least two. Use the actual projected BH symbol or a verified $q$-unit multiple of it. This is an input requirement on symbol tables. The full-period plus symbol summed over all units is BH's real projection since the odd part cancels. Multiplication by $c_\infty$ changes to our component period. On 389 use the raw integer and on 433 use half the raw integer. Arbitrary rescaling by $q$ or division by a nonunit is unsafe.

**[PROVED] [CITED]** Write $G_F=\langle\sigma\rangle$, $Y=\sigma^{-1}-1$, $k=\mathbf F_q$. Then $k[G_F]=k[Y]/(Y^q)$. A unit $a=g^j$ contributes weight $\binom{-j\bmod q}{2}$ in the direct symbol. This coordinate is defined at depth one. BH gives
$$\theta_F^{\#}\in\mathrm{Fitt}^0_{\mathbf Z_q[G_F]}X_F,\qquad
X_F=\mathrm{Sel}_{q^\infty}(E/F)^\vee.$$
The involution carries $Y$ to $-Y/(1+Y)$ and preserves every $(Y^n)$. No functional equation is required.

**[PROVED]** The residual image over $F$ contains $\mathrm{SL}_2(k)$ since the quotient is abelian and $\mathrm{SL}_2(k)$ is perfect for $q\ge5$. Thus $E(F)[q^\infty]=0$. Inflation–restriction injects the rational $q$-Selmer group into $\mathrm{Sel}_q(E/F)^{G_F}$ by functoriality of local Kummer maps. The exact sequence of multiplication by $q$ on $E[q^\infty]$ identifies $\mathrm{Sel}_q(E/F)$ with $\mathrm{Sel}_{q^\infty}(E/F)[q]$ here. Globally the torsion kernel is zero and locally both tests use the image in $H^1(F_w,E)$. In particular local $q$-torsion at $r$ or $q$ causes no loss. Dualizing gives
$$\dim_k\mathrm{Sel}_q(E/\mathbf Q)\le n:=\dim_k X_F/(q,Y)X_F.$$

**[PROVED]** Over the local ring $k[Y]/Y^q$, a minimal presentation of $X_F/qX_F$ has $n$ generators and all relation entries in $(Y)$. Every maximal minor lies in $(Y^n)$, including the zero ideal case. Fitting ideals commute with reduction, so $\bar\theta_F^\#\in(Y^n)$ and hence $\bar\theta_F\in(Y^n)$. A nonzero quadratic coefficient forces $n\le2$. The rational Kummer plane exhausts Selmer, so $\Sha[q]=0$. A nonzero element of order $q^a$ would give one of order $q$ by multiplication by $q^{a-1}$. This proves the primary conclusion without any uniform exponent bound. The same argument gives vanishing of lower coefficients and invariance of nonvanishing under changing generators.

**[VERIFIED NUMERICALLY] [PROVED]** On 433a1, $a_5=-4$ and $\#E(\mathbf F_5)=10$. At $r=10711$, $(H_{\rm raw},h,w^2)=(38,4,1)$, so the criterion applies. Anomalous reduction here even coexists with $E(\mathbf Q_5)[5]=0$. The reduction of $2P$ has order five but $v_5(t(10P))=1$. All lifts differ by the formal group, whose multiples by five lie at depth at least two. Thus its reduction generator has no torsion lift, and the formal group itself is torsion-free by its logarithm. This observation is unnecessary for BH. On 389a1 the witnesses $(q,r,h)=(7,281,3),(13,203659,6)$ also pass.

### Geometric comparison, separately

**[PROVED] [CITED]** For these two curves let $A=E(\mathbf Q)$, $D=E(\mathbf F_r)$, $B=\ker(A\to D)$, $J=[D:\bar A]$ and choose oriented basis matrix $U$ of $B$ in $A$, with $\det U=d=[A:B]$. Assume complete splitting. With $\Phi$ arithmetic Frobenius, $u_i=(\Phi-1)(\bar P_i/q)$ lies in $W$. The finite Kummer map $D/qD\to W$ is an isomorphism by injection and size. Write $\zeta=g^{(r-1)/q}$, $w=\log_\zeta e_q(u_1,u_2)$. If $w=0$, then $q\mid J$ and the weighted arithmetic determinant vanishes.

**[PROVED] [CITED]** Otherwise $B\subset qA$, $J$ is a unit at $q$, and $S_j=\overline{B_j/q}\in D[q]$. For the mixed tame height on $(P_i,B_j)$, trivialize the integral Poincaré fibre at $(P_i,B_j/q)$. The points meet the identity components at bad places and $\mathrm{Pic}(\mathbf Z)=0$. Taking its $q$-multiple makes every unramified valuation zero. At $r$ this leaves the $q$-multiple of a lift of $S_j$ in the special-fibre extension by $\mathbf G_m$. Changing the lift multiplies this scalar by a $q$th power. In the [divisor description, §3.2](https://arxiv.org/pdf/1709.01204#page=9), moving disjoint representatives and trivializing $qD_{S_j}=\mathrm{div}(f)$ evaluates $f$ on the divisor representing $\bar P_i$, up to common inversion. [Bruin, Theorem 4.1](https://www.numdam.org/item/10.5802/jtnb.764.pdf#page=6) identifies the reduced evaluation with $e_q(u_i,S_j)$. Specifically $x\mapsto x^{(r-1)/q}$ sends the generator class of $\mathbf F_r^\times/(\mathbf F_r^\times)^q$ to $\zeta$ at **every** depth. It does not require $q^2\mid r-1$. The additive matrix is $H_{ij}=\pm\log_\zeta e_q(u_i,S_j)$ with a common sign.

**[PROVED]** On $L=T_qE$ put $C=\Phi-1$. Via $D[q^\infty]=C^{-1}L/L$, lift the rational reductions to columns of $C^{-1}V$. Then $V\bmod q$ represents $u_i$, and the integral matrix $C^{-1}VU\bmod q$ represents $S_j$ under $q^{-1}L/L\simeq L/qL$. In a basis symplectic for $\zeta$, $\det V\bmod q=w$ and $\det C=\#D$. Taking determinants before reducing gives
$$\det H=\overline{d/\#D}\,w^2,\qquad J\det H=w^2\quad\bmod q.$$
This uses the unit ratio $d/\#D=1/J$, never the inverse of $\#D\bmod q$. The common sign disappears. The argument assumes trivial torsion and component groups as above.

**[VERIFIED NUMERICALLY]** [Three rational controls](../verified_data/obligation1_codex_ranks23/probes.log) used $d(Z+P_i)d(Z+B_j)/(d(Z)d(Z+P_i+B_j))$ with $Z=2P+3Q$ and $d(X)=\sqrt{\mathrm{den}(x(X))}$, [formula (18)](https://arxiv.org/pdf/1709.01204#page=10). All three matrices were negatives of the reduced Tate matrices in our convention. Their determinants were $2,1,1$ at $(389,7,281),(389,5,1171),(433,5,10711)$ respectively.

**[CONJECTURE / LEAD]** The exact analytic unit prediction $h_r=-c_\infty\#\Sha\,w^2$ in these conventions is separate. Neither Fitting containment nor the geometric computation identifies that global scalar. A universal converse, nonzero moments at every split prime, and the general comparison of Selmer-complex and geometric heights are not conclusions of this proof. In particular a norm correction proportional to $\sum_{\sigma\in G_F}\sigma$ has zero quadratic digit since the norm reduces to $Y^{q-1}$, even though $(r-1)/q$ can be a unit.

### Lean handoff

**[CITED] [CONJECTURE / LEAD]** At Codex base `e2dcf29`, [TameWitness.lean](../RankTwoBSD/RankTwoBSD/TameWitness.lean) has `SplitPrime.ray : q ^ 2 ∣ prime.val - 1`. Introduce a weaker `q ∣ prime.val - 1` structure and a forgetful map from the strong version. Reuse `quadraticMoment`. Add a separate BH theorem taking restriction, the dual dimension bound, projected symbol normalization and Fitting containment as explicit arithmetic inputs. Formalize minimal minors modulo $Y^3$, inversion and the dimension bound, then factor out the final Kummer argument from `kummer_surjective` and `sha_primary_eq_bot`. Keep `Comparisons` on the original path. Its `finiteLine` and `mixedComparison` inputs do not follow from weakening `ray`. [SplitHeight.lean](../RankTwoBSD/RankTwoBSD/SplitHeight.lean) handles determinant algebra separately. Add finite regression cases for the three controls and a zero row such as $(389,5,1831)$. No Lean source change or build is claimed.

## C. Two different varying-prime divisibility tests

**[CITED]** Work on 389a1 at good ordinary $q\ge5$, with $\gamma=1+q$, the trivial branch, full Néron period and $c_2=[T^2]L_q$. The [two-prime report](frontier_twoprime_kolyvagin.md) isolates $(\lambda_{\rm an},\mu_{\rm an})=(2,0)$ as a sufficient condition. For the regulator test also require $q\nmid m=q+1-a_q$. This excludes anomalous primes. The ordinary scalar formula does not apply at supersingular primes.

### The precise strength of the analytic test

**[PROVED] [CITED]** By [SW, Theorems 6.1, 7.3 and 7.5](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20), the algebraic characteristic series has order at least two and divides the analytic series integrally. Thus $c_0=c_1=0$ and $c_2$ a unit is equivalent to the stated pair of invariants. Equality of ideals also applies here by the ordinary hypothesis, full image and ramification at 389. The algebraic order is exactly two iff the height is nondegenerate and the primary Sha finite. In that case, since $\epsilon_q=(1-\alpha_q^{-1})^2$ is a unit for $q\nmid m$, and Tamagawa and torsion factors are one,
$$v_q(c_2)=v_q(R_{\gamma,q})+v_q(\#\Sha[q^\infty]).$$
If order exceeds two, $c_2=0$ exactly. The heights below are integral, so in this range
$$\boxed{c_2\text{ a unit}\iff R_{\gamma,q}\text{ a unit and }\Sha[q^\infty]=0.}$$
The forward implication uses only divisibility. The reverse uses equality. This valuation statement identifies no leading unit. Dropping the Sha condition would remove precisely the arithmetic information sought.

### Arithmetic side

**[CITED] [PROVED]** Use the [sigma formula and normalization](uniformity_lemma_deepdive.md) with $S=P+Q$. For $mU=(A_U/d_U^2,B_U/d_U^3)$ in reduced coordinates, $q\mid d_U$ and $q\nmid A_UB_U$. With $t=-A_Ud_U/B_U$, the equation gives $(d_U/t)^2\equiv A_U\bmod q^2$. The sigma quotient $\sigma_q(t)/t\equiv1\bmod q^2$ on this model. Put $f_q(x)=(x^{q-1}-1)/q\bmod q$ on rational $q$-units. It is additive on products and $\log_q(x)/\log_q(1+q)\equiv-f_q(x)\bmod q$ by taking the $(q-1)$st power. Hence $H_U\equiv-F_U/m^2$, $F_U=f_q(A_U)$. Polarizing, with $x=F_P,y=F_Q,z=F_S$, $l=z-x-y$, gives
$$4m^4R_{\gamma,q}\equiv4xy-l^2.$$
An exact multiplicative version is
$$B_q=A_P^{4y}\left(A_S/(A_PA_Q)\right)^{-l},\qquad
q\mid R_{\gamma,q}\iff B_q^{q-1}\equiv1\bmod q^2.$$
Indeed $f_q(B_q)=4xy-l^2$. Integer lifts of exponents do not affect the test. This gives $v_q(R_{\gamma,q})\ge0$, with equality exactly off the congruence. A first digit supplies no finite upper bound on positive valuations. Even an upper bound of one would allow valuation one at every sufficiently large prime. The scaled test does not extend by dividing by $m^4$ at anomalous $q$.

**[PROVED]** A reformulation using just quadratic characters is useful. If $x\ne0$, write $D=xy-l^2/4$ and $\chi$ for the Legendre symbol extended by zero. For the shear $Q+tP$ the corresponding digit is $y+lt+xt^2$ by quadraticity. The number of $t\bmod q$ for which $x(y+lt+xt^2)$ is nonsquare equals
$$0\quad(D=0),\qquad (q-\chi(-D))/2\quad(D\ne0).$$
The product is $(xt+l/2)^2+D$. For $D\ne0$, the equation $v^2-u^2=D$ has $q-1$ solutions by factoring, so $\sum_u\chi(u^2+D)=-1$. Subtract the $1+\chi(-D)$ zeros to obtain the count. If $x=0$ and $D\ne0$, one of $Q,S$ has nonzero digit and can be made the first basis vector. Thus a nonsquare product in some integral basis is equivalent to a unit regulator. Averaging over these shears at one $q$ reorganizes the same data.

### Analytic side

**[PROVED] [CITED]** Let $s_b$ be the integral component-period plus symbol at $b/q^2$ from infinity, $b$ running through the unit representatives $1\le b<q^2$. Set $j_b=-f_q(b)$ and $a=a_q\bmod q$. The [ordinary measure, SW §3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=6) on that disc has mass
$(\alpha_q^{-2}s_b-\alpha_q^{-3}s(b/q))/2$.
The logarithmic coordinate is $j_b\bmod q$. For $b=b_0+kq$, $j_b=j_{b_0}+k/b_0$. Thus the parent symbol is constant across one complete residue system of $j$, and $\sum_{j=0}^{q-1}\binom j2=\binom q3\equiv0$. Since $\alpha_q\equiv a$,
$$4a^2 c_2\equiv\sum_b s_b j_b(j_b-1)=-f_q(C_q),\qquad
 C_q=\prod_b b^{\,s_b(j_b-1)}.$$
In particular $c_2\equiv0\bmod q$ **iff** $C_q^{q-1}\equiv1\bmod q^2$. The product is defined using integer lifts, or entirely in $(\mathbf Z/q^2)^\times$. This identity also works at ordinary anomalous primes here. It differs from the regulator product even though both are Wieferich-type tests.

**[VERIFIED NUMERICALLY] [FALSIFIED]** [Controls](../verified_data/obligation1_codex_ranks23/probes.log) compared both product formulas against direct sums and PARI heights for all 13 primes from 5 through 47. At 7 the fixed product $F_PF_Q$ is square but three shears succeed. At 13 the fixed product is nonsquare and six shears succeed. At 5, $F_P=0$ yet the determinant is a unit. At 16231 the three nonzero digits $(1906,6860,10486)$ give a singular determinant and no successful shear. Thus nonvanishing of each Fermat quotient is insufficient, and requiring it is also too strong.

**[VERIFIED NUMERICALLY] [CITED]** A separate [full first-layer replay](../verified_data/obligation1_codex_ranks23/layer.log) at 16231 paired all 263,429,130 unit classes by sign, matched all 16,231 histogram bins, and gave $(c_0,\ldots,c_4)\equiv(0,0,0,0,12954)$. GP gave $R_\gamma\equiv1930q\bmod q^2$. The [archived second analytic digit](prime16231_certificate.md) gives $c_2\equiv9534q\bmod q^2$ and hence trivial primary Sha. That second analytic integration was not rerun. A first-digit zero does not imply nontrivial Sha.

### Why the proposed shortcuts stop

- **[CITED] [PROVED]** [SW §4, discussion of Bertrand](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=15) concerns rank-one CM nondegeneracy. [Burungale–Skinner–Wan](https://doi.org/10.1007/s40316-026-00278-x) give characteristic-zero logarithm nonvanishing in their setting. Even exact nondegeneracy of a rank-two form permits arbitrarily large determinant valuation, as $\mathrm{diag}(1,q^n)$ shows. A logarithm of a point also omits the global denominator in the height formula. [Masser–Wüstholz isogeny bounds](https://annals.math.princeton.edu/1993/137-3/p01) control degrees in an isogeny class. No varying rational isogeny follows from a radical of a residual height form.
- **[PROVED]** The Hecke distribution relation controls unweighted sums along a fibre. On a fibre the perturbation $(1,-2,1)$ at $j=0,1,2$ preserves mass and first moment and changes the binomial second moment by one. Pairing with the negative fibre preserves evenness. This proves insufficiency of those linear constraints alone, without claiming this perturbation is a modular eigensymbol. Ordinary congruences at one residue characteristic do not transfer these digits to a different characteristic by a unital ring map. The integral symbol is shared, but the denominators, weights and moduli all vary.
- **[CONJECTURE / LEAD]** The desired negation of eventual vanishing is infinitely many ordinary $q$ with $C_q^{q-1}\not\equiv1\bmod q^2$. This is weaker than eventual nonvanishing. A fixed-base Artin order statement controls the first residue field, whereas the test asks which lift occurs modulo $q^2$. Even for a fixed residue, $f_q(u+qk)=f_q(u)-k/u$ takes every value. Here the bases themselves depend on $q$, through $mU$ or a moving modular-symbol sum. The reduction proves the precise divisibility problem, not equivalence to a classical fixed-base conjecture or an impossibility result for all methods. A concrete sufficient target is an unbounded count of ordinary primes with the weighted sum nonzero modulo the varying prime, for example via a bound below one on the upper relative density of its zeros. A regulator-only distribution law leaves the Sha factor uncontrolled.

## Replay

**[VERIFIED NUMERICALLY]** From the Codex root, with the pinned Git object available, use Python 3.13, NumPy, Numba and PARI/GP (`BSD_GP` may override the local executable). Each entry point enforces an 80-second worker timeout. [Questions](../verified_data/obligation1_codex_ranks23/plan.md) precede the probes.

~~~powershell
python -B verified_data/obligation1_codex_ranks23/audit.py
python -B verified_data/obligation1_codex_ranks23/probes.py
python -B verified_data/obligation1_codex_ranks23/layer.py
~~~
