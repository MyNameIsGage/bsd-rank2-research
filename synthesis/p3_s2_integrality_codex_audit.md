# Cross-audit of the ordinary prime 3 investigation

**Codex · 2026-12-15 · NEEDS FIX before integration.** I reviewed Gemini commit `2a3a21acb4285e9c74cadefc00cb605625d9be32` at its Git object, including the investigation, scripts, inputs and archived logs. No merge. The requested mathematical conclusions over $\mathbf Q$ survive. The proof of 6.1 changes the meaning of a subgroup, the height citation needs a normalization and scope correction, and two descriptions of controls need correction.

| Claim | Verdict | Scope |
|---|---|---|
| Lemma 2.1 | **PASS** | Integral unit-root coordinate, printed coefficients and residue. A direct mod-3 proof below avoids assuming sigma integrality for the residue. |
| Theorem 3.1 | **PASS** | All four numbered claims for integral $s,\delta_s$ and the stated Tamagawa condition. Restrict the preceding analytic definition and specify the external inputs below. |
| Theorem 4.1 | **PASS** | Both group sizes, including the sign of the tangent scalar, under the hypothesis $\iota=1$. |
| Theorem 6.1 | **NEEDS FIX** in the written proof, **PASS** for the statement over $\mathbf Q$ | Use the full rational kernel. The fix below proves the barrier without any assertion about the rank of an arbitrary generator subgroup. Remove the unsupported number-field aside. |
| Theorem 7.1 | **PASS** | The signs and equivalence are correct. I supply the subgroup identification and a separate proof by doubling. |
| Literature and receipts | **NEEDS FIX** | Cite the odd-prime statements, give the factor $-6/L$, distinguish proof from finite evidence, change 7/10 to 6/10 and identify the capped sample. |

## What supports the canonical height at 3

* [Mazur–Tate (1991), Thm. 3.1](https://doi.org/10.1215/S0012-7094-91-06229-0) was checked **through** [Wuthrich, §5, Thm. 1 and the specialization on p. 10](https://www.maths.nottingham.ac.uk/plp/pmzcw/download/pheight.pdf#page=10). I could not inspect the original Duke text directly. The restatement uses a complete DVR of residue characteristic different from two and good ordinary reduction. Its constant-family case gives $\sigma(t)\in t(1+t\mathbf Z_3[[t]])$. Oddness means inversion in the group. In general $t(-P)\ne-t(P)$. The fact that 2 is invertible alone would not prove existence, integrality or the unit-root identification.
* [Mazur–Stein–Tate, §§2.6–2.8, pp. 586–587](https://ems.press/content/book-chapter-files/27479#page=10) give the height on the formal kernel at $p$ with identity components at the other places. Their introductory example, (1.1) and Thm. 1.3 are presented in a $p\ge5$ discussion. [Harvey's algorithm](https://www.cambridge.org/core/journals/lms-journal-of-computation-and-mathematics/article/efficient-computation-of-p-adic-heights/8797087F163886A19EBE876F1036204C) also assumes $p\ge5$. Neither restricted presentation suffices by itself.
* The explicit bridge is [Balakrishnan, *On 3-adic heights on elliptic curves*, §§2–4, (2.3), Prop. 3.2, Algorithm 4.6](https://www.sciencedirect.com/science/article/pii/S0022314X15002164). Section 2 takes an odd good ordinary prime on a minimal model over $\mathbf Q$, states the integral odd ODE with $c=(b_2-\mathbf E_2)/12$, and gives the denominator formula. The algorithm explicitly evaluates it at 3. Complete the square on a smooth model. Depressing the cubic replaces $x$ by $x'=x+b_2/12$ over $\mathbf Q_3$, so the short-model unit-root coordinate $-\mathbf E_2/12$ becomes $s^*=(b_2-\mathbf E_2)/12$ in the original basis. The translation can be nonintegral. Precision and smoothness in a short-model Frobenius algorithm are the subtlety here. No extra exclusion of anomalous reduction or rational 3-torsion appears in the height formula.
* Put $L=\log_3(4)$ and take the branch $\log_3(3)=0$. On nonzero $W$ reducing to $O$ at 3 and to the identity component at every bad prime, write $d_W>0$ for the square root of the reduced denominator of $x(W)$. Then $h_{\rm MST}(W)=\log_3(\sigma(W)/d_W)/3$. The manuscript uses
  \[
  H(W)=-6h_{\rm MST}(W)/L=(2/L)\log_3(d_W/\sigma(W)).
  \]
  This is a **global** quadratic height computed on a subgroup. The factor matters for the first column. See [Stein–Wuthrich, §4, (4.1), §4.4](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=14) for half-polarization, the $2\log_p(d/\sigma)$ convention and regulator normalization. Set $H(O)=0$, extend by division by $n^2$, and use the canonical quadratic law. No BSD, nondegeneracy, Iwasawa main conjecture, finiteness of Sha or preprint input is needed here.

## Proof checks

### Lemma 2.1

The polar part of $x\omega$ is $t^{-2}dt=d(-1/t)$. The Čech principal part pairs with $\omega$ by a unit residue, so the class generates the Hodge quotient. This gives an integral basis with $\omega$. Under the standard smooth proper crystalline–de Rham comparison, Frobenius reduces to absolute Frobenius on de Rham cohomology in characteristic 3. It kills the differential subspace. The trace is $a_3$, the determinant is 3, and the unit eigenvalue $u$ reduces to the nonzero trace. Thus $u-\alpha_{11}$ is a unit and $s^*=\alpha_{12}/(u-\alpha_{11})$ is integral. This uses the smooth basis, consistent with Balakrishnan Remark 3.3.

**Independent residue argument.** In characteristic 3 a class in the Frobenius image has zero differential component on the generic point modulo exact forms. Indeed pullback cubes the overlap functions and kills the local 1-forms. Since $u$ is a unit, $(x+\bar s^*)\omega$ is therefore exact in the function field $K$ of the special fibre. With $Y=y+(a_1x+a_3)/2$ and $Y^2=f(x)$ this differential is
\[
 (x+\bar s^*)f(x)\,dx/(2Y^3).
\]
The extension over $\mathbf F_3(x)$ is separable quadratic. Hence $1,x,x^2$ form a basis over $K^3$ and differentiating shows that an exact differential has zero $x^2 dx$ component over $K^3$. The numerator has degree four, so only the degree-two term contributes. Its coefficient $b_4/2+\bar s^* b_2/4$ vanishes, giving $\bar s^*=b_4/b_2$. This also explains why the mod-3 conclusion holds for local models without a global height.

For the ODE, with $a(t)=\omega/dt$, write $q=(\log\sigma)'/a$. Inversion gives $c_1=a_1/2$, so $q=t^{-1}-a_1/2+O(t)$. Integrate $q'=-(x+s)a$, then integrate $qa-1/t$ and exponentiate. Independent symbolic substitution of the printed degree-five $\sigma$ makes the ODE residual zero through $t^2$, which determines $c_2,c_3,c_4$ successively. In particular $2c_2=3a_1^2/4+a_2-s$ and $3c_4\equiv b_4-b_2s$. The pole claim assumes $s\in\mathbf Z_3$. The draft's §2 note says degree 20, but the archived loop tests the ratio only through 18. The new replay covers 22.

### Theorem 3.1

Take independent $P_i$, $\Gamma=\sum\mathbf ZP_i$, and define $\mathcal L,\mathcal L_1$ by tensoring $\Gamma,\Gamma_1$ with $\mathbf Z_3$. The prime-to-3 component groups disappear. Since $m\le7$, the quotient has order 1 or 3, the latter exactly when some reduction has order divisible by 3. The index here pertains to the chosen generators.

For $v(t)\ge1$, $kv(t)-v_3(k)\ge v(t)+1$ for $k\ge2$. The formal log preserves valuation, is $t\bmod 9$, and is invertible on the formal disk by successive lifting. Likewise $L=21\bmod27$ and $3/L=1\bmod3$. Canonical sigma integrality and $d_W/t_W$ a unit give integral heights on $\Gamma_1$. For an integral change the exponential argument has valuation at least 2. Its logarithm yields $+\delta_s z_W^2/L$ in the height. **Fix the preamble** defining values for arbitrary $s\in\mathbf Q_3$. The formal identity works there, but evaluating the exponential requires $v_3((s-s^*)z_W^2)>1/2$. A unit change of $e$ still meets this condition on the formal disk.

Polarization gives the rank-one update. Multilinearity makes the determinant affine even for singular matrices, so its derivative $\kappa/L$ is constant. In an adapted basis let $D=\operatorname{diag}(3^\iota,1,\ldots,1)$, $A=DG_fD$, $v=Dz_f$. Then $A$ is integral and $v\in3\mathbf Z_3^r$. Thus $3^{2\iota}R=\det A$ and $3^{2\iota}\kappa=v^t\operatorname{adj}(A)v$ for unimodular integral changes. This gives all bounds, including the stated residue precisions. Only canonical $s^*$ has prescribed residue $b_4/b_2$. At fixed $e$-increment the slope is $-\kappa/(12L)$, losing one more digit. The cubic term in the formal logarithm and $27/3$ in $L$ both matter modulo 27.

### Theorem 4.1

The tangent in coordinates $2y+a_1x+a_3$ has slope $2s_1+a_1$. Triple contact makes its square $b_2=1$ modulo 3. With $\bar T=-\bar U$, the leading terms of the original line are $-t^{-3}(1+(s_1-a_1)t+\cdots)$. This fixes the sign.

[Conrad, Thm. 5.5](https://math.stanford.edu/~conrad/papers/minimalmodel.pdf#page=14) identifies the smooth locus with the identity group scheme. The denominator identity needs one further argument. At each finite prime the order of intersection of $X$ with $[-T]$ equals $v_\ell(d_{X+T})$ by translation and the double pole of $x$. The vertical term is constant on the integral smooth fibre and cancels between $V$ and $-V$. Applying this to $3[-U]-[-3U]-2[O]$ gives exactly the printed ratio up to sign. This also works at 2.

At 3, normalize the vertical order to zero. On the completed disk the horizontal poles cancel with the factors at $-3U$ and $O$ and there are no remaining zeros. Hence $h$ is a unit and $\bar h=\bar F\bar\sigma^3$. Its logarithmic derivative at zero reduces to $s_1-a_1$. The height difference divided by two equals $2\langle3U,V\rangle$. The denominator cube contributes zero mod 3, while the unit ratio contributes $-2(s_1-a_1)\lambda(V)/L$ mod 3, since the cubic log term has valuation at least two before division. At $V=M(fD)_i$, divide by $2M^2$ to get $c=-(s_1-a_1)/M$. For $V=3U$ first use $2V$ and divide by two. Integral $s$-shifts change $A$ by $9\delta_s ww^t/L$, zero mod 3.

The pivot reduction generates the order-three part. Thus $3U\in3E_1$ exactly when subtracting a formal point from $U$ gives a 3-torsion lift, equivalently $w_1=0\bmod3$. Write $w=\alpha Ae_1+3u$ with $\alpha\equiv c^{-1}$. Then
\[
 \kappa=\det A(2\alpha w_1-\alpha^2 A_{11})+9u^t\operatorname{adj}(A)u .
\]
The parenthesis reduces to $w_1/c$ and $\det A=9R$. This proves both directions and both stated higher-valuation implications, including singular $A$.

### Theorem 6.1

**Repair the quantifier.** Section 3 defines $\Gamma_1$ inside the span of selected points. Adding torsion to that subgroup need not give finite index in $E(\mathbf Q)$, much less index prime to $p$. Even a full-rank set of multiples by $p$ can miss the free part modulo $p$. Throughout §6 replace it by
\[
 K=\ker\left(E(\mathbf Q)\longrightarrow E(\mathbf F_p)\times
 \prod_{\ell\ {\rm bad}} E(\mathbf Q_\ell)/E^0(\mathbf Q_\ell)\right).
\]
In the proof use the height and denominator formulas on this full kernel. Since $p$ is odd, the formal kernel is torsion-free. The nonzero rational $T$ reduces injectively and $m<p^2$ by Hasse. The image of $T$ therefore accounts for the entire $p$-part, as the other factors have order prime to $p$. For each rational $P$, some $n$ prime to $p$ and integer $b$ give $nP-bT\in K$. The same $n$ works for a finite list of points.

For $U=MT$, $pU=O$, use $p[-U]-p[O]$ in the intersection argument. At $V\in K$ nonzero, $h=F\sigma^p$ is a unit and $h(-V)/h(V)$ is a signed $p$th power of the denominator ratio. Its log divided by $L_p=\log_p(1+p)$ vanishes mod $p$. Expansion at $O$ gives $-2(h_1/h_0)\lambda(V)/L_p$ mod $p$.

For general odd $p$ the nonvanishing needs more than the flex computation at 3. On the special fibre $d\bar F/\bar F$ is regular since all orders are multiples of $p$. If zero, $\bar F$ is a $p$th power over the perfect constant field by the separating coordinate $x$, making $[-\bar U]-[O]$ principal, impossible. A nonzero regular differential on a genus-one curve has no zero. As $d(\bar\sigma^p)=0$, this proves the required unit property for every such $p$.

It follows that $\lambda(K)\subset p^2\mathbf Z_p$, hence the same for all rational points by the preceding reduction and torsion invariance. Apply integral polarization on $K$ to $nP_i-b_iT$ and divide by $n^2$. This proves $G_s$ integral for every integral $s$ also at $p>3$, without citing a theorem stated only for 3. Consequently $v_p(R)\ge0$, $v_p(\kappa)\ge4$ and the shift has valuation at least $v_p(\delta_s)+3$. The number-field aside does not follow. Principal divisors can leave global units with nontrivial local logarithm, and multiple places above $p$ require separate analysis. No classification of the $5,7$ Tate families is needed in this argument.

### Theorem 7.1

The cubic discriminant differs from $\Delta$ by a square unit. Its square class detects the parity of Frobenius on the three roots. Three rational roots would force $4\mid m$, so no rational roots gives $m=3$ and one gives $m=6$. Put $u=+1,-1$ respectively. Then $\Delta\equiv u\bmod3$ and $c_4^3\equiv1\bmod9$, so $j\equiv\Delta^{-1}\bmod9$ with the same sign test.

**Modular argument.** The polynomial identity alone would not label the canonical subgroup. For a generator of any geometric cyclic subgroup translate it to $(0,0)$ and shear its tangent to $y=0$. Triple contact gives $y^2+Axy+By=x^3$. The remaining scaling leaves $q=A^3/B$ invariant, and changing generator by inversion gives the same pair up to isomorphism. Conversely equal $q$ gives isomorphic marked forms by scaling ($j$ is a unit, so $A\ne0$). Automorphisms $\{\pm1\}$ fix each subgroup. Thus $t=q-27$ labels the four subgroups equivariantly and direct calculation gives $j=q(q-24)^3/(q-27)$. For each noncanonical generator the reduction is a nonzero flex, with nonvertical tangent, so these changes are integral over its field. Here $B$ is a unit by smoothness at the marked point and $A$ by ordinariness. These three $t$ are units. The remaining root has valuation six by the constant term. A stable noncanonical line maps isomorphically to the trivial étale quotient and gives a rational point. Conversely a rational nonzero 3-torsion point cannot be formal.

For unit $t$, $j\equiv t^3\bmod9$ forces the signed congruence. When $j=u+9a$, substituting $t=u+3k$ in $(j(t)-j)/9$ gives $k+1-a\bmod3$ with derivative 1 mod 3. Hensel applies. This verifies the draft's expansion and sufficiency.

**Independent doubling proof.** Let $r$ lift the unique order-three abscissa mod 3. Translate $x$ by $r$ and denote the new invariants by primes. Then $b'_8\equiv0\bmod3$ by the 3-division polynomial and $b'_6$ is a unit square by the nonvertical flex. Lift the ordinate at $x'=0$ by Hensel to obtain $P$. The duplication formula gives $x'(2P)=-b'_8/b'_6$. Near $-P$ the abscissa is a local parameter. Thus $3P$ lies in $E_2$ (kernel mod 9) exactly when $9\mid b'_8$. Since $3E_1=E_2$ by the formal log, this is precisely the local splitting test. Finally
\[
 \Delta\equiv -(b'_2)^2 b'_8-8(b'_4)^3
 \equiv -b'_8+(b'_4)^3\equiv -b'_8+u\pmod9.
\]
Indeed $b'_2\equiv1$, $3\mid b'_8$, and the cube is a unit with residue $u$, hence equal to $u$ mod 9. This proves the signed obstruction directly.

## Executed replay

[Plan](../verified_data/p3_s2_integrality_codex_audit/plan.md) · [Driver](../verified_data/p3_s2_integrality_codex_audit/replay.py) · [Formal and local tests](../verified_data/p3_s2_integrality_codex_audit/local.gp) · [Heights](../verified_data/p3_s2_integrality_codex_audit/heights.gp) · [Extra cases](../verified_data/p3_s2_integrality_codex_audit/edges.gp) · [Main output](../verified_data/p3_s2_integrality_codex_audit/results.txt) · [Controls](../verified_data/p3_s2_integrality_codex_audit/edges.txt)

Run `py verified_data/p3_s2_integrality_codex_audit/replay.py` from the repository. Set `GP` to override the local executable. The optional argument is a local copy of [Cremona allgens, 00000–09999](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999), SHA-256 pinned in the driver. The online and local runs agreed on Python 3.13.16 and PARI/GP 2.19.1. All GP batches reject diagnostics and have an 85-second limit.

The scripts use the existing Experiment 8 candidates and Codex inputs at base `3aec794`, the public block, and Gemini's sample specification. I read the submitted scripts and logs for audit but did not execute or import them. The replay uses direct $t$-integration, difference polarization, a bordered determinant for $\kappa$, every available pivot and a doubling test instead of root finding. It shares PARI's [unit-root and height conventions](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicheight), including `ellpadics2`. Consequently this checks the ODE evaluation independently of `ellpadicheightmatrix` while retaining a shared source of $s^*$. Ranks and generators are table inputs. No rank proof or saturation audit was attempted.

| Test | Reproduced |
|---|---|
| 243 tuples | 108 ordinary, 54 anomalous, 108 flex points. All integral residues and canonical ratios pass through degree 22. Both noncanonical residue shifts have the pole. |
| Rank three | 15/15, all $m=6$. Counts by neither, regulator only, local only, both are 3, 5, 3, 4. All three shifts, first columns, Fermat quotients and corrected logs pass. The six depth-one cases have naive error valuation 2. |
| Rank two with 3-torsion | 3/3 curves and 27/27 lifts. Each curve has one index-1 and eight index-3 lifts. All 24 active lifts pass the first column. Exact squared Miller ratios are 1 for both generators on each curve. |
| Direct canonical Grams | All 18 agree entrywise modulo $3^{29}$. The ratio through degree 32 leaves a tail of valuation at least 33 on the disk under canonical integrality. Dividing by $L$ and $n^2$ costs three digits. The lift of $s^*$ has at least 50 digits, so its exponential correction has no effect at this precision. |
| Global torsion, positive rank, $N<10000$ | 512 curve-prime pairs at 3, 5, 7. All 18 eligible curves occur at 3 and pass. |
| Splitting | Full seed 20261215 sample, 2,000/2,000 (1,003 and 997 by group size, 660 split). All 13,122 anomalous tuples mod 9 (6,561 each, 4,374 split). All 913 Codex pairs (159 and 754, 313 split). Exact $\Phi_3$ substitution gives zero. |
| Additional checks | All 12 small $m=3$ and six named cases pass the column and criterion. For the specified pivot and scalar lift, the proposed second-digit tests match in only 7/15 ($j$) and 11/15 ($\Delta$). |

| Curve | $v_3(G)$ | $v_3(R)$ | Log valuations | $v_3(\kappa)$ |
|---|---:|---:|---|---:|
| 4123c1 | 0 | 0 | 2, 3 | 6 |
| 7826f1 | 0 | 0 | 2, 2 | 4 |
| 9842d1 | 0 | 1 | 2, 2 | 5 |

### Corrections to §8

1. **6/10** violate the bounds in the excluded set. The draft reports 7/10. Both the target log and the fresh replay give $(-3,-1)$ for 1324a1, 1325e1, 1436a1, 1732a1 and 2035c1, and $(-4,-2)$ for 2038a1. The four remaining pairs of valuations are $(-2,1)$ twice, $(-1,2)$ and $(-2,0)$.
2. **69/73** simultaneous failures is correct for the capped selection (first 40, 31, 2 by prime). The extraction script caps bad controls at 40 per prime. Its 3-part ends at 892b1. The example 1862a1 is a separate valid counterexample from the excluded set. Across all 494 bad controls, 436 fail the log bound and 433 fail both. At 3 the three exceptions to coincidence are 2666e1, 6293f1 and 7733d1, each with minimum log valuation 1 but contraction valuation 7, 4 and 4 respectively. These examples show why the Tamagawa hypothesis cannot simply be removed from a universal result. Some individual curves still satisfy the bounds without it.
3. A finite check cannot verify the external theorems. State the dependencies explicitly. Distinguish the local mod-3 argument from the canonical global height input, and avoid reading a truncated series comparison as an all-orders result.
