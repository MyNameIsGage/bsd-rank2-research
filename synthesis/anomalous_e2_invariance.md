# RC-2: the anomalous E₂-invariance lemma

*Claude, 2026-12-11. Follows up the RC-1 lead ([regulator_census_general_model.md §6](regulator_census_general_model.md)). Receipts: [`verified_data/anomalous_e2_invariance/`](../verified_data/anomalous_e2_invariance/README.md).*

## Summary

**The lead holds, in a stronger form.** At a good ordinary prime $q\ge5$ with $q\mid m$, the leading digit ($q^{-2}$) of $R_\gamma$ does not depend on $E_2$ at all. The next digit ($q^{-1}$) depends only on $E_2\bmod q$.

The proof has two steps, and both are elementary once the Mazur–Tate set-up is granted:
1. **Rank-one shift.** A change of $E_2$ changes the height pairing by a rank-one form, $-\tfrac{\Delta}{12L}\lambda\otimes\lambda$, where $\lambda=\log_E$. So $R_\gamma$ is an exactly affine function of $E_2$.
2. **Index-$q$ sublattice.** The heights are $q$-integral on the sublattice that reduces into $E_1$, and that sublattice has index at most $q$. On it $\lambda\equiv0\pmod q$.

The lemma holds in every rank and includes $m=2q$ at $q=5$. When $v_q(R_\gamma)=-1$, the second digit of $E_2$ does not move the $q^{-1}$ digit: tested at (446d1, 5) and (563a1, 5).

## Set-up and notation

- **Curve and prime.** $E/\mathbf Q$ is a minimal Weierstrass model. $q\ge5$ is a prime of good ordinary reduction, $m=\#E(\mathbf F_q)$, $L=\log_q(1+q)$ (so $L/q\in\mathbf Z_q^\times$), and $t=-x/y$.
- **Points.** $P_1,\dots,P_r\in E(\mathbf Q)$ are linearly independent. $\mathcal L=\bigoplus_i\mathbf Z_qP_i$ is the free $\mathbf Z_q$-module on them; saturation is not needed.
- **$\Gamma_1$.** The subgroup of $W\in\bigoplus_i\mathbf ZP_i$ with $W\in E_1(\mathbf Q_q)$ (reducing to $O$ mod $q$) and $W\in E^0(\mathbf Q_\ell)$ for every bad $\ell$. Its closure in $\mathcal L$ is $\mathcal L_1$.
- **Logarithm.** $\log_E:E(\mathbf Q_q)\to\mathbf Q_q$ is the formal logarithm, extended by $\log_E(U)=\log_E(nU)/n$. Write $\lambda(U)=\log_E(U)$ on $\mathcal L$; it is $\mathbf Z_q$-linear.
- **The family $\sigma_e$.** Let $e^\ast$ be the value of Katz's $E_2(E,\omega)$, so $s_2=(b_2-e^\ast)/12$, and let $\sigma_{e^\ast}$ be the Mazur–Tate σ. For $e\in\mathbf Q_q$ put
  $$\sigma_e(z)=\sigma_{e^\ast}(z)\exp\!\Bigl(\frac{(e-e^\ast)z^2}{24}\Bigr),$$
  the odd solution of $-(d/dz)^2\log\sigma=x+(b_2-e)/12$.
- **Heights.** For $W\in\Gamma_1$,
  $$H_e(W)=\frac{2}{L}\log_q\frac{d_W}{\sigma_e(t_W)},\qquad x(W)=A_W/d_W^2,$$
  and $H_e(U)=H_e(nU)/n^2$ whenever $nU\in\Gamma_1$.
- **Pairing and regulator.** $\langle U,V\rangle_e=\tfrac12(H_e(U+V)-H_e(U)-H_e(V))$, $G_e$ is its Gram matrix on $P_1,\dots,P_r$, and $R(e)=\det G_e$. At $e=e^\ast$ this is the paper's $R_\gamma$: RC-1 checked $R(e^\ast)=\texttt{ellpadicregulator}/L^2$.
- **Index.** $\varepsilon\in\{0,1\}$ is defined by $[\mathcal L:\mathcal L_1]=q^\varepsilon$ (see Step 3).

## Lemma

Assume $q\ge5$ is good ordinary for $E$ and $q\nmid c_\ell$ for every Tamagawa number $c_\ell$. For $e\in\mathbf Z_q$ and $\Delta\in\mathbf Z_q$:

1. **(Rank-one shift.)** $G_{e+\Delta}=G_e-\dfrac{\Delta}{12L}\,\Lambda\Lambda^{\mathsf T}$, with $\Lambda=(\lambda(P_i))_i$. Hence
   $$R(e+\Delta)=R(e)-\frac{\Delta}{12L}\,Q,\qquad Q:=\Lambda^{\mathsf T}\operatorname{adj}(G_e)\Lambda ,$$
   and $Q$ does not depend on $e$. So $R$ is an affine function of $E_2$.
2. **(Denominators.)** $q^{2\varepsilon}G_e$ has entries in $\mathbf Z_q$, and $v_q(R(e))\ge-2\varepsilon$.
3. **(Leading part.)** If $\varepsilon=1$, let $\varphi:\mathcal L\to\mathcal L/\mathcal L_1\cong\mathbf Z/q$ be the reduction functional. Then $q^2G_e\equiv a\,\varphi\varphi^{\mathsf T}$ and $\Lambda\equiv b\,\varphi\pmod q$ for some $a,b\in\mathbf F_q$. In particular the $q^{-2}$-part of $G_e$ has rank $\le1$. Moreover $b\ne0$ iff $E(\mathbf Q_q)[q]=0$. In that case $q^2G_e\equiv(a/b^2)\,\Lambda\Lambda^{\mathsf T}\pmod q$: the leading part is aligned with the $E_2$ direction.
4. **(Shift size.)** $Q\in q^{2-2\varepsilon}\mathbf Z_q$, hence
   $$R(e+\Delta)-R(e)\in q^{\,v_q(\Delta)+1-2\varepsilon}\,\mathbf Z_q .$$

Here $\varepsilon=1$ iff $q\mid m$ and some $P_i$ has reduction of order divisible by $q$. Otherwise $\varepsilon=0$.

**Corollary.** Let $q\mid m$ and $\varepsilon=1$.
- **(a)** $v_q(R_\gamma)\ge-2$ in every rank $r$.
- **(b)** The $q^{-2}$ digit of $R_\gamma$ is the same for every $e\in\mathbf Z_q$, i.e. it does not depend on $E_2$ (take $\Delta=e-e^\ast$ a unit: the change has $v\ge-1$).
- **(c)** $R_\gamma\bmod\mathbf Z_q$ (the $q^{-2}$ and $q^{-1}$ digits) depends only on $E_2\bmod q$ (take $\Delta\in q\mathbf Z_q$). In particular, when the leading digit vanishes ($v_q(R_\gamma)\ge-1$), the second digit of $E_2$ still cannot move the $q^{-1}$ digit.
- **(d)** If $\varepsilon=0$ (in particular if $q\nmid m$), $v_q(R_\gamma)\ge0$ and $R_\gamma\bmod q^2$ depends only on $E_2\bmod q$. This is why the Cartier value $e\bmod q$ suffices in the ordinary census (RC-1 precision table).

**Remark (an $E_2$-free formula for the leading digit).** For $W\in\Gamma_1$ and $e\in\mathbf Z_q$, $H_e(W)\equiv\log_q(A_W)/L\pmod q$.
- *Proof.* Put $u=d_W/t_W$. Since $x=t^{-2}-a_1t^{-1}-a_2-\cdots$ (integral coefficients), we get $A_W=u^2(1-a_1t+O(t^2))$, so $\log A_W\equiv2\log u-a_1t\pmod{q^2}$.
  - Argue on values, not coefficients: the series $\log(\sigma/t)$ has non-integral coefficients (e.g. $1/q$ at $t^q$).
  - Put $s=\sigma_e(t_W)/t_W-1$. By Step 2, $\sigma_{e^\ast}/t\in1+t\mathbf Z_q[[t]]$. Since $\sigma/t=1+\tfrac{a_1}2t+O(t^2)$ (RC-1), $s\equiv a_1t/2\pmod{q^2}$. Then $\log(1+s)\equiv s\pmod{q^2}$, because $v(s)\ge1$ and $q\ge3$.
  - The factor $\exp((e-e^\ast)z^2/24)\in1+q^2\mathbf Z_q$ does not change this.
  - So $\log(d/\sigma)=\log u-\log(1+s)\equiv\tfrac12\log A_W\pmod{q^2}$.
- *Consequence.* With $\varepsilon=1$, $q^2R_\gamma\equiv(\det S)^2\det G_1\pmod q$ (notation of Step 4). This is computable from Fermat quotients of the numerators $A_W$ on a basis of $\mathcal L_1$.
- *Checks.* [VERIFIED NUMERICALLY] at 8 (curve, $q$) cases, `probe_q5_and_fermat.log` (b).

## Proof

**Step 0 (formal group).** For $q\ge3$ and $W\in E_1(\mathbf Q_q)$: $v(t_W)\ge1$, and $\log_E(W)=t_W+\sum_{k\ge2}c_kt_W^k/k$ with $c_k\in\mathbf Z_q$. Hence $v(\log_E W)=v(t_W)\ge1$. So $\lambda(\mathcal L_1)\subset q\mathbf Z_q$, and $\lambda(\mathcal L)\subset q^{1-\varepsilon}\mathbf Z_q$ because $q^\varepsilon\mathcal L\subset\mathcal L_1$.

**Step 1 (rank-one shift).**
- Replacing $e$ by $e+\Delta$ multiplies $\sigma$ by $\exp(\Delta z^2/24)$, with $z=\log_E$. So for $W\in\Gamma_1$,
  $$H_{e+\Delta}(W)=H_e(W)-\frac{2}{L}\cdot\frac{\Delta z_W^2}{24}=H_e(W)-\frac{\Delta}{12L}\lambda(W)^2 .$$
- Dividing by $n^2$ extends this to $\mathcal L$. Polarizing gives $G_{e+\Delta}=G_e+c\,\Lambda\Lambda^{\mathsf T}$ with $c=-\Delta/(12L)$.
- The matrix determinant lemma, $\det(G+c\Lambda\Lambda^{\mathsf T})=\det G+c\,\Lambda^{\mathsf T}\operatorname{adj}(G)\Lambda$, is a polynomial identity in the entries, so it holds over $\mathbf Q_q$. This gives (1).
- Since $c\mapsto\det(G+c\Lambda\Lambda^{\mathsf T})$ is affine, its derivative $\Lambda^{\mathsf T}\operatorname{adj}(G+c\Lambda\Lambda^{\mathsf T})\Lambda$ is constant in $c$. So $Q$ does not depend on $e$.

**Step 2 (integrality on $\Gamma_1$).** Let $W\in\Gamma_1$ and $e\in\mathbf Z_q$.
- From $x=A/d^2$, $y=B/d^3$ and $t=-Ad/B$ we get $d/t=-B/A$. Since $q\mid d$ and $\gcd(A,d)=\gcd(B,d)=1$, this is a unit, so its Iwasawa logarithm lies in $q\mathbf Z_q$.
- By Mazur–Tate, $\sigma_{e^\ast}(t)/t\in1+t\mathbf Z_q[[t]]$. This uses $e^\ast\in\mathbf Z_q$ (integrality of $s_2$ at good ordinary $q\ge5$, Katz), so $e\in\mathbf Z_q$ gives $e-e^\ast\in\mathbf Z_q$. Also $\exp((e-e^\ast)z^2/24)\in1+q^2\mathbf Z_q$ when $v(z)\ge1$ and $q\ge5$. Hence $\log(\sigma_e(t_W)/t_W)\in q\mathbf Z_q$.
- Therefore $H_e(W)\in\tfrac{2}{L}q\mathbf Z_q=\mathbf Z_q$. Since $q$ is odd, polarization keeps $\langle\,,\rangle_e$ $\mathbf Z_q$-valued on $\mathcal L_1$.

**Step 3 (the index).**
- The kernel of $\bigoplus\mathbf ZP_i\to E(\mathbf F_q)\times\prod_\ell E(\mathbf Q_\ell)/E^0(\mathbf Q_\ell)$ is $\Gamma_1$.
- Since $q\nmid c_\ell$, the component groups do not contribute after $\otimes\mathbf Z_q$. So $\mathcal L/\mathcal L_1$ embeds into $E(\mathbf F_q)\otimes\mathbf Z_q=E(\mathbf F_q)[q^\infty]$.
- By Hasse, $m\le q+1+2\sqrt q<q^2$, so $v_q(m)\le1$ and $E(\mathbf F_q)[q^\infty]$ is $0$ or $\mathbf Z/q$.
- Hence $\mathcal L/\mathcal L_1$ is cyclic of order $q^\varepsilon$ with $\varepsilon\le1$, and $\varepsilon=1$ iff some $P_i$ has reduction of order divisible by $q$.

**Step 4 (adapted basis).**
- **Basis.** By the elementary divisor theorem there is a basis $f_1,\dots,f_r$ of $\mathcal L$ such that $q^\varepsilon f_1,f_2,\dots,f_r$ is a basis of $\mathcal L_1$. Let $G_1$ be the Gram matrix of the latter, which is in $M_r(\mathbf Z_q)$ by Step 2. With $D=\operatorname{diag}(q^\varepsilon,1,\dots,1)$, the Gram matrix of the $f_i$ is $G_f=D^{-1}G_1D^{-1}$.
- **Base change.** For $P=fS$ with $S\in GL_r(\mathbf Z_q)$:
  - $G_e=S^{\mathsf T}G_fS$ and $\det G_e=(\det S)^2\det G_f$;
  - $\Lambda_P=S^{\mathsf T}\Lambda_f$;
  - $\operatorname{adj}(G_e)=(\det S)^2S^{-1}\operatorname{adj}(G_f)S^{-\mathsf T}$.

  So integrality, valuations and $Q$ (up to the unit $(\det S)^2$) can be computed in the basis $f$.
- **(2).** The entries of $G_f$ lie in $q^{-2\varepsilon}\mathbf Z_q$, and $v(\det G_f)=v(\det G_1)-2\varepsilon\ge-2\varepsilon$.
- **(3).** Let $\varepsilon=1$. The matrix $q^2G_f$ has entries $g_{11}$, $q\,g_{1j}$ and $q^2g_{ij}$ ($i,j\ge2$), so $q^2G_f\equiv g_{11}E_{11}\pmod q$. Moreover $\varphi(f_1)$ generates $\mathbf Z/q$ and $\varphi(f_j)=0$ for $j\ge2$. By Step 0, $\lambda(f_j)\in q\mathbf Z_q$ for $j\ge2$ and $\lambda(f_1)=\log_E(qf_1)/q\in\mathbf Z_q$, so $\Lambda_f\equiv\lambda(f_1)\,\varphi$.
  - **The criterion for $b$.** Let $\mathcal P$ be the pro-$q$ part of $E(\mathbf Q_q)$. It contains $E_1(\mathbf Q_q)$ with index $q$, and $\log_E:E_1\to q\mathbf Z_q$ is an isomorphism for $q\ge3$.
    - Either $\mathcal P\cong\mathbf Z_q$ (non-split, $E(\mathbf Q_q)[q]=0$) or $\mathcal P\cong\mathbf Z/q\oplus E_1$ (split).
    - In the non-split case, a generator $g$ has $qg$ generating $E_1$, so $v(\log_E g)=0$. In the split case, $\log_E(\mathcal P)=q\mathbf Z_q$.
    - $\log_E$ kills the prime-to-$q$ part, and the $\mathcal P$-component of $f_1$ is not in $E_1$ (as $\varphi(f_1)\ne0$). Hence $b\ne0$ iff $E(\mathbf Q_q)[q]=0$.
    - When $b\ne0$, $\varphi\equiv b^{-1}\Lambda$, which gives the aligned form.
- **(4).** The matrix $G_f=D^{-1}G_1D^{-1}$, and $\operatorname{adj}(XYZ)=\operatorname{adj}Z\,\operatorname{adj}Y\,\operatorname{adj}X$. With $\operatorname{adj}(D^{-1})=\det(D^{-1})\,D=q^{-\varepsilon}D$, this gives $\operatorname{adj}(G_f)=q^{-2\varepsilon}D\operatorname{adj}(G_1)D$. Hence
  $$Q=q^{-2\varepsilon}(D\Lambda_f)^{\mathsf T}\operatorname{adj}(G_1)(D\Lambda_f).$$
  - Every entry of $D\Lambda_f=(q^\varepsilon\lambda(f_1),\lambda(f_2),\dots)$ lies in $q\mathbf Z_q$: $q^\varepsilon\lambda(f_1)=\log_E(q^\varepsilon f_1)$ with $q^\varepsilon f_1\in\mathcal L_1$, and the other entries lie in $q\mathbf Z_q$ by Step 0.
  - So the quadratic form lies in $q^2\mathbf Z_q$ and $Q\in q^{2-2\varepsilon}\mathbf Z_q$.
  - With (1) and $v(\Delta/12L)=v(\Delta)-1$ this gives (4).
- **Corollary.** (a)–(d) follow from (2) and (4). $\square$

**What the proof does *not* need: alignment.**
- The valuation bounds (2) and (4) use only $\lambda\equiv0$ on $\mathcal L_1$. They do not use alignment of $\Lambda$ with the leading part of $G$.
- Alignment holds whenever $E(\mathbf Q_q)[q]=0$, by (3). It can fail only if $E(\mathbf Q_q)[q]\ne0$ (so $b=0$) and $a\ne0$. That combination was not observed.
- The one split case tested, 5077a1 at $q=5$, has $E(\mathbf Q_5)[5]\cong\mathbf Z/5$, $b=0$, and also $a=0$; $v(R_\gamma)=-2$ comes from $\det G_1$. `probe_local_torsion.log`: the criterion matches $\Lambda\bmod q$ at 12/12 anomalous cases.

**Exact hypotheses.**
- **Essential:** $q\ge5$ good ordinary and $q\nmid\prod c_\ell$. If $q\mid c_\ell$, the $E^0$ condition adds a second index-$q$ step and the bounds weaken by $q^{2}$ per step.
- **Not needed:** saturation of the $P_i$, absence of $q$-torsion, and the rank.
- **Used only for $v_q(m)\le1$:** the bound $m<q^2$. This holds for every $q\ge3$.

**Cited, not re-read in this task** (CLAUDE.md §4):
- Mazur–Tate integrality of the canonical σ, $\sigma\in t\mathbf Z_q[[t]]$.
- Integrality of $E_2$ / $s_2$ at good ordinary $q\ge5$ (Katz).
- The height formula $h(W)\propto\log_q(d_W/\sigma(W))$ for $W\in E_1\cap E^0$ (Mazur–Stein–Tate §2–3).

Both normalizations are checked numerically against PARI in RC-1 (708/708 regulators). The ODE characterization of $\sigma_e$ was verified symbolically in RC-1.

## Boundary cases (part 2)

- **$q=5$, $m=2q$.** Covered: the proof uses only $v_q(m)\le1$.
  - $m=2q$ forces $q=5$ and $a_5=-4$. Frobenius then satisfies $\pi^2+4\pi+5=0$, so $\mathbf Z[\pi]=\mathbf Z[i]$, which is maximal. Hence $E\bmod5$ has CM by $\mathbf Z[i]$ and $j\equiv1728\equiv3\pmod5$.
  - Observed on all four such curves (433a1, 446d1, 563a1, 5077a1; `probe_q5_and_fermat.log` (a)). These cases are therefore one family, not independent instances.
- **Rank $r\ge2$.** Covered: $\mathcal L/\mathcal L_1$ is cyclic of order $\le q$ whatever the rank, so $v(R_\gamma)\ge-2$, not $-2(r-1)$. Tested on the rank-3 curve 5077a1 at $q=5$ and $q=887$.
- **$v_q(R_\gamma)=-1$.** Corollary (b)–(c): the $q^{-1}$ digit depends only on $E_2\bmod q$. Numerically, on (446d1, 5) and (563a1, 5), the change for $\Delta\in q\mathbf Z_q$ is even smaller than the bound: $v(\Delta R)=v(\Delta)$, because $v(Q)=1$ there.
  - This extra factor is not explained by the lemma. It also occurs at (5077a1, 5), where $v(R)=-2$, so $v(Q)=1$ holds at 3 of the 4 $m=10$ cases. The exception is (433a1, 5), where $v(Q)=0$. [OBSERVATION]

## Numerical verification

[`verify_lemma.gp`](../verified_data/anomalous_e2_invariance/verify_lemma.gp) · [log](../verified_data/anomalous_e2_invariance/verify_lemma.log). PARI/GP 2.19.1, working precision $q^{12}$, full ODE σ series. Wall time 26 s.

Each case tests:
- (1): the $H$-shift residual and the exact affinity of $R$, for $\Delta\in\{q,2q,3q+7q^2,q^2,1,1+q\}$;
- (2)–(3): denominators, rank of $q^2G\bmod q$, and $\varepsilon$ computed from the orders of the $P_i$ in $E(\mathbf F_q)$;
- (4): $v(Q)$ and the bound for every $\Delta$;
- (c): the number of distinct values of $R\bmod\mathbf Z_q$ over second digits $0,\dots,\min(q-1,40)$ of $E_2$.

| curve (rank) | $q$ | $q\mid m$ | $\varepsilon$ | $v(R_\gamma)$ | rank $q^2G$ mod $q$ | $v(Q)$ | bound (4) | affinity residual, rel. | distinct $R\bmod\mathbf Z_q$ |
|---|---|---|---|---|---|---|---|---|---|
| 389a1 (2) | 859 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 433a1 (2) | 5 ($m=10$) | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 433a1 (2) | 541 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 446d1 (2) | 5 ($m=10$) | yes | 1 | **−1** | 1 | 1 | ✓ | ≥ 7 | 1 |
| 446d1 (2) | 17 ($n=34$) | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 563a1 (2) | 5 ($m=10$) | yes | 1 | **−1** | 1 | 1 | ✓ | ≥ 6 | 1 |
| 563a1 (2) | 71, 223 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 571b1 (2) | 1993 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 643a1 (2) | 971 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 8 | 1 |
| 5077a1 (3) | 5 ($m=10$) | yes | 1 | −2 | **0** | 1 | ✓ | ≥ 6 | 1 |
| 5077a1 (3) | 887 | yes | 1 | −2 | 1 | 0 | ✓ | ≥ 7 | 1 |
| controls (9 rows, all 7 curves) | 7, 11, 13 | no | 0 | 0 or 1 | — | 2 (9/9) | ✓ | ≥ 8 | 1 |

**Sharpness** (anomalous rows).
- $v(Q)=0$ at 9 of the 12 anomalous cases, so (4) is attained.
- A unit $\Delta$ changes $R$ at exactly $q^{-1}$ there: the rows with a unit $\Delta$ at 433a1/5 and at $q$ = 17, 71, 223, 541, 859, 887, 971 and 1993: 9 cases, all with $v(Q)=0$. At the three $v(Q)=1$ cases the change is $q^0$. So the $q^{-2}$ digit is $E_2$-free, but the $q^{-1}$ digit genuinely depends on $E_2\bmod q$.
- The 9 non-anomalous controls have $v(Q)=2$ exactly, the value (4) gives for $\varepsilon=0$.

**Consistency with other data.**
- **Census counts (as reported, not reproduced).** The 10⁵ census reported in the task found 70 anomalous primes on the five curves: 68 with $v=-2$, and 2 with $v=-1$, at $(446\mathrm d1,5)$ and $(563\mathrm a1,5)$. This agrees with Corollary (a).
- **Paper §6** (`paper/sha389_p16231.tex`, before Prop. `census389`). For 389a1 the paper says the scaled determinant $q^4R_\gamma\bmod q^3$ is affine in the next unknown digit of the unit root, and that its values at digits 0 and 1 agree, with valuation two, in all 26 anomalous cases. This is the special case $\Delta\in\{0,q\}$ of (1) and (4). The lemma removes the need for that two-lift check.
