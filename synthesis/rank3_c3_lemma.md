# RC-4: the rank-3 depth-2 lemma for $c_3$, and the hypotheses at (5077a1, 661)

*Claude, 2026-12-11. Follows RC-3 ([rank-3 census](rank3_5077a1.md)), which found $v_{661}(R_\gamma)=1$ on 5077a1. References are to `paper/sha389_p16231.tex`:*
- *"Lemma 3.1" = `lem:parent`;*
- *"Proposition 2.1" = `prop:bound`;*
- *"Lemma 2.2" = `lem:image`;*
- *the task's "§3.5 raw-moment check" is the paper's §3.4, "Result and checks".*

*SW = Stein–Wuthrich, *Math. Comp.* 82 (2013), read at source for this task in the authors' copy at wstein.org/papers/shark/shark.pdf (not the *Math. Comp.* final version). Receipts: [`verified_data/rank3_c3_lemma/`](../verified_data/rank3_c3_lemma/README.md).*

## Summary

- **Read this first: the target is already a published theorem.** SW Theorem 1.1 states that $\Sha(E/\mathbf Q)[p]=0$ for every pair $(E,p)$ with:
  - $E$ non-CM, of rank $\ge2$ and conductor $\le30{,}000$;
  - $p\ge5$ good ordinary, with $p<1000$;
  - $\bar\rho_{E,p}$ surjective.

  (5077a1, 661) meets every condition:
  - conductor 5077, rank 3, non-CM;
  - optimal, since it is alone in its isogeny class;
  - $a_{661}=10$;
  - surjective by Lemma 2.2 (§4).

  So $\Sha(5077\mathrm{a1}/\mathbf Q)[661^\infty]=0$ already follows from SW Thm 1.1, since a $p$-group with trivial $p$-torsion is trivial. That theorem is computer-assisted; SW §12.4 describes the computation.
  - **What the engine run is now.** An *independent reproduction* of SW at this pair, not a new result.
  - **No new exceptional pairs above SW's range.** RC-3 found no other exceptional prime for 5077a1 up to $10^5$, so there are none above 1000.
  - **Outside SW Thm 1.1's range** for 5077a1 is the depth-1 range $p>1000$ (§5). No literature search was done for later work covering it.
- **Lemma 3.1 extends unchanged to $c_3$.**
  - The depth-2 reduction holds for any polynomial weight $F$ whose Taylor coefficients $F^{(k)}/k!$ are $p$-integral.
  - For $F_3=\binom y3$ only the two weights change: $F(y)\to F_3(y)$ and $(y-\tfrac12)\to F_3'(y)=(3y^2-6y+2)/6$.
  - The parent sums $S_b$, the Hecke rows and the $\pm b$ pairing are those of the rank-2 engine.
- **Raw-moment check:** $c_3\equiv(M_3-3M_2+2M_1)/12\pmod{p^2}$ with $M_k=\int\ell^k\,d\mu'$, $\mu'=2\mu$.
- **Audit on 5077a1 at $p=7,11,13$.** Brute force, the depth-2 lemma and raw moments agree on $c_3\bmod p^2$: 30, 32, 47. PARI `mspadicseries` agrees at 7 and 11.
  - The lemma also matches the depth-3 integral **parent by parent** (42/42, 110/110, 156/156).
  - It is invariant under $b\to-b$ and $b\to b+p^2$ parent by parent.
  - A negative control fails as it should: the same sum with the rank-2 weight $y-\tfrac12$ gives a different total.
  - $c_0=c_1=c_2=0$ is observed at all three primes, and $c_3\equiv(1-\alpha^{-1})^2R_\gamma\pmod{p^2}$ holds exactly.
- **Proposition 2.1 at 661 with $r=3$.** I checked SW Thm 6.1, Prop 7.2 and Thm 7.3 at source: none has a rank restriction. Lemma 2.2 holds with $\ell=5077$, $\ell'=11$.
  - If $\#\Sha[661]=1$, the $p$-adic BSD formula predicts $c_3\equiv(1-\alpha^{-1})^2R_\gamma\equiv138\cdot661\pmod{661^2}$.
  - SW Thm 1.1 asserts $\Sha[661]=0$. The computation behind it (SW §12.4) checked that the $p$-adic BSD order is $1+O(p)$, which amounts to $v(c_3)=1$ here.
- **Not done here.** $c_3\bmod661^2$ itself was not computed.

## 1. The depth-2 lemma for $c_3$

**Conventions** (paper §3.1). $s(x)$ is the plus modular symbol of $\infty\to x$ divided by $\Omega_0$, and
$$\mu(b+p^k\mathbf Z_p)=\tfrac12\bigl(\alpha^{-k}s(b/p^k)-\alpha^{-k-1}s(b/p^{k-1})\bigr),\qquad \ell(x)=\frac{\log_p(x/\omega(x))}{\log_p(1+p)},\qquad c_j=\int_{\mathbf Z_p^\times}\binom{\ell(x)}{j}\,d\mu(x).$$
For $p\ge5$ the integrand $\binom{\ell}{j}$ ($j\le3$) is constant mod $p^2$ on discs of depth 3, so $c_3\bmod p^2$ is a finite Riemann sum over $(\mathbf Z/p^3)^\times$.

**Lemma (rank-3 Lemma 3.1).** Let $p\ge5$, $b\in\mathbf Z$, $p\nmid b$, $y=\ell(b)$, and $S_b=\sum_{t=0}^{p-1}t\,s\bigl((b/p^2+t)/p\bigr)$. Put
$$F_3(y)=\binom y3=\frac{y(y-1)(y-2)}6,\qquad F_3'(y)=\frac{3y^2-6y+2}6 .$$
Then
$$\int_{b+p^2\mathbf Z_p}F_3\bigl(\ell(x)\bigr)\,d\mu(x)\equiv F_3(y)\,\mu(b+p^2\mathbf Z_p)+\frac{p\,\alpha^{-3}}{2b}\,F_3'(y)\,S_b\pmod{p^2}.$$
Since the second term carries a factor $p$, only $\alpha^{-3}\equiv a_p^{-3}$, $F_3'(y)\bmod p$ and $S_b\bmod p$ enter it.

**Proof.** Write $x=b+p^2t+p^3z$.
1. **The argument of $F_3$.** We have $\ell(x)\equiv\ell(b+p^2t)\pmod{p^2}$. Also $\omega(b+p^2t)=\omega(b)$, and $\log_p(1+p^2t/b)\equiv p^2t/b\pmod{p^4}$ for $p\ge3$. Since $\log_p(1+p)=p(1-p/2+\cdots)$, this gives
   $$\ell(b+p^2t)\equiv y+\delta_t\pmod{p^2},\qquad \delta_t=pt/b\in p\mathbf Z_p .$$
2. **Taylor expansion.** $y\in\mathbf Z_p$, and $F_3$ is a cubic with
   $$F_3(y+\delta)=F_3(y)+\delta F_3'(y)+\delta^2\frac{F_3''(y)}2+\delta^3\frac{F_3'''}6,\qquad \frac{F_3''}2=\frac{y-1}2,\quad\frac{F_3'''}6=\frac16 .$$
   These are $p$-integral for $p\ge5$, so the $\delta^2$ and $\delta^3$ terms lie in $p^2\mathbf Z_p$. Hence $F_3(\ell(x))\equiv F_3(y)+(pt/b)F_3'(y)\pmod{p^2}$ on $b+p^2t+p^3\mathbf Z_p$.
3. **Summing over $t$.** By additivity of the $\mathbf Z_p$-valued measure, the integral is $F_3(y)\mu(b+p^2\mathbf Z_p)+\frac pbF_3'(y)\sum_t t\,\mu(b+p^2t+p^3\mathbf Z_p)$. In $\mu(b+p^2t+p^3\mathbf Z_p)$:
   - The second term is $-\alpha^{-4}s((b+p^2t)/p^2)/2=-\alpha^{-4}s(b/p^2)/2$, since $s$ has period 1. It does not depend on $t$, and $\sum_tt=p(p-1)/2\equiv0\pmod p$, so it contributes $0\bmod p^2$.
   - The first term is $\alpha^{-3}s((b+p^2t)/p^3)/2=\alpha^{-3}s((b/p^2+t)/p)/2$, which gives $\frac{p\alpha^{-3}}{2b}F_3'(y)S_b$. $\square$

**Remark (general weight).** The proof uses only steps 1–3. So it holds for any polynomial $F$ whose Taylor coefficients $F^{(k)}(y)/k!$, $k\ge2$, are $p$-integral at $y\in\mathbf Z_p$. That includes every $\binom yj$ with $j<p$.
- For $F=\binom y2$, $F'(y)=y-\tfrac12$, which recovers the paper's Lemma 3.1.
- **For the engine:** $S_b$ and the Hecke-row evaluation of §3.3 are unchanged. Only the constant weight $F(y)$ and the linear weight $F'(y)$ change. $y=\ell(b)$ is needed mod $p^2$ for $F_3(y)$, and mod $p$ for $F_3'(y)$.

**Pairing $b\leftrightarrow-b$.** The two parents give equal contributions, for any weight $F$:
- $\ell(-b)=\ell(b)$, because $\omega(-b)=-\omega(b)$.
- $\mu(-b+p^2\mathbf Z_p)=\mu(b+p^2\mathbf Z_p)$, because the plus symbol is even: $s(-x)=s(x)$.
- $S_{-b}\equiv-S_b\pmod p$. Substitute $t\mapsto p-t$ and use $s(-x)=s(x)$ and $s(x+1)=s(x)$. The $t=0$ term has weight 0, and the weight $p-t\equiv-t$.
- So the linear term $\frac{p\alpha^{-3}}{2(-b)}F'(y)S_{-b}=\frac{p\alpha^{-3}}{2b}F'(y)S_b$: the two sign changes cancel. Parity of $F$ plays no role, so $F_3$ pairs exactly like $F_2$.
- The engine can sum over the $p(p-1)/2$ pairs and double. For $p=661$ that is 218,130 pairs.
- [VERIFIED NUMERICALLY] The paired check holds per parent at $p=7,11,13$: term$(b)$ = term$(p^2-b)$ for every $b$.

**Representative of $b$.** $y=\ell(b)$, the $\tfrac1{2b}$ factor and $S_b$ must all use the *same integer* $b$.
- Replacing $b$ by $b+p^2$ shifts $y$ by $p/b$, so the constant term changes by about $\frac pbF_3'(y)\mu(b+p^2\mathbf Z_p)$.
- It also changes $S_b$ by a sum of $s$-values that the Hecke relation evaluates.
- The two changes cancel mod $p^2$, via $\alpha\equiv a_p\pmod p$ and the Hecke relation, as the depth-3 identity requires.
- [VERIFIED NUMERICALLY] RHS$(b)$ = RHS$(b+p^2)$ holds per parent at $p=7,11,13$. The engine gets this as a free self-test.

## 2. The raw-moment formula (independent check, paper §3.4)

With $\mu'=2\mu$ (the component-period measure) and $M_k=\int_{\mathbf Z_p^\times}\ell(x)^k\,d\mu'(x)\pmod{p^2}$, each computed as a depth-3 Riemann sum:
$$c_0=\tfrac12M_0,\quad c_1=\tfrac12M_1,\quad c_2=\tfrac14(M_2-M_1),\quad \boxed{\,c_3\equiv\tfrac1{12}\bigl(M_3-3M_2+2M_1\bigr)\pmod{p^2}\,}$$
This follows from $\binom y3=(y^3-3y^2+2y)/6$, and 12 is a unit for $p\ge5$.
- **Expected vanishing.** Once Kato's divisibility and SW Thm 6.1 give $T^3\mid L_p$, i.e. $\ord_TL_p\ge\ord_Tf_E\ge r=3$, we must have $c_0=c_1=c_2=0$. So a correct integrator outputs $M_0\equiv M_1\equiv M_2\equiv0$, and then $c_3\equiv M_3/12$.
- At $p=7,11,13$ this vanishing is an *observation* (§3), not an input.
- The formula agrees with the depth-2 lemma only as a sum over all parents, not parent by parent.

## 3. Numerical audit at $p=7,11,13$ ([`audit_c3.log`](../verified_data/rank3_c3_lemma/audit_c3.log))

**Normalization of $s$.** $s$ is PARI's `msfromell(E,1)` plus symbol, evaluated with `mseval` on the path $\infty\to x$. It is pinned to $x^+/\Omega_0$ independently of PARI's $p$-adic code by the Birch twist formula $\sum_{a\bmod D}\chi_D(a)\,s(a/D)=\sqrt D\,L(E_D,1)/\Omega_0$. The ratio is $1.000\ldots$ (30+ digits) for $D=5$ and $D=8$.
- $\Delta=5077>0$, so $\Omega_E=2\Omega_0$.
- $s$ takes integer values on all 845 Manin generators, with content 1, and the Manin constant is 1 ([`integrality.log`](../verified_data/rank3_c3_lemma/integrality.log)). So $\mu$ is $\mathbf Z_p$-valued, and $L_p\in\Lambda=\mathbf Z_p[[T]]$.

| $p$ | $a_p$ | (A) brute force, depth 3 | (B) depth-2 lemma | constant / linear part of (B) | (C) raw moments $(M_1,M_2,M_3)$ | (D) `mspadicseries`/2 | $c_0,c_1,c_2$ | $(1-\alpha^{-1})^2R_\gamma$ |
|---|---|---|---|---|---|---|---|---|
| 7 | −4 | 30 | 30 | 30 / 0 | (0, 0, 17) → 30 | 30 | 0, 0, 0 | 30 |
| 11 | −6 | 32 | 32 | 32 / 0 | (0, 0, 21) → 32 | 32 | 0, 0, 0 | 32 |
| 13 | −4 | 47 | 47 | 60 / 156 = 12p | (0, 0, 57) → 47 | not attempted | 0, 0, 0 | 47 |

All values are mod $p^2$.

**Checks that make the audit sensitive to $F_3'$**, the only ingredient new relative to rank 2:
- **Per parent:** the lemma's RHS equals the depth-3 integral over $b+p^2\mathbf Z_p$ for every unit $b\bmod p^2$ (42/42, 110/110, 156/156). The linear term is nonzero mod $p^2$ at 39, 86 and 122 of those parents.
- **Totals:** at 7 and 11 the linear part happens to sum to $0\bmod p^2$. At 13 it is $12p\ne0$, and the total still matches A, C and BSD.
- **Negative control:** replacing $F_3'$ by the rank-2 weight $y-\tfrac12$ gives 37, 120, 164 instead of 30, 32, 47.

**On (D).** It uses PARI's overconvergent modular symbols, with moment precision 4 at $p=7$ and 3 at $p=11$. That needed about 8 GB of PARI stack at $p=11$, so it was not attempted at 13. Its factor 2 relative to the paper's $c_j$ is the one recorded in `verified_data/prime16231/external_checks.gp` for 389a1; for 5077a1 it is confirmed by A = D, with A pinned by the twist check.

**BSD column.** $\#\Sha_{\rm an}=1.000\ldots$ ([`hyp661.log`](../verified_data/rank3_c3_lemma/hyp661.log)), torsion and Tamagawa product are 1, and $v(R_\gamma)=0$ at 7, 11, 13. The equality is exact mod $p^2$.

## 4. Proposition 2.1 at $(5077\mathrm{a1},\ p=661)$ ([`hyp661.log`](../verified_data/rank3_c3_lemma/hyp661.log))

| hypothesis or quantity | value | status |
|---|---|---|
| good ordinary at $p$ | $a_{661}=10$, $\#E(\mathbf F_{661})=652$, not anomalous | ✓ |
| Lemma 2.2: multiplicative $\ell$ with $p\nmid\ord_\ell\Delta$ | $\ell=5077$, type $I_1$, $\ord_{5077}\Delta=1$ | ✓ (transvection in inertia) |
| Lemma 2.2: good $\ell'$ with $a_{\ell'}^2-4\ell'$ a nonzero nonsquare mod $p$ | $\ell'=11$: $a_{11}=-6$, $36-44=-8$ ($661\equiv5\bmod8$: 2 is a nonsquare, $-1$ a square); also $\ell'=17,31$ | ✓ ⇒ $\bar\rho_{E,661}$ surjective |
| isogeny class | a single curve (`ellisomat`), so 5077a1 is optimal | ✓ |
| unit root | $\alpha\equiv43\,636\pmod{p^2}$ | — |
| Euler factor $\epsilon_p=(1-\alpha^{-1})^2$ | $\equiv211\,382\pmod{p^2}$, a unit | ✓ |
| regulator (PARI `ellpadicregulator`$/\log_p(1+p)^3$) | $R_\gamma\equiv660\,p+361\,p^2\pmod{p^3}$, $v=1$ | matches RC-3's digit 660 |
| Tamagawa, torsion | $c_{5077}=1$, $E(\mathbf Q)_{\rm tors}=0$ | units |
| integrality | $s\in\mathbf Z$ on all generators, Manin constant 1 | ✓ $L_p\in\Lambda$ |
| basis $p$-saturated | `ellsaturation` below 1000 (RC-3); also $v(R_\gamma)=1<2$ | ✓ |

**Prediction and bound.** If $\#\Sha[661]=1$:
$$c_3\equiv(1-\alpha^{-1})^2R_\gamma\cdot\frac{\#\Sha\prod c_\ell}{\#E_{\rm tors}^2}\equiv(1-\alpha^{-1})^2R_\gamma\equiv91\,218=138\cdot661\pmod{661^2}.$$
In general, Prop. 2.1 gives $v_{661}(\#\Sha[661^\infty])\le v_{661}(c_3)-1$.

**Does Prop. 2.1 apply in rank 3? Checked at source (SW).**
- **SW Thm 6.1** (Schneider, Perrin-Riou, Jones). Hypotheses: good ordinary or multiplicative reduction at $p$; $r=\operatorname{rank}E(\mathbf Q)$ arbitrary.
  - It states $\ord_Tf_E\ge r$, with equality iff the $p$-adic height is nondegenerate and $\Sha(p)$ is finite.
  - In that case the leading term has the valuation of $\epsilon_p\,c\,\#\Sha(p)\,\mathrm{Reg}_\gamma/\#E(\mathbf Q)(p)^2$.
  - **No rank restriction.**
  - **Anomalous primes:** there is no separate correction. $\epsilon_p=(1-\alpha^{-1})^2$ (SW (3.2)) already has $\ord_p\epsilon_p=2\ord_p\#\tilde E(\mathbf F_p)$. At 661 it is a unit.
- **SW Prop 7.2.** For $p\ge5$, $\bar\rho_p$ is surjective iff $\rho_p$ is.
- **SW Thm 7.3** (Kato; [Kat04, Thm 17.4] for good ordinary). Hypotheses: semistable at $p$, and $\rho_p$ surjective. Conclusion: $L_p=f_E\cdot d$ with $d\in\Lambda$. **No rank, Manin-constant or $p\ge5$ condition** beyond Prop 7.2's $p\ge5$.
  - $L_p$ is normalized by $\Omega_E$ via the interpolation property, matching our $\tfrac12$ (since $\Omega_E=2\Omega_0$).
- **The rank-3 argument.** Three independent points give $r\ge3$. If $c_3\ne0$, then $3\le r\le\ord_Tf_E\le\ord_TL_p=3$. Thm 6.1 then gives height nondegeneracy, finiteness of $\Sha(661)$ and the leading-term formula. Comparing with $c_3=d(0)\cdot(\text{leading term of }f_E)$ and $d(0)\in\mathbf Z_p$ gives Prop. 2.1. So the proof is rank-independent, and needs no Mordell–Weil rank as input.
- **Cited, not re-read in this task:** Kato [Kat04] itself, Schneider, Perrin-Riou, Jones, and SW's references for Prop 7.2. Serre's transvection-plus-irreducible criterion behind Lemma 2.2 is as used in the paper.

## 5. Engine notes, and where the new ground is

**661 as an independent reproduction of SW Thm 1.1.**
- **Parents:** $p^2-p=436\,260$ units mod $p^2$, i.e. 218,130 pairs $\pm b$.
- **Per parent:** $y=\ell(b)\bmod p^2$, $\mu(b+p^2\mathbf Z_p)\bmod p^2$, and $S_b\bmod p$ via Hecke rows.
- **Weights:** $F_3(y)$ and $\frac{p\,a_p^{-3}}{2b}F_3'(y)$.
- **Self-tests to emit:**
  - $M_1\equiv M_2\equiv0$;
  - $c_3$ by both the lemma and $M_3/12$;
  - invariance under $b\to b+p^2$ on a sample of parents.
- **Expected:** $138\cdot661$.

**Beyond SW Thm 1.1's range** (no literature search done for later work). For 5077a1, every exceptional prime $\le10^5$ lies inside SW's range. Above 1000 the remaining work is non-exceptional:
- $R_\gamma$ is a unit (RC-3) at every non-anomalous good ordinary $p\in(1000,10^5]$.
- So $\Sha[p^\infty]=0$ needs only $c_3\not\equiv0\pmod p$: the *depth-1* analogue of the lemma (the paper's mod-$p$ sweep), plus Lemma 2.2 at each $p$.
- RC-3's anomalous primes above 1000 also need only $c_3\bmod p$. There $v(\epsilon_p)=2$ and $v(R_\gamma)=-2$ (RC-3), so Prop. 2.1 gives $v(\#\Sha[p^\infty])\le v(c_3)$.

## 6. Exploration ([`probe_linear_functional.log`](../verified_data/rank3_c3_lemma/probe_linear_functional.log))

*Question:* is the vanishing of the $c_3$ linear-term total at $p=7,11$ structural?

*Probe:* compute $\Lambda(g)=\sum_b\frac{p\alpha^{-3}}{2b}g(\ell(b))S_b\bmod p^2$ for $g=1,y,y^2$ and $g=F_j'$ ($j\le4$), on 5077a1 and 389a1 at $p=7,11,13$.
- $\Lambda(F_3')\equiv0$ at 7 and 11 for 5077a1, but $156=12\cdot13\ne0$ at 13.
- No $\Lambda(F_j')$ vanishes uniformly.

**[FALSIFIED]** "The linear term of the rank-$r$ lemma sums to zero." The vanishing at 7 and 11 is coincidental. This is why $p=13$ was added to the audit.
