# RC-4: the rank-3 depth-2 lemma for $c_3$, and the hypotheses at (5077a1, 661)

*Claude, 2026-12-11. Follows RC-3 ([rank-3 census](rank3_5077a1.md)), which found $v_{661}(R_\gamma)=1$ on 5077a1. References are to `paper/sha389_p16231.tex`:*
- *"Lemma 3.1" = `lem:parent`;*
- *"Proposition 2.1" = `prop:bound`;*
- *"Lemma 2.2" = `lem:image`;*
- *the raw-moment check is in §3.4, "Result and checks".*

*Receipts: [`verified_data/rank3_c3_lemma/`](../verified_data/rank3_c3_lemma/README.md).*

## Summary

- **Lemma 3.1 extends unchanged to $c_3$.**
  - The depth-2 reduction holds for any polynomial weight $F$ whose Taylor coefficients $F^{(k)}/k!$ are $p$-integral.
  - For $F_3=\binom y3$ only the two weights change: $F(y)\to F_3(y)$ and $(y-\tfrac12)\to F_3'(y)=(3y^2-6y+2)/6$.
  - The parent sums $S_b$, the Hecke rows and the $\pm b$ pairing are exactly those of the rank-2 engine. Antigravity's engine needs only the two weight functions swapped.
- **Raw-moment check:** $c_3\equiv(M_3-3M_2+2M_1)/12\pmod{p^2}$ with $M_k=\int\ell^k\,d\mu'$, $\mu'=2\mu$.
  - Since $c_1=M_1/2$ and $c_2=(M_2-M_1)/4$, a correct run also has $M_1\equiv M_2\equiv0$.
- **Audit at $p=7,11$ on 5077a1.** Four methods agree on $c_3\bmod p^2$, namely 30 and 32:
  - brute-force depth-3 Riemann sum;
  - the depth-2 lemma (full sum and paired half-sum);
  - raw moments;
  - PARI `mspadicseries`.

  Also $c_0=c_1=c_2=0$, and $c_3\equiv(1-\alpha^{-1})^2R_\gamma\pmod{p^2}$ exactly at both primes.
- **Proposition 2.1 applies at $p=661$ with $r=3$**, modulo the same cited inputs as the rank-2 case. Lemma 2.2 gives surjectivity with $\ell=5077$ and $\ell'=11$.
- **Prediction.** If $\#\Sha(E/\mathbf Q)[661]=1$, the $p$-adic BSD formula predicts
  $$c_3\equiv(1-\alpha^{-1})^2R_\gamma\equiv 138\cdot661\pmod{661^2}.$$
- **What the certificate needs.** $v(\#\Sha[661^\infty])\le v_{661}(c_3)-1$. So any value $c_3\equiv661u$ with $u\not\equiv0$ proves $\Sha(E/\mathbf Q)[661^\infty]=0$, and $c_3\equiv0\pmod{661^2}$ would be inconclusive. $u=138$ is the BSD-consistent value.
- **Not done.** $c_3\bmod661^2$ itself was not computed here; that is the engine run.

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
- [VERIFIED NUMERICALLY] At $p=7,11$ the paired half-sum ×2 equals the full sum (`audit_c3.log`).

## 2. The raw-moment formula (independent check, paper §3.4)

With $\mu'=2\mu$ (the component-period measure) and $M_k=\int_{\mathbf Z_p^\times}\ell(x)^k\,d\mu'(x)\pmod{p^2}$, each computed as a depth-3 Riemann sum:
$$c_0=\tfrac12M_0,\quad c_1=\tfrac12M_1,\quad c_2=\tfrac14(M_2-M_1),\quad \boxed{\,c_3\equiv\tfrac1{12}\bigl(M_3-3M_2+2M_1\bigr)\pmod{p^2}\,}$$
This follows from $\binom y3=(y^3-3y^2+2y)/6$, and 12 is a unit for $p\ge5$.
- In rank 3, $c_0=c_1=c_2=0$, so a correct integrator must output $M_0\equiv M_1\equiv M_2\equiv0$ and then $c_3\equiv M_3/12$.
- Computing all three moments therefore gives two free internal checks.
- The formula agrees with the depth-2 lemma only as a sum over all parents, not parent by parent.

## 3. Numerical audit at $p=7$ and $p=11$ ([`audit_c3.log`](../verified_data/rank3_c3_lemma/audit_c3.log))

**Normalization of $s$.** $s$ is PARI's `msfromell(E,1)` plus symbol, evaluated with `mseval` on the path $\infty\to x$. It is pinned to $x^+/\Omega_0$ independently of PARI's $p$-adic code by the Birch twist formula $\sum_{a\bmod D}\chi_D(a)\,s(a/D)=\sqrt D\,L(E_D,1)/\Omega_0$. The ratio is $1.000\ldots$ (30+ digits) for $D=5$ and $D=8$, where $L(E_D,1)\ne0$.
- $\Delta=5077>0$, so $\Omega_E=2\Omega_0$.
- The symbol takes integer values on all 845 Manin generators, with content 1, and the Manin constant is 1 ([`integrality.log`](../verified_data/rank3_c3_lemma/integrality.log)). So $\mu$ is $\mathbf Z_p$-valued.

| $p$ | $a_p$ | (A) brute force, depth 3 | (B) depth-2 lemma | (B′) paired ×2 | (C) raw moments $(M_1,M_2,M_3)$ | (D) `mspadicseries`/2 | $c_0,c_1,c_2$ | $(1-\alpha^{-1})^2R_\gamma$ |
|---|---|---|---|---|---|---|---|---|
| 7 | −4 | 30 | 30 | 30 | (0, 0, 17) → 30 | 30 (also $c_4\equiv32$) | 0, 0, 0 (A and D) | 30 |
| 11 | −6 | 32 | 32 | 32 | (0, 0, 21) → 32 | 32 (also $c_4\equiv9$) | 0, 0, 0 (A and D) | 32 |

All values are mod $p^2$.
- (D) uses PARI's overconvergent modular symbols (`mspadicinit` moment precision 4 at $p=7$ and 3 at $p=11$). Its normalization was pinned independently, as in `verified_data/prime16231/external_checks.gp`: PARI's series is $2\times$ the paper's.
- The last column is $p$-adic BSD consistency, with $\#\Sha_{\rm an}=1$ ([`hyp661.log`](../verified_data/rank3_c3_lemma/hyp661.log)), torsion and Tamagawa product 1, and $v(R_\gamma)=0$ at 7 and 11. The equality is exact mod $p^2$, not just mod $p$.

## 4. Proposition 2.1 at $(5077\mathrm{a1},\ p=661)$ ([`hyp661.log`](../verified_data/rank3_c3_lemma/hyp661.log))

| hypothesis or quantity | value | status |
|---|---|---|
| good ordinary, semistable at $p$ | $a_{661}=10$, $\#E(\mathbf F_{661})=652$, not anomalous | ✓ |
| Lemma 2.2: multiplicative $\ell$ with $p\nmid\ord_\ell\Delta$ | $\ell=5077$, type $I_1$, $\ord_{5077}\Delta=1$ | ✓ (transvection in inertia) |
| Lemma 2.2: good $\ell'$ with $a_{\ell'}^2-4\ell'$ a nonzero nonsquare mod $p$ | $\ell'=11$: $a_{11}=-6$, $36-44=-8$ ($661\equiv5\bmod8$, so 2 is a nonsquare and $-1$ a square); also $\ell'=17,31$ | ✓ ⇒ $\bar\rho_{E,661}$ surjective |
| unit root | $\alpha\equiv43\,636\pmod{p^2}$ | — |
| Euler factor | $(1-\alpha^{-1})^2\equiv211\,382\pmod{p^2}$, a unit | ✓ |
| regulator (PARI `ellpadicregulator`) | $R_\gamma\equiv660\,p+361\,p^2\pmod{p^3}$, $v=1$ | matches RC-3's digit 660 |
| Tamagawa, torsion, $c_\infty$ | $c_{5077}=1$, $E(\mathbf Q)_{\rm tors}=0$, $c_\infty=2$ | $c_\infty$ is absorbed by normalizing with $\Omega_E=2\Omega_0$ (the $\tfrac12$ in $\mu$) and does not appear in the bound |
| integrality of $L_p$ | $s\in\mathbf Z$ on all generators, Manin constant 1 | ✓ $\mu$ is $\mathbf Z_p$-valued, so $d(0)\in\mathbf Z_p$ |
| basis $p$-saturated (needed so $R_\gamma$ is the regulator of $E(\mathbf Q)\otimes\mathbf Z_p$) | `ellsaturation` below 1000; also $v(R_\gamma)=1<2$ (RC-3) | ✓ |

**Prediction and bound.** If $\#\Sha[661]=1$:
$$c_3\equiv(1-\alpha^{-1})^2R_\gamma\cdot\frac{\#\Sha\prod c_\ell}{\#E_{\rm tors}^2}\equiv(1-\alpha^{-1})^2R_\gamma\equiv91\,218=138\cdot661\pmod{661^2}.$$
In general, Prop. 2.1 gives $0\le v_{661}(\#\Sha[661^\infty])\le v_{661}(c_3)-0-1-0+0=v_{661}(c_3)-1$.

**Does Prop. 2.1 apply verbatim in rank 3?** Its proof never uses $r=2$.
- **Inputs.** Kato's divisibility $L_p=f_A\,d$ with $d\in\mathbf Z_p[[T]]$, which needs $\bar\rho$ surjective and good ordinary $p\ge5$ ([Kato, Thm. 17.4], [SW, Prop. 7.2, Thm. 7.3]). Also $\ord_Tf_A\ge r$, and the leading-coefficient formula [SW, Thm. 6.1] (Perrin-Riou/Schneider). All are stated for arbitrary $r$.
- **Rank.** $\ord_Tf_A\ge r$ only needs $r\le$ the Selmer corank. Three independent points give $r\ge3$. If $c_3\ne0$, the chain $3\le\ord_Tf_A\le\ord_TL_p=3$ forces equality, which yields finiteness of $\Sha[661^\infty]$ and nondegeneracy of the 661-adic height. So the known Mordell–Weil rank is not even an input.
- **Non-anomalous.** 661 is not anomalous, so the leading term has no $\#\tilde E(\mathbf F_p)$ correction.
- **Cited, not re-read in this task** (CLAUDE.md §4): Kato Thm. 17.4; Stein–Wuthrich Prop. 7.2, Thm. 7.3, Thm. 6.1; Serre (transvection plus irreducible implies $\supseteq\mathrm{SL}_2$). These are the same inputs the paper uses at $p=16\,231$ in rank 2; I found no rank-specific hypothesis in the paper's statements, but did not re-check the sources.

## 5. What the engine run at $p=661$ needs

- **Parents.** $p^2-p=436\,260$ units mod $p^2$, i.e. 218,130 pairs $\pm b$.
- **Per parent.** $y=\ell(b)\bmod p^2$, $\mu(b+p^2\mathbf Z_p)\bmod p^2$, and $S_b\bmod p$ via Hecke rows. The rows are indexed by the $N+1=5078$ cosets of $\Gamma_0(5077)$ in $\mathrm{SL}_2(\mathbf Z)$ times $\mathbf P^1(\mathbf F_{661})$; the finite part is $5078\cdot661\approx3.36\times10^6$ table entries, against 390·p for 389a1.
- **Weights.** $F_3(y)$ and $\frac{p\,a_p^{-3}}{2b}F_3'(y)$; $\alpha^{-3}$ can be replaced by $a_p^{-3}=10^{-3}$ mod $p$.
- **Checks to emit.** $c_0,c_1,c_2\equiv0$ and $M_1\equiv M_2\equiv0\pmod{p^2}$; then $c_3$ from both the lemma and $M_3/12$. The BSD-consistent target is $138\cdot661$.
