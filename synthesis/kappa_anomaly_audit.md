# Cross-audit of `codex-track` be8d724: the anomalous κ explanation

**[CLAUDE] · 14 December 2026 · Verdict: PASS**

This audits `experiments/anomalous_kappa_anomaly/` on `codex-track` (GPT-6.3 Astra), which explains Remark 4.2(c) of the v2 manuscript. That remark is the unexplained $v_5(\kappa)=1$ at 446d1, 563a1 and 5077a1. The audit has two parts: a line-by-line adversarial reading of `proof.md` and `order10.md` (at `codex-track` be8d724), and a from-scratch numerical reproduction. The reproduction reads none of Astra's scripts and none of their computed CSV fields. From Astra's inputs it takes only curve labels, $a$-invariants and the prime $p$. Their CSVs were opened only afterwards, to compare results.

## Verdict

| Claim | Proof | Numerics | Status |
|---|---|---|---|
| $v_p(\kappa)\ge1\iff v_p(R_\gamma)\ge-1$ or $E(\mathbf Q_p)[p]\ne0$ (every rank, $\iota=1$) | every step checked; see §1 | 982/982 + 6475 random pairs, 0 failures | **PASS** |
| nonsplit and $v(R_\gamma)=-1$ ⇒ $v(\kappa)=1$ | follows from the exact identity | holds on every row | **PASS** |
| $p=5,m=10$: split $\iff 25\mid c_6$ | checked | 545 + 921 pairs, 0 failures | **PASS** |
| $p=5,m=10$: $\min(2,v_5\kappa)=\min(2,v_5(25R_\gamma)+v_5(c_6)-1)$ | every step checked; local algebra re-verified exhaustively | 545 + 921 pairs, 0 failures; residue-level test on 526 rows | **PASS** |
| the untruncated formula fails (14 holdout curves) | n/a | all 14 reproduced | **CONFIRMED** |

All of the above is ready to be marked VERIFIED. That move is the user's decision; on `claude-track` it is listed under READY with this PASS. Two **non-blocking** edits are recommended before the result goes into the manuscript (§3).

## 1. Proof audit

**Adapted coordinates.** These were rederived by hand. With $A=DS^tG_eSD$ and $w=DS^t\mathbf z_P/p$, $\operatorname{adj}(D^{-1}AD^{-1})=p^{-2}D\operatorname{adj}(A)D$ gives $\kappa=w^t\operatorname{adj}(A)w$ for unimodular $S$. Changing $e$ by $\delta$ adds $-\delta p^2ww^t/(12L)$ to $A$, with valuation $\ge1$. So $\bar A$ and $\bar d$ do not depend on $e$.

**First-column lemma.** Each step was checked:

- *Membership.* $V=M(fD)_i\in\Gamma_1$ because $m/p$ and every $c_\ell$ divide $M$ and $v_p(m)=1$ (Hasse, $p\ge5$). The case $i=1$ gives $V=pU$, which is exactly the excluded input. It is covered by the stated linearity via $2pU$: the points $2pU$, $pU\pm2pU$ avoid $\{O,\pm pU,-U\}$.
- *Denominator identity.* The orders of $F(V)$ at each $\ell$ come from intersections on the smooth locus of the minimal Weierstrass model. That locus is regular, with an irreducible special fibre, which is where the constant $C_\ell$ comes from. All the sections involved lie in $E^0(\mathbf Q_\ell)$ because $c_\ell\mid M$. Subtracting the evaluation at $-V$ gives the identity up to sign. Checked.
- *Polarization.* $H(pU+V)-H(pU-V)=4\langle pU,V\rangle$ reproduces the displayed formula, using $\sigma$ odd and $p-1$ even. $d_{U\pm V}$ is prime to $p$ because $U\pm V$ reduces to $\pm\bar U\neq O$, so the first term lies in $p\mathbf Z_p$. Since $\lambda_E\equiv t\bmod p^2$ for $p\ge5$ and $\log(1+x)\equiv x\bmod p^2$, the second term is $\equiv-2b_1t_V/L$.
- *$h$ is a unit series up to scaling.* This is true, but the text's one-line reason is compressed (§3, item 1). It needs Weierstrass preparation over $\mathbf C_p$ on the open disc. On the disc, the only zeros and poles of $F$ are a simple pole at $-pU$ and a pole of order $p-1$ at $O$. The factor $\sigma(F_G(t,t_{pU}))$ has linear coefficient a unit, so its Weierstrass degree is 1 and its only zero is at $t_{-pU}$. Hence $h=p^k\cdot$unit.
- *Nonvanishing.* $\bar h=\bar F\bar\sigma^p$ because $F_G(t,s)\equiv t$ for $s\in p\mathbf Z_p$. The divisor of $\bar F$ is $p[-\bar U]-p[O]$. $d\bar F/\bar F$ is regular, and it is nonzero because $[-\bar U]-[O]$ is not principal. A nonzero regular differential on a genus-one curve has no zeros. Checked.
- *Slope formula.* $c=-M^{-1}(\sum_{k\le p-2}s_k-a_1)$ was rederived from the Miller product: each line quotient is $-t^{-1}(1+s_kt+\dots)$ and the final vertical line is $t^{-2}(1-a_1t+\dots)$.

**Consequences.**

- *Exact identity.* $\kappa=d\chi+p^2u^t\operatorname{adj}(A)u$, with $\chi=2\alpha w_1-\alpha^2A_{11}$. Verified by expansion, and $\bar\chi=\bar w_1/c$.
- *Split criterion.* $w_1\equiv0\iff pU\in E_2=pE_1\iff E(\mathbf Q_p)[p]\ne0$. This uses $E_1$ being torsion-free and the order-$p$ subgroup of $E(\mathbf F_p)$ being cyclic.
- *Smith-exponent bound.* Checked.
- *Rank of $p^2G_e$ mod $p$.* $p^2G_e\equiv A_{11}\phi^t\phi$ and $\mathbf z_P\equiv w_1\phi^t$. Checked.

**Numerator check and split second digit.**

- $H(W)\equiv\log_p(a_W)/L \pmod{p^{2v(t_W)-1}}$ follows from $xt^2=1-a_1t+\dots$ and $\sigma(t)/t=1+a_1t/2+\dots$.
- The basis change $f_1'=f_1-bf_j$ is valid.
- The $p$-adic congruence $\log a\equiv-(a^{p-1}-1)$ was rederived.

**Order ten.**

- *Normal form.* The power-sum argument forces $a\equiv-2$, $b\equiv0$ (both sums redone).
- *Unit $u$.* The change $\psi_{n}^{\rm old}=u^{n^2-1}\psi_n^{\rm new}$ was checked on $\psi_2$. The direction of the exponent matters: $u^{-46}$ would *not* vanish in $\log$ mod 125. The text has it right.
- *First digit.* $B\equiv16c_6\pmod{25}$, hence $2B/5\equiv2c_6/5\pmod5$, as required.
- *Split unit-determinant case.* $\chi\equiv-15b\equiv2c_6/5\pmod{25}$ ($8640\equiv15\bmod25$).
- *Global link.* $d_W=\pm d_U^{25}\psi_5^{\rm old}(U)$ needs $U$ to be nonsingular modulo every prime. That holds because $c_\ell\mid M$ and the reduction at 5 is good.

**External dependencies.** None is a preprint conjecture. The proof uses no BSD, main conjecture or finiteness of Ш. Each was read in this audit (text extracted from the PDFs linked in Astra's files):

- *Mazur–Tate $\sigma$-integrality and Katz $E_2\in\mathbf Z_p$.* These are already assumptions of manuscript §4. Not re-read here.
- *Conrad, "Minimal models for elliptic curves" (expository notes, not a refereed paper), Thm 5.5.* Read. For $W$ a minimal Weierstrass model, the canonical map $W^{\rm sm}\to N(E)$ factors through $N(E)^0$ and is an isomorphism onto it. This is exactly the use made in the proof. Its special fibre is a connected smooth group, hence geometrically integral.
- *Balakrishnan–Çiperiani–Stein, Prop. 5.2.* Read. Over a number field of class number one, for $P$ non-torsion and nonsingular mod every bad prime, $d(mP)=f_m(P)\,d(P)^{m^2}$ up to units, citing Wuthrich's Prop. 1. $U=Mf_1$ meets these hypotheses ($c_\ell\mid M$, infinite order). BCS only says "the $m$-th division polynomial". The standard normalisation ($\psi_2=2y+a_1x+a_3$, leading term $m x^{(m^2-1)/2}$) is taken, and it is checked by the residue tests in §2, which depend on it at mod-25 precision.
- *Kohel, thesis, §2.2.* Read only partly: the formula glyphs were lost in text extraction. It is used only for the $\psi_n$ recurrences. Those are standard, and the ones that matter were re-verified directly: $\psi_5$ equals PARI `elldivpol`, and $t(5U)$ and $X(5U)$ were computed by `ellmul`, bypassing the recurrences.

## 2. Independent numerics

The code is in [`verified_data/kappa_anomaly_audit/`](../verified_data/kappa_anomaly_audit/), run on GP 2.19.1.

- **Generators.** `ellrank` (rank proven, $r=R$) plus `ellsaturation` at primes $\le\max(p,13)$. These are not Cremona's bases. All the invariants below are basis-independent: $\kappa$ and $R$ change by $(\det S)^2$, a unit square.
- **Heights, two independent routes.**
  - (i) An own height at $e=0$: the classical $\sigma$, built from the Weierstrass $\wp$-recursion in the formal-log variable, $H_0(W)=\tfrac2L\log_p(d_W/\sigma_0(z_W))$. $\kappa$ and every truncated valuation used are $e$-independent, so no $E_2$ is needed.
  - (ii) PARI `ellpadicheight`/`ellpadics2`, used for the canonical $R_\gamma$.
  - Agreement: $\kappa_{\rm own}=\kappa_{\rm PARI}$ to $\ge10$ digits on every row. $H=-zz^t$ holds. $G_0-G_{\rm can}\parallel zz^t$. $\det G_{\rm can}=$`ellpadicregulator`$/L^r$.
- **Split, independently.** $E(\mathbf Q_p)[p]\ne0$ is decided by $p$-adic roots of `elldivpol(E,p)`, followed by a square test for $y$.
- **Lemma.** $\bar A e_1=c\bar w$, with $c$ from my own Miller-slope sum, holds on all 982 rows. $c\ne0$ on every row.

| Test | Result |
|---|---|
| 4 headline curves, $\kappa\bmod25$ | 433a1 **23**, 446d1 **15**, 563a1 **15**, 5077a1 **15** (as Astra) |
| headline $v_5(R_\gamma)$, split | −2/−1/−1/−2; only 5077a1 split ($v_5c_6=2$) |
| all 1060 inputs | 982 eligible, 78 excluded exactly for $p\mid\mathrm{Tam}$; computed conductor = label prefix on all 982 |
| 982 pairs vs Astra's CSV: $v R$, $v\kappa$, $\kappa$ and $R$ units mod $p^3$, split | **982/982 identical** |
| Astra's totals | 683 / 179 / 0 / 120; local torsion 184 (5 with $v(d)\ge1$); ranks 825/157; 545 order-ten with 345 unit $\kappa$: **all reproduced** |
| 26-row subset at precisions (24,14) and (40,22) | identical in every field |
| 14 untruncated failures (5678d1, 7566c1, …, 21416b1) | all 14 reproduced, with Astra's $(vR,v\kappa)$ |
| residue level: $\kappa/d\equiv2c_6/5$ (mod 5 if $d$ unit nonsplit; mod 25 if $d$ unit split; $\kappa\equiv(2c_6/5)d$ mod 25 if $v(d)=1$) | 345 + 122 + 59 rows, **0 failures** |
| order-ten local algebra (own script): $t(5U)\equiv2B$ mod 25 over 25 classes; $\log(X(5U)\psi_5^2)\equiv75b$ mod 125 over the 25 adjusted classes; $\psi_5$ Taylor data | 0 failures; data $=(1525,5060,-3844)$ |

The first-column scalar $c$ is basis-dependent: replacing $f_1$ by $kf_1$ sends $c\mapsto kc$. Over all 982 rows, $c_{\rm mine}/c_{\rm Astra}\equiv\pm1\pmod p$ (+1 on 792 rows, −1 on 190), so the bases differ only by the sign of the pivot. Receipt: [`compare.py`](../verified_data/kappa_anomaly_audit/compare.py) → [`compare.log`](../verified_data/kappa_anomaly_audit/compare.log), which recomputes every count in this section from `all_p24.log`.

## 3. Recommended edits (non-blocking)

1. **proof.md, "Formal calculation".** Replace "Indeed the two poles are cancelled…" with the Weierstrass-preparation argument of §1: no zeros or poles of $h$ in the open disc over $\mathbf C_p$, and the translate factor has Weierstrass degree 1.
2. **proof.md, closing paragraph.** List the four external results of §1 explicitly, including Conrad Thm 5.5 and BCS Prop 5.2, which are cited only inline in order10.md.

## 4. Exploration (30%)

- **Probe A** `[VERIFIED NUMERICALLY]`. *Question:* does PARI's $s_2$ normalisation correspond to the manuscript's canonical $e^*$ via $e^*=b_2-12s_2$? Solving for $e^*$ from $G_{\rm can}-G_0$ gives agreement to 13 digits on 6 pairs, $p\in\{5,7,11,13\}$. This is an independent check of the $R_\gamma$ normalisation in §4 of the v2 manuscript.
- **Probe B** `[VERIFIED NUMERICALLY]`. *Question:* is $\beta(T)=\sum_{k\le p-2}s_k(T)-a_1$ $\mathbf F_p$-linear on the order-$p$ subgroup, and never zero? On 1016 reduced curves over $\mathbf F_p$, $p\in\{5,7,11,13\}$, with $a_1,a_3\in\{0,1\}$: 9584 multiples tested, 0 failures, $\beta\ne0$ throughout. This is consistent with $c$ being intrinsic, so the choice of $M$ does not matter.
- **Probe C** `[VERIFIED NUMERICALLY]`. *Question:* do the criterion and the order-ten formula survive outside Cremona source order? Random small-coefficient minimal models with distinct conductors and rank proven by `ellrank`, $p\in\{5,7,11,13\}$, $\iota=1$, $p\nmid$Tam: **1733 pairs of rank $\ge2$** (rank 2: 1625, rank 3: 108), plus 4742 of rank one. In rank one both sides of the criterion reduce to "split", so that part is a weaker test. 921 pairs are order-ten. There were no failures of the criterion, of the truncated formula, or of split $\iff25\mid c_6$. Caveats: the pair count depends on an 80 s wall-clock budget; curves where `audit` raised an error were skipped without being counted; only precision (24,14) was used.

**Not reproduced.**

- The Smith-exponent statistics of singular $G_1$ (91/25/4).
- The tallies $\operatorname{adj}(G_1)w\equiv0$ and the rank of $p^2G_e$ mod $p$. The rank of $p^2G_e$ is implied by split, which was reproduced, but it was not tallied directly.
- The Fermat-quotient second-digit replay (`split.csv`, the numerator check of proof.md). That check is replaced here by full heights plus the residue test on 122 split unit-$d$ rows.
- Astra's exhaustive `order10.gp` (625 classes). It is replaced by my own `local_order10.gp`.

These are descriptive statistics or alternative routes, not proof steps.
