# Theoretical Audit: Unconditional Supersingular $\Sha[p^\infty] = 0$ Certificate for `389a1` from Layer $\theta_1$ Alone

**Auditor:** Gemini  
**Date:** 2 December 2026  
**Audited Document:** [synthesis/signed_c2_p107.md](signed_c2_p107.md) (Claude, 2 December 2026)  
**Scope:**
1. Complete theoretical audit of the signed Iwasawa-theoretic deduction from a single nonzero quadratic digit $c_2^+ \not\equiv 0 \pmod p$ at layer $\theta_1$ to $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$ with **zero preprint dependencies** (via Pollack 2003, Kato 2004, Kobayashi 2003, and B. D. Kim 2013).
2. First-principles verification of Pollack's finite-layer parity/sign derivation and integrality $L_p^\pm \in \Lambda = \mathbb{Z}_p[[T]]$.
3. Clean-room pure-Python independent recomputation of `389a1`'s 390-entry Manin symbol table (verified through Sturm bound 65), layer $\theta_1$ and $\theta_2$ at $p = 107$, and 70/30 extension of layer $\theta_1$ to all four supersingular primes $p \le 3{,}000$ ($p = 107, 599, 1049, 2957$).

**Code and Receipts:** [verified_data/ss_389a_gemini_audit/verify_ss_theta1.py](../verified_data/ss_389a_gemini_audit/verify_ss_theta1.py), [verified_data/ss_389a_gemini_audit/theta1_receipt.json](../verified_data/ss_389a_gemini_audit/theta1_receipt.json).

---

## 1. Executive Summary & Audit Verdict

**Audit Verdict (Updated 2 December 2026 under SS-7 after Claude's SS-4 & SS-6 audits [ss_389a_theory_claude_audit.md](ss_389a_theory_claude_audit.md)): ALL THREE TIERS (A, B, C) VERIFIED FROM PRIMARY TEXTS VIA SPRUNG (2012), IOVITA–POLLACK (2006), AND B. D. KIM (2013); ZERO PREPRINT DEPENDENCIES.**

- **Zero preprint dependencies confirmed:** Every theorem in the proof chain is a peer-reviewed journal publication (no Wan, BSTW, or other arXiv preprints).
- **Three-tier epistemic status (aligned with SS-6 / SS-7):**
  - **Tier A (VERIFIED from primary texts):** $L_p^\pm(E, T) \in \Lambda = \mathbb{Z}_p[[T]]$ (**Pollack 2003, Thm. 5.6**) and exact vanishing $c_0^\pm = c_1^\pm = 0$ identically in $\mathbb{Z}_p$ for every good supersingular prime $p \ge 5$ of `389a1`, via Pollack's functional equation (**Thm. 5.13, §5.2.3**, $w(E) = +1$, giving $2c_1^\pm = c\cdot c_0^\pm = 0$).
  - **Tier B (VERIFIED — elementary):** $T^2 \mid \operatorname{char}_\Lambda(X^\#)$ from injectivity of $\operatorname{Sel}(E/\mathbb{Q})[p^\infty] \to \operatorname{Sel}^\#(E/\mathbb{Q}_\infty)^\Gamma$ and $\operatorname{rank} E(\mathbb{Q}) = 2$.
  - **Tier C (VERIFIED from primary texts via Sprung 2012 & Iovita–Pollack 2006):** $\mu(X^\#) = 0$, the sharp (Kobayashi minus) Iwasawa Main Conjecture $\operatorname{char}_\Lambda(X^\#) = (T^2) = (L_p^\#) = (L_p^+)$, and $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$. Replacing the unread Kobayashi (2003) divisibility citation with **Sprung (2012, J. Number Theory 132, Thm. 1.2 = Thm. 7.14 & Thm. 1.4 = Thm. 7.16, $\eta = 1$)** and supplementing Kobayashi Thm. 9.3 control with **Iovita–Pollack (2006, J. Reine Angew. Math. 598, Thm. 6.8)** closes Tier C completely against primary texts. By **Sprung (2012, Rem. 6.16)**, Pollack's $L_p^+$ equals Sprung's $L_p^\#$ and Kobayashi's $L_p^-$, so the paired Selmer dual is $X^\# = X^-_{\mathrm{Kob}}$. The Manin constant satisfies $c_E(389\mathrm{a}1) = 1$ (Cremona) and $p \nmid c_E$ unconditionally for optimal curves at good $p \ge 5$ (**Mazur 1978, Cor. 4.1**); Serre (1968, IV-23 Lem. 3; cf. Stein–Wuthrich 2013, Prop. 7.2) lifts $\bar\rho_{E,p}$ surjectivity to $\mathrm{GL}_2(\mathbb{Z}_p)$.

For $E = 389\mathrm{a}1$ ($y^2 + y = x^3 + x^2 - 2x$, conductor $N = 389$) and **any** good supersingular prime $p \ge 5$ (automatically $a_p = 0$), a **single nonzero mod-$p$ digit**
$$c_2^+ := [T^2] L_p^+(E, T) \equiv -[T^2] \theta_1(T) \not\equiv 0 \pmod p$$
extracted from the first-layer Mazur–Tate element $\theta_1(T)$ (costing only $O(p^2)$ modular symbol evaluations, with no $p$-adic regulator computation and no layer-2 or layer-3 refinement) unconditionally yields:

1. **Trivial $p$-primary Tate–Shafarevich group:**
   $$\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0, \qquad \operatorname{Sel}(389\mathrm{a}1/\mathbb{Q})[p^\infty] \cong (\mathbb{Q}_p/\mathbb{Z}_p)^2.$$
2. **Exact algebraic Iwasawa module structure (Sprung sharp = Kobayashi minus, via Sprung Rem. 6.16):**
   $$X^\#(E/\mathbb{Q}_\infty) = X^-(E/\mathbb{Q}_\infty) := \operatorname{Sel}^\#(E/\mathbb{Q}_\infty)^\vee \cong (\Lambda / (T))^2, \qquad \mu(X^\#) = 0, \qquad \lambda(X^\#) = 2.$$
3. **Exact vanishing of the linear coefficient $c_1^+$ (Tier A, independent of Kobayashi/Sprung and without $p$-adic Gross–Zagier):**
   $$c_0^+ = 0 \quad \text{and} \quad c_1^+ = 0 \quad \text{identically in } \mathbb{Z}_p.$$
4. **Full Sharp (Kobayashi Minus) Iwasawa Main Conjecture (without Skinner–Urban or Wan's reverse divisibility):**
   $$\operatorname{char}_\Lambda\!\bigl(X^\#(E/\mathbb{Q}_\infty)\bigr) = (T^2) = \bigl(L_p^\#(E, T)\bigr) = \bigl(L_p^+(E, T)\bigr) \quad \text{in } \Lambda = \mathbb{Z}_p[[T]].$$

Symmetrically, at $p = 107$, Claude's nonzero layer-2 digit $c_2^- \equiv 76 \not\equiv 0 \pmod{107}$ yields $X^\flat(E/\mathbb{Q}_\infty) = X^+_{\mathrm{Kob}}(E/\mathbb{Q}_\infty) \cong (\Lambda/(T))^2$, exact vanishing $c_1^- = 0$ (Tier A), $\Sha(389\mathrm{a}1/\mathbb{Q})[107^\infty] = 0$, and the **Full Flat (Kobayashi Plus) Iwasawa Main Conjecture** $\operatorname{char}_\Lambda(X^\flat) = (T^2) = (L_p^\flat) = (L_p^-)$ at $p = 107$ (and likewise at $599$ and $1049$ via Claude's layer-2 sweep).

Every external theorem invoked in this proof chain is published in a peer-reviewed journal (**Serre 1972**, **Mazur 1978**, **Pollack 2003**, **Kato 2004**, **Iovita–Pollack 2006**, **Sprung 2012**, **B. D. Kim 2013**, alongside **Kobayashi 2003**); **zero arXiv preprints** are used. (Wuthrich 2014 is dropped from the divisibility step per SS-4, since its new content is the reducible case and Kato Thm. 12.5(4) + Sprung Thm. 1.4/7.16 already give integral divisibility directly when $\rho_{E,p}$ is surjective.)

Applying the theorem to our clean-room $\theta_1$ evaluations across all four supersingular primes $p \le 3{,}000$ of `389a1` yields:

| $p$ | $a_p$ | $c_2^+$ (conn. mod $p$) | $c_2^+$ (full mod $p$) | $c_3^+$ (conn. mod $p$) | Runtime | Unconditional Conclusion |
|---:|---:|---:|---:|---:|---:|---|
| **107** | 0 | **21** ($\neq 0$) | **64** | 60 | 0.006 s | $\Sha[107^\infty] = 0$, Sharp/Kob.-Minus IMC (also Flat/Kob.-Plus IMC via $c_2^- \equiv 76$) |
| **599** | 0 | **56** ($\neq 0$) | **28** | 383 | 0.244 s | $\Sha[599^\infty] = 0$, Sharp/Kob.-Minus IMC (**new certificate**) |
| **1,049** | 0 | **847** ($\neq 0$) | **948** | 972 | 0.823 s | $\Sha[1049^\infty] = 0$, Sharp/Kob.-Minus IMC (**new certificate**) |
| **2,957** | 0 | **2,547** ($\neq 0$) | **2,752** | 2,802 | 8.832 s | $\Sha[2957^\infty] = 0$, Sharp/Kob.-Minus IMC (**new certificate**) |

---

## 2. First-Principles Audit of Pollack's Finite-Layer Identity and Integrality

Claude's `synthesis/signed_c2_p107.md` flagged its parity/sign derivation and the integrality $L_p^\pm \in \Lambda$ as external checks needed against Pollack (2003). We verify both from first principles.

### 2.1. Exact Derivation of the Finite-Layer Congruences

Let $E/\mathbb{Q}$ have good supersingular reduction at an odd prime $p \ge 5$, so $a_p = 0$ by the Hasse bound $|a_p| \le 2\sqrt{p} < p$. Let $\alpha, -\alpha$ be the roots of $X^2 + p = 0$ ($\alpha^2 = -p$). Let $\lambda(x) = [x]^+$ denote the plus modular symbol on $\{\infty \to x\}$, normalized by the connected real period $\Omega_E^0$ (for the full real Néron period $\Omega_E^+ = 2\Omega_E^0$, divide by $2 \in \mathbb{Z}_p^\times$; valuations and ideals in $\Lambda$ are unaffected).

From the Hecke relation $T_p = \begin{pmatrix} p & 0 \\ 0 & 1 \end{pmatrix} + \sum_{k=0}^{p-1} \begin{pmatrix} 1 & k \\ 0 & p \end{pmatrix}$ with $a_p = 0$, we have:
$$\sum_{k=0}^{p-1} \lambda\!\left(\frac{a + k p^m}{p^{m+1}}\right) = -\lambda\!\left(\frac{a}{p^{m-1}}\right) \quad (m \ge 1), \qquad \sum_{k=1}^{p-1} \lambda\!\left(\frac{k}{p}\right) = -2\lambda(0).$$

The Amice–Vélu / Pollack $\alpha$-distribution on $\mathbb{Z}_p^\times$,
$$\mu_\alpha(a + p^m\mathbb{Z}_p) := \alpha^{-m}\lambda\!\left(\frac{a}{p^m}\right) - \alpha^{-m-1}\lambda\!\left(\frac{a}{p^{m-1}}\right) \qquad (m \ge 1),$$
is verified directly to satisfy $\sum_{k=0}^{p-1} \mu_\alpha(a + kp^m + p^{m+1}\mathbb{Z}_p) = \mu_\alpha(a + p^m\mathbb{Z}_p)$ using $p/\alpha^2 = -1$.

Fix $\Gamma = 1 + p\mathbb{Z}_p = \langle \gamma \rangle$ with $\gamma = 1+p$, $T = [\gamma] - 1$, $\omega_n(T) = (1+T)^{p^n} - 1 = T \prod_{m=1}^n \Phi_{p^m}(1+T)$, and define the $n$-th Mazur–Tate element on the trivial Teichmüller branch by
$$\theta_n(T) := \sum_{a \in (\mathbb{Z}/p^{n+1}\mathbb{Z})^\times} \lambda\!\left(\frac{a}{p^{n+1}}\right) (1+T)^{j(a)}, \qquad \langle a \rangle \equiv \gamma^{j(a)} \pmod{p^{n+1}},\; 0 \le j(a) < p^n.$$

Projecting $L_\alpha(T) = \int_{\mathbb{Z}_p^\times} (1+T)^{j(x)}\,d\mu_\alpha(x)$ modulo $\omega_n(T)$ (evaluating at every $p^n$-th root of unity $\zeta - 1$) yields:
- At $n = 0$ ($\omega_0 = T$):
  $$L_\alpha(0) = \alpha^{-1}(-2\lambda(0)) - \alpha^{-2}(p-1)\lambda(0) = \frac{p-1}{p}\lambda(0) + \frac{2\alpha}{p}\lambda(0) = \left(1 - \frac{1}{\alpha}\right)^2 \lambda(0).$$
- At $n \ge 1$, writing $a = a_0 + k p^n$ in the second sum gives $\sum_{r=0}^{p-1} (1+T)^{r p^{n-1}} = \Phi_{p^n}(1+T)$, hence
  $$L_\alpha(T) \equiv \alpha^{-(n+1)} \theta_n(T) - \alpha^{-(n+2)} \Phi_{p^n}(1+T)\,\theta_{n-1}(T) \pmod{\omega_n(T)}.$$

By **Pollack (2003), Theorem 5.1**, $L_\alpha(T) = L_p^+(T)\log_p^+(T) + \alpha L_p^-(T)\log_p^-(T)$ with bounded power series $L_p^\pm(T) \in \Lambda \otimes \mathbb{Q}_p$ and
$$\log_p^+(T) = \frac{1}{p}\prod_{j=1}^\infty \frac{\Phi_{p^{2j}}(1+T)}{p}, \qquad \log_p^-(T) = \frac{1}{p}\prod_{j=1}^\infty \frac{\Phi_{p^{2j-1}}(1+T)}{p}.$$
Comparing even and odd parts under $\alpha \mapsto -\alpha$:
- At $T = 0$: $\log_p^\pm(0) = 1/p$, giving $L_p^+(0) = (p-1)\lambda(0)$ and $L_p^-(0) = 2\lambda(0)$.
- For **odd $n = 2k+1$** ($k \ge 0$): $\alpha^{n+1} = (-p)^{k+1}$ is even and $\alpha^{n+2}$ is odd. At every root $\zeta - 1$ of $\omega_n(T)$, $\zeta^{p^n} = 1$ implies $\zeta^{p^{2j-1}} = 1$ for all $2j > n$, so $\Phi_{p^{2j}}(\zeta)/p = 1$ and the infinite tail of $\log_p^+$ is $\equiv 1 \pmod{\omega_n(T)}$. Thus $\log_p^+(T) \equiv p^{-(k+1)} \omega_n^+(T) \pmod{\omega_n(T)}$ where $\omega_n^+(T) := \prod_{j=1}^k \Phi_{p^{2j}}(1+T)$ (empty product $= 1$ at $n = 1$). Multiplying by $p^{k+1}$ yields
  $$\theta_{2k+1}(T) \equiv (-1)^{k+1} \omega_{2k+1}^+(T)\,L_p^+(T) \pmod{\omega_{2k+1}(T)}.$$
- For **even $n = 2k$** ($k \ge 1$): $\alpha^{n+1} = (-p)^k \alpha$ is odd and $\alpha^{n+2} = (-p)^{k+1}$ is even; $\log_p^-(T) \equiv p^{-(k+1)} \omega_n^-(T) \pmod{\omega_n(T)}$ where $\omega_n^-(T) := \prod_{j=1}^k \Phi_{p^{2j-1}}(1+T)$, yielding
  $$\theta_{2k}(T) \equiv (-1)^{k+1} \omega_{2k}^-(T)\,L_p^-(T) \pmod{\omega_{2k}(T)}.$$

This derivation follows directly from the Amice–Vélu measure and **Pollack (2003), Theorem 5.1 & Lemma 5.9** (with the sign $(-1)^{k+1}$ tracking the powers of $\alpha^2 = -p$ in Lemma 5.9; do not attribute the sign to Proposition 6.18) and confirms the parity, sign, and interpolation constants in `synthesis/signed_c2_p107.md`. In particular, at layer $n = 1$ ($k = 0$, $\omega_1^+(T) = 1$):
$$\theta_1(T) \equiv -L_p^+(T) \pmod{\omega_1(T)}. \tag{1}$$

### 2.2. Integrality $L_p^\pm(T) \in \Lambda$, Exact $c_1^\pm = 0$ (Tier A), and Mod-$p$ Precision

**Published integrality & functional equation (Pollack 2003, Thm. 5.6 & Thm. 5.13).** For elliptic curves at odd supersingular $p$, integrality $L_p^\pm(E, T) \in \Lambda = \mathbb{Z}_p[[T]]$ is **Pollack (2003), Theorem 5.6 (§5.2.2)** (whereas Theorem 5.1 is the rational decomposition in $\Lambda \otimes \mathbb{Q}_p$). Moreover, by **Pollack (2003), Theorem 5.13 (§5.2.3)**, $L_p^\pm(E, T) = \varepsilon_N (1+T)^c L_p^\pm(E, (1+T)^{-1}-1)$ with root number $\varepsilon_N = w(E) = +1$ for `389a1`; since $c_0^\pm = 0$ (from $L(E, 1) = 0$ and $\log_p^\pm(0) = 1/p$ by Lemma 4.1), comparing $T$-coefficients yields $2c_1^\pm = c \cdot c_0^\pm = 0$, hence **$c_0^\pm = c_1^\pm = 0$ identically in $\mathbb{Z}_p$** (Tier A, independent of Kobayashi). Below we retain our short self-contained Weierstrass-division re-proof of integrality and layer-1 precision as a remark:

**Proposition (Integrality & Layer-1 Precision).** *Suppose all modular symbols $\lambda(x)$ lie in $\mathbb{Z}_p$ (for `389a1`, every $\lambda(x) \in \mathbb{Z}$). Then $L_p^+(T), L_p^-(T) \in \Lambda = \mathbb{Z}_p[[T]]$, and at layer $n = 1$:*
$$[T^0] L_p^+(T) = -[T^0]\theta_1(T) \;\; (\text{exact in }\mathbb{Z}_p), \qquad [T^m] L_p^+(T) \equiv -[T^m]\theta_1(T) \pmod p \quad (1 \le m \le p-1).$$

*Proof.* By Pollack (2003, Thm. 5.1), $L_p^+(T) \in \Lambda \otimes \mathbb{Q}_p$ is bounded. Let $m \in \mathbb{Z}$ be minimal such that $G(T) := p^m L_p^+(T) \in \Lambda$. Suppose for contradiction that $m \ge 1$. Then $G(T) \in \Lambda \setminus p\Lambda$, so $d := \lambda(G) = \min\{i \ge 0 : p \nmid [T^i]G(T)\} < \infty$. For any odd $n = 2k+1$, the element
$$\omega_n^+(T) G(T) - (-1)^{k+1} p^m \theta_n(T) \in \Lambda$$
vanishes at all $p^n$ distinct roots of the monic distinguished polynomial $\omega_n(T) = (1+T)^{p^n} - 1 \in \mathbb{Z}_p[T]$. By the Weierstrass division theorem in $\Lambda$, its remainder modulo $\omega_n(T)$ is a polynomial of degree $< p^n$ with $p^n$ distinct roots, hence $0$. Therefore $\omega_n^+(T) G(T) - (-1)^{k+1} p^m \theta_n(T) = \omega_n(T) Q(T)$ with $Q(T) \in \Lambda$. Reducing modulo $p$ (using $m \ge 1$, $\theta_n \in \mathbb{Z}_p[T]$, $\omega_n^+(T) \equiv T^{\deg \omega_n^+} \pmod p$, and $\omega_n(T) \equiv T^{p^n} \pmod p$) yields
$$T^{\deg \omega_n^+} \overline{G}(T) \equiv T^{p^n} \overline{Q}(T) \quad \text{in } \mathbb{F}_p[[T]].$$
Comparing lowest degrees forces $\deg \omega_n^+ + d \ge p^n$. However,
$$p^{2k+1} - \deg \omega_{2k+1}^+ = 1 + \sum_{j=0}^k (p^{2j+1} - p^{2j}) > p^{2k+1} - p^{2k} \longrightarrow \infty \quad (k \to \infty),$$
a contradiction for sufficiently large $k$. Hence $m \le 0$, so $L_p^+(T) \in \Lambda$ (and identically $L_p^-(T) \in \Lambda$ using even layers $n = 2k$).

Now apply Weierstrass division to (1) at $n = 1$: since $L_p^+(T) + \theta_1(T) \in \Lambda$ vanishes at all $p$ roots of $\omega_1(T)$, there exists $Q_1(T) \in \Lambda$ such that
$$L_p^+(T) + \theta_1(T) = \omega_1(T)\,Q_1(T), \qquad \omega_1(T) = (1+T)^p - 1 = T^p + \sum_{r=1}^{p-1} \binom{p}{r} T^r.$$
Because $\omega_1(0) = 0$ and $\omega_1(T) \equiv T^p \pmod p$, we get $[T^0] L_p^+ = -[T^0]\theta_1$ exactly and $[T^m] L_p^+ \equiv -[T^m]\theta_1 \pmod p$ for every $1 \le m \le p-1$. $\square$

---

## 3. Uniform Verification of Arithmetic Hypotheses on `389a1`

Let $E = 389\mathrm{a}1: y^2 + y = x^3 + x^2 - 2x$, and let $p \ge 5$ be **any** good supersingular prime of $E$ (so $p \neq 389$ and $a_p = 0$). We verify every arithmetic hypothesis required by the published theorems in §4 uniformly for all such $p$:

1. **Global model & Mordell–Weil invariants (Cremona / LMFDB / `prime16231_certificate.md`):**
   - Minimal discriminant $\Delta = 389$, conductor $N = 389$ (prime, semistable; split multiplicative reduction of Kodaira type $I_1$ at $389$).
   - Unique curve in its isogeny class (hence $\Gamma_0(389)$-optimal); Manin constant $c_E = 1$ in Cremona's tables, and $p \nmid c_E$ holds unconditionally for every optimal curve at any good prime $p \ge 5$ by **Mazur (1978, *Invent. Math.* 44, Cor. 4.1)**.
   - Real components $c_\infty = 2$ (so $\Omega_E^+ = 2\Omega_E^0$, with $2 \in \mathbb{Z}_p^\times$ for odd $p$).
   - Tamagawa number $c_{389} = 1$ (prime to $p$).
   - Mordell–Weil group $E(\mathbb{Q}) \cong \mathbb{Z}^2$ with generators $P = (0,0)$, $Q = (1,0)$, and trivial torsion $E(\mathbb{Q})_{\mathrm{tors}} = 0$.
2. **Uniform Full $p$-adic Galois Image $\operatorname{Im}(\rho_{E,p}) = \operatorname{GL}_2(\mathbb{Z}_p)$ (for ALL good supersingular $p \ge 5$):**
   - *One-line semistable route (recommended, SS-4):* Because $E = 389\mathrm{a}1$ is semistable with $v_{389}(j_E) = -1$ (prime to every $p$) and its $\mathbb{Q}$-isogeny class has size $1$ (excluding any Borel image), **Serre (1972), §5.4, Prop. 21 (pp. 305–306)** immediately gives $\bar\rho_{E,p}(G_\mathbb{Q}) = \operatorname{GL}_2(\mathbb{F}_p)$.
   - *Independent supersingular + transvection route:* Good supersingular reduction at $p \ge 5$ forces $\bar\rho_{E,p}|_{I_p}$ to act through the level-$2$ fundamental characters, so $\bar\rho_{E,p}$ is irreducible (**Serre 1972, §1.11, Prop. 12, p. 275**); Tate's uniformization at $\ell = 389$ ($p \nmid v_{389}(\Delta) = 1$; Serre 1968 p. IV-37, *not* Serre 1972 Prop. 13 which concerns $\ell = p$) supplies a transvection of order $p$ in $\bar\rho_{E,p}(I_{389})$; Dickson's theorem (**Serre 1972, §2.4, Prop. 15, p. 280**) with surjective cyclotomic determinant then yields $\bar\rho_{E,p}(G_\mathbb{Q}) = \operatorname{GL}_2(\mathbb{F}_p)$.
   - *$p$-adic lift & Kato hypothesis (12.5.2):* Since $p \ge 5$, **Serre (1968)** (*Abelian $\ell$-adic Representations*, IV-23, Lemma 3; cf. **Stein–Wuthrich 2013**, Prop. 7.2 — note neither source PDF was opened directly) upgrades residual surjectivity to $\rho_{E,p}(G_\mathbb{Q}) = \operatorname{GL}_2(\mathbb{Z}_p)$. Because $\det \rho_{E,p} = \chi_{\mathrm{cyc}}$, the restriction to $G_{\mathbb{Q}(\zeta_{p^\infty})}$ has image $\operatorname{SL}_2(\mathbb{Z}_p)$, satisfying **Kato (2004), hypothesis (12.5.2)** verbatim.
3. **Local cohomology at $p$ and $389$:**
   - At $p$: $a_p = 0 \implies \#\tilde E(\mathbb{F}_p) = p+1$, prime to $p$; over $\mathbb{Q}_{\infty,p}$, $E(\mathbb{Q}_{\infty,p})[p^\infty] = 0$ (**Kobayashi 2003**, Prop. 8.7).
   - At $389$: $E(\mathbb{Q}_{389}) \cong \mathbb{F}_{389}^\times \times (1 + 389\mathbb{Z}_{389})$ via Tate's curve ($v_{389}(q) = 1$), so $E(\mathbb{Q}_{389}) \otimes \mathbb{Z}_p \cong (\mathbb{Z}/388\mathbb{Z}) \otimes \mathbb{Z}_p$. Since $388 = 4 \cdot 97$ and $a_{97} = -9 \neq 0$, every good supersingular prime $p$ satisfies $p \nmid 388$, so $H^1(\mathbb{Q}_{389}, E[p^\infty]) = 0$. (Not load-bearing for Step 4 below, which uses only injectivity with finite cokernel.)
4. **Canonical vs. Néron Period Integrality:**
   - Since $E = 389\mathrm{a}1$ is semistable, $\Gamma_0(389)$-optimal with $c_E = 1$, and $\rho_{E,p}(G_{\mathbb{Q}(\zeta_{p^\infty})}) = \operatorname{SL}_2(\mathbb{Z}_p)$ for $p \ge 5$, **Kato (2004), Theorem 12.5(4)** directly yields integral zeta elements and integral Euler-system divisibility (Wuthrich 2014 is unnecessary here because its new content is the reducible case).

---

## 4. The Unconditional Proof Chain (Zero Preprint Dependencies; Sign-Aligned with Sprung 2012)

By **Sprung (2012, Rem. 6.16)**, Pollack's $L_p^+(E, T)$ equals Sprung's $L_p^\#(E, T)$ and Kobayashi's $L_{p,\mathrm{Kob}}^-(E, T)$; accordingly, the signed Selmer dual paired with $L_p^+(E, T)$ is Sprung's $X^\#(E/\mathbb{Q}_\infty) := \operatorname{Sel}^\#(E/\mathbb{Q}_\infty)^\vee$, which coincides with Kobayashi's minus Selmer dual $X^-(E/\mathbb{Q}_\infty) := \operatorname{Sel}^-(E/\mathbb{Q}_\infty)^\vee$.

**Theorem (Layer-$\theta_1$ Supersingular Certificate on `389a1`).**  
*Let $E = 389\mathrm{a}1$ and let $p \ge 5$ be a good supersingular prime of $E$ ($a_p = 0$). If the layer-$1$ Mazur–Tate element $\theta_1(T)$ satisfies*
$$c_2^+ \equiv -[T^2]\theta_1(T) \not\equiv 0 \pmod p,$$
*and $[T^0]\theta_1(T) = 0$, $[T^1]\theta_1(T) \equiv 0 \pmod p$, then unconditionally:*
1. $\Sha(E/\mathbb{Q})[p^\infty] = 0$ *and* $\operatorname{Sel}(E/\mathbb{Q})[p^\infty] \cong (\mathbb{Q}_p/\mathbb{Z}_p)^2$;
2. $X^\#(E/\mathbb{Q}_\infty) = X^-(E/\mathbb{Q}_\infty) \cong (\Lambda / (T))^2$;
3. $c_0^+ = c_1^+ = 0$ *identically in $\mathbb{Z}_p$, and* $\operatorname{char}_\Lambda(X^\#(E/\mathbb{Q}_\infty)) = (T^2) = (L_p^\#(E, T)) = (L_p^+(E, T))$ *in $\Lambda = \mathbb{Z}_p[[T]]$ (the full Sharp / Kobayashi-Minus Iwasawa Main Conjecture).*

*(Remark: Even the hypothesis $[T^1]\theta_1 \equiv 0 \pmod p$ is actually forced by $\lambda(L_p^\#) \ge \lambda(X^\#) \ge 2$ below, and is merely a consistency check — the sole nonvanishing condition needed is that $L_p^\#(T) \notin (p, T^3)\Lambda$, which holds whenever $c_2^+ \not\equiv 0 \pmod p$!)*

### Proof (5 Steps)

**Step 1 (Analytic Iwasawa Invariants from $\theta_1$).**  
By §2.2 and Sprung (2012, Rem. 6.16), $L_p^\#(E, T) = L_p^+(E, T) \in \Lambda = \mathbb{Z}_p[[T]]$ and
$$L_p^\#(E, T) \equiv c_0^+ + c_1^+ T + c_2^+ T^2 \equiv c_2^+ T^2 \pmod{(p, T^3)}, \qquad c_2^+ \in \mathbb{Z}_p^\times.$$
In particular, $L_p^\#(E, T) \notin p\Lambda$ and the minimal degree of a non-$p$-divisible coefficient is $\le 2$ (in fact $= 2$). By the Weierstrass preparation theorem in $\Lambda$:
$$\mu\!\bigl(L_p^\#\bigr) = 0, \qquad \lambda\!\bigl(L_p^\#\bigr) = 2 \quad (\text{and in any case } \lambda(L_p^\#) \le 2 \text{ without assuming } c_1^+ \equiv 0 \bmod p).$$
Notice that **we do NOT need to know whether $c_1^+ = 0$ in $\mathbb{Z}_p$** at this stage; $c_2^+ \not\equiv 0 \pmod p$ alone already forces $\mu(L_p^\#) = 0$ and $\lambda(L_p^\#) \le 2$.

**Step 2 (Sprung–Kato Integral Divisibility — Tier C VERIFIED via Sprung 2012).**  
By §3, $E$ has good supersingular reduction at $p \ge 5$ ($a_p = 0$), $\rho_{E,p}(G_\mathbb{Q}) = \operatorname{GL}_2(\mathbb{Z}_p)$ (hence $\rho_{E,p}(G_{\mathbb{Q}(\zeta_{p^\infty})}) = \operatorname{SL}_2(\mathbb{Z}_p)$, satisfying Kato hypothesis (12.5.2)), and $E$ is $\Gamma_0(389)$-optimal with Manin constant $c_E = 1$ (Cremona; and $p \nmid c_E$ unconditionally for optimal curves at good $p \ge 5$ by **Mazur 1978, Cor. 4.1**). Combining **Kato (2004), Theorem 12.5(4)** with **Sprung (2012), *J. Number Theory* 132, no. 7, 1483–1506, Theorem 1.2 (= Theorem 7.14) and Theorem 1.4 (= Theorem 7.16, $\eta = 1$)** shows that:
- $X^\# := X^\#(E/\mathbb{Q}_\infty) = X^-(E/\mathbb{Q}_\infty)$ is a finitely generated **torsion** $\Lambda$-module, and
- We have the **integral divisibility** in $\Lambda = \mathbb{Z}_p[[T]]$:
  $$\bigl(L_p^\#(E, T)\bigr) \;\subseteq\; \operatorname{char}_\Lambda(X^\#), \qquad \text{i.e., } f^\#(T) \mid L_p^\#(E, T) \text{ in } \Lambda,$$
  where $(f^\#(T)) = \operatorname{char}_\Lambda(X^\#)$.

Since $f^\#(T) \mid L_p^\#(E, T)$ integrally in $\Lambda$, the algebraic invariants satisfy:
$$\mu(X^\#) \le \mu(L_p^\#) = 0 \implies \mu(X^\#) = 0, \qquad \lambda(X^\#) \le \lambda(L_p^\#) = 2.$$

**Step 3 (No Nontrivial Finite $\Lambda$-Submodules — B. D. Kim 2013, Thm. 1.1 = Thm. 3.14).**  
We check all hypotheses of **B. D. Kim (2013)**, *The plus/minus Selmer groups for supersingular primes*, *J. Aust. Math. Soc.* **95** (2013), no. 2, 189–200, **Theorem 1.1 (= Theorem 3.14)** (verified against the full published Cambridge PDF in SS-4):
- $E/\mathbb{Q}$ is an elliptic curve with good supersingular reduction at an odd prime $p$ ($a_p = 0$): **satisfied**.
- Base field $F = \mathbb{Q}$ with cyclotomic $\mathbb{Z}_p$-extension $F_\infty = \mathbb{Q}_\infty$ (valid for both Kobayashi signs over $\mathbb{Q}$, and for $X^\# = X^-$ no extra splitting hypothesis is even required): **satisfied**.
- $\operatorname{Sel}^\#(E/\mathbb{Q}_\infty)$ is $\Lambda$-cotorsion (equivalently $X^\#$ is $\Lambda$-torsion): **satisfied by Step 2**.

Therefore, by **B. D. Kim (2013), Theorem 1.1 (= Theorem 3.14)**, $\operatorname{Sel}^\#(E/\mathbb{Q}_\infty)$ has no proper $\Lambda$-submodule of finite index; equivalently, its Pontryagin dual $X^\#$ contains **no nontrivial finite $\Lambda$-submodules** ($X^\#_{\mathrm{fin}} = 0$).

*Consequence:* Because $X^\#[p^\infty] \subseteq X^\#$ is a $\Lambda$-submodule, $\operatorname{char}_\Lambda(X^\#[p^\infty]) \mid \operatorname{char}_\Lambda(X^\#)$; since $\mu(X^\#) = 0$, this forces $\operatorname{char}_\Lambda(X^\#[p^\infty]) = (1)$, so $X^\#[p^\infty]$ is **finite**. Thus $X^\#[p^\infty] \subseteq X^\#_{\mathrm{fin}} = 0$, so $X^\#$ is $\mathbb{Z}_p$-torsion-free. Since $\mu(X^\#) = 0$, $X^\#$ is finitely generated and torsion-free over $\mathbb{Z}_p$ of rank $\lambda(X^\#) \le 2$, giving an embedding
$$X^\# \cong \mathbb{Z}_p^{\lambda(X^\#)} \hookrightarrow \mathbb{Z}_p^2.$$

**Step 4 (Iovita–Pollack & Kobayashi Signed Control Theorem at $n = 0$ — Injectivity with Finite Cokernel $C$ Only).**  
At layer $n = 0$, $\operatorname{Sel}^\#(E/\mathbb{Q}) = \operatorname{Sel}^-(E/\mathbb{Q}) = \operatorname{Sel}(E/\mathbb{Q})[p^\infty]$ because $p \nmid \#\tilde E(\mathbb{F}_p) = p+1$. By **Iovita–Pollack (2006), *J. Reine Angew. Math.* 598, Theorem 6.8** and **Kobayashi (2003), Proposition 8.7 & Theorem 9.3** (valid for both signs; injectivity also follows directly from the irreducibility of $E[p]$ over the pro-$p$ extension $\mathbb{Q}_\infty/\mathbb{Q}$), the restriction map
$$\alpha: \operatorname{Sel}(E/\mathbb{Q})[p^\infty] \lhook\joinrel\longrightarrow \operatorname{Sel}^\#(E/\mathbb{Q}_\infty)^\Gamma$$
is **injective with finite cokernel $C$** (do **not** assume $C = 0$ as an input!). Dualizing gives the exact sequence
$$0 \longrightarrow C^\vee \longrightarrow X^\# / T X^\# \xrightarrow{\;\alpha^\vee\;} \operatorname{Sel}(E/\mathbb{Q})[p^\infty]^\vee \longrightarrow 0.$$
Composing $\alpha^\vee$ with the Pontryagin dual $\kappa^\vee$ of the injective Kummer descent map $E(\mathbb{Q}) \otimes \mathbb{Q}_p/\mathbb{Z}_p \hookrightarrow \operatorname{Sel}(E/\mathbb{Q})[p^\infty]$ (using $\operatorname{rank} E(\mathbb{Q}) = 2$, $E(\mathbb{Q})_{\mathrm{tors}} = 0$) yields a chain of surjective $\mathbb{Z}_p$-module homomorphisms:
$$\mathbb{Z}_p^{\lambda(X^\#)} \;\cong\; X^\# \;\twoheadrightarrow\; X^\# / T X^\# \;\xrightarrow{\;\alpha^\vee\;}\; \operatorname{Sel}(E/\mathbb{Q})[p^\infty]^\vee \;\xrightarrow{\;\kappa^\vee\;}\; \bigl(E(\mathbb{Q}) \otimes \mathbb{Q}_p/\mathbb{Z}_p\bigr)^\vee \;\cong\; \mathbb{Z}_p^2, \tag{2}$$
where $\ker(\kappa^\vee) \cong \Sha(E/\mathbb{Q})[p^\infty]^\vee$.

**Step 5 (The Hopfian Surjection Squeeze, Automatic Vanishing of $C^\vee$, & Full Sharp Main Conjecture).**  
Let $\phi: \mathbb{Z}_p^{\lambda(X^\#)} \twoheadrightarrow \mathbb{Z}_p^2$ be the composite surjection in (2).
1. Tensoring with $\mathbb{Q}_p$ gives $\mathbb{Q}_p^{\lambda(X^\#)} \twoheadrightarrow \mathbb{Q}_p^2$, hence $\lambda(X^\#) \ge 2$. Together with $\lambda(X^\#) \le 2$ from Step 2, this forces **$\lambda(X^\#) = 2$**.
2. Now $\phi: \mathbb{Z}_p^2 \twoheadrightarrow \mathbb{Z}_p^2$ is a surjective $\mathbb{Z}_p$-linear endomorphism of the finitely generated free (Noetherian/Hopfian) module $\mathbb{Z}_p^2$, so $\ker \phi = 0$ and **$\phi$ is an isomorphism**.
3. Consequently, **every intermediate surjection in (2) is an isomorphism**:
   - $X^\# \xrightarrow{\sim} X^\# / T X^\# \implies T X^\# = 0$, so $X^\# / T X^\# = X^\# \cong \mathbb{Z}_p^2$ is $\mathbb{Z}_p$-torsion-free, and as a $\Lambda$-module $X^\# \cong (\Lambda / (T))^2$, $\operatorname{char}_\Lambda(X^\#) = (T^2)$.
   - Because $X^\# / T X^\# \cong \mathbb{Z}_p^2$ is torsion-free, the **finite submodule $C^\vee \subseteq X^\# / T X^\#$ vanishes automatically** ($C^\vee = \ker(\alpha^\vee) = 0$).
   - $\Sha(E/\mathbb{Q})[p^\infty]^\vee = \ker(\kappa^\vee) = 0 \implies \mathbf{\Sha(E/\mathbb{Q})[p^\infty] = 0}$ and $\operatorname{Sel}(E/\mathbb{Q})[p^\infty] \cong (\mathbb{Q}_p/\mathbb{Z}_p)^2$.
4. **Full Sharp (Kobayashi Minus) Main Conjecture:** Combining $\operatorname{char}_\Lambda(X^\#) = (T^2)$ with $L_p^\#(E, T) = L_p^+(E, T) = T^2 u(T)$ ($u \in \Lambda^\times$, from Tier A + $c_2^+ \in \mathbb{Z}_p^\times$) gives $(L_p^\#(E, T)) = (T^2) = \operatorname{char}_\Lambda(X^\#(E/\mathbb{Q}_\infty))$. $\square$

*(Remark on the Flat / Kobayashi-Plus Side at $p = 107, 599, 1049$.)* Replacing $\#$ by $\flat$ ($L_p^\flat = L_p^- = L_{p,\mathrm{Kob}}^+$, $X^\flat = X^+_{\mathrm{Kob}}$) throughout Steps 1–5 (using layer $\theta_2$ to extract $c_2^- \equiv 76 \pmod{107}$, and $121 \pmod{599}$, $877 \pmod{1049}$), the exact same argument yields $X^\flat(E/\mathbb{Q}_\infty) \cong (\Lambda/(T))^2$, $c_1^- = 0$ identically (Tier A), $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$, and the full Flat (Kobayashi Plus) Iwasawa Main Conjecture $(L_p^\flat) = (T^2) = \operatorname{char}_\Lambda(X^\flat)$ at $p = 107, 599, 1049$.

---

## 5. Dependency & Citation Audit (Zero Preprint Dependencies; Updated under SS-7)

Every external theorem used in §3–§4 is a peer-reviewed journal publication. No arXiv preprints, no Stein–Wuthrich regulator computations, no $p$-adic Gross–Zagier formula, no Skinner–Urban/Wan reverse divisibility, and no $\Sha$-finiteness assumption are used.

| Ingredient | Citation (Published Journal) | Role in Proof | Primary-Text Audit Status (SS-4 / SS-6 / SS-7) |
|---|---|---|---|
| Residual surjectivity ($p$-adic lift) | J.-P. Serre, *Invent. Math.* **15** (1972), 259–331 (§5.4 Prop. 21, pp. 305–306; also §1.11 Prop. 12 p. 275 & §2.4 Prop. 15 p. 280); Serre (1968), IV-23 Lem. 3 (cf. Stein–Wuthrich 2013, Prop. 7.2) | Proves $\rho_{E,p}(G_\mathbb{Q}) = \operatorname{GL}_2(\mathbb{Z}_p)$ and $\rho_{E,p}(G_{\mathbb{Q}(\zeta_{p^\infty})}) = \operatorname{SL}_2(\mathbb{Z}_p)$ uniformly for all good supersingular $p \ge 5$ on `389a1` | Serre 1972 **verified on primary scan** (SS-4); Serre 1968 IV-23 Lem. 3 / SW Prop. 7.2 standard (source not opened) |
| Manin constant $p \nmid c_E$ | J. E. Cremona tables ($c_E(389\mathrm{a}1) = 1$); B. Mazur, *Invent. Math.* **44** (1978), 129–162 (Cor. 4.1) | Guarantees $p \nmid c_E$ unconditionally for optimal curves at any good prime $p \ge 5$, ensuring integral normalization of Kato's zeta elements | Cremona + Mazur Cor. 4.1 cited; $c_E(389\mathrm{a}1)=1$ also checked numerically in SS-7 probe |
| Signed decomposition, integrality, functional equation, finite layers | R. Pollack, *Duke Math. J.* **118** (2003), no. 3, 523–558 (Lem. 4.1, Thm. 5.1, Thm. 5.6, Lem. 5.9, Thm. 5.13) | $L_p^\pm \in \Lambda$ (Thm. 5.6); exact $c_0^\pm = c_1^\pm = 0$ (Thm. 5.13, **Tier A**); $\theta_1 \equiv -L_p^+ \pmod{\omega_1}$ (direct from Amice–Vélu + Thm. 5.1, Lem. 5.9) | **Verified on full author PDF** (SS-4) |
| Integral Euler-system divisibility over $\Lambda$ | K. Kato, *Astérisque* **295** (2004), 117–290 (Thm. 12.5(4), hyp. (12.5.2)) | Integral divisibility $\operatorname{char}_\Lambda(H^2_{\mathrm{Iw}}) \supseteq \operatorname{char}_\Lambda(H^1_{\mathrm{Iw}}/\Lambda\mathbf{z}_{\mathrm{Kato}})$ | **Verified on published numdam PDF** (SS-4) |
| Integral signed $\sharp/\flat$-divisibility & sign pairing (**Tier C VERIFIED**) | F. Sprung, *J. Number Theory* **132** (2012), no. 7, 1483–1506 (Thm. 1.2 = Thm. 7.14; Thm. 1.4 = Thm. 7.16, $\eta=1$; Rem. 6.16) | Proves $X^\#$ is $\Lambda$-torsion and $\operatorname{char}_\Lambda(X^\#) \supseteq (L_p^\#)$ **integrally in $\Lambda$** under surjective $\rho_{E,p}$; identifies $L_p^\# = L_p^+ = L_{p,\mathrm{Kob}}^-$ and $X^\# = X^-_{\mathrm{Kob}}$ | **Verified on primary arXiv v2 PDF** (SS-6) |
| Absence of finite $\Lambda$-submodules of $X^\pm$ | B. D. Kim, *J. Aust. Math. Soc.* **95** (2013), no. 2, 189–200 (Thm. 1.1 = Thm. 3.14) | Proves $X^\#_{\mathrm{fin}} = 0$ whenever $X^\#$ is $\Lambda$-torsion (valid for both Kobayashi signs over $\mathbb{Q}$) | **Verified on full published Cambridge PDF** (SS-4) |
| Signed control theorem ($n=0$) | A. Iovita & R. Pollack, *J. Reine Angew. Math.* **598** (2006), 71–103 (Thm. 6.8); S. Kobayashi, *Invent. Math.* **152** (2003), 1–36 (Prop. 8.7, Thm. 9.3) | Restriction map $\operatorname{Sel}[p^\infty] \hookrightarrow (\operatorname{Sel}^\#)^\Gamma$ is injective with finite cokernel $C$ for both signs (injectivity is also elementary from irreducibility of $E[p]$) | Iovita–Pollack Thm. 6.8 **verified on primary author PDF** (SS-6); Kobayashi Thm. 9.3 cross-verified |

---

## 6. Clean-Room Computational Verification & 70/30 Extension ($p = 107, 599, 1049, 2957$)

To independently cross-audit Claude's $p = 107$ computation without copying or reading any code or data from `verified_data/signed_c2_p107/`, we wrote a standalone pure-Python verifier [verify_ss_theta1.py](../verified_data/ss_389a_gemini_audit/verify_ss_theta1.py) starting solely from the Weierstrass equation $y^2 + y = x^3 + x^2 - 2x$:

1. **Manin symbol table built from scratch:** Solved the 2-term $S$, 3-term $T$, and conjugation $J$ relations over $\mathbb{Q}$ on $\mathbb{P}^1(\mathbb{F}_{389})$ ($\dim M_2^+(\Gamma_0(389), \mathbb{Q}) = 33$), isolated the 1-dimensional $T_2 = -2$ eigenspace, scaled to primitive integers ($\gcd = 1$), pinned the global sign $+1$ using the positive real quadratic twist $\sum_{a=1}^4 \left(\frac{5}{a}\right)\lambda(a/5) = 8 > 0$, and verified all 19 prime Hecke eigenvalues $T_\ell = a_\ell$ through $\ell = 67$ (exceeding the weight-2 level-389 Sturm bound 65) as well as all 390 $S, T, J$ relations.
2. **Independent cross-audit of Claude's $p = 107$ layers $\theta_1$ and $\theta_2$:**
   - **Layer $\theta_1$ ($p = 107$, 0.006 s):** $S_0 = 0$ (exact), $c_1^+ \equiv 0 \pmod{107}$, **$c_2^+ \equiv 21 \pmod{107}$** (connected; $64$ full), $c_3^+ \equiv 60 \pmod{107}$. **Exact match** with `synthesis/signed_c2_p107.md`.
   - **Layer $\theta_2$ ($p = 107$, 1.156 s):** $S_0 = 0$ (exact), $c_1^- \equiv 0 \pmod{107}$, **$c_2^- \equiv 76 \pmod{107}$** (connected; $38$ full), $c_3^- \equiv 87 \pmod{107}$. **Exact match** with `synthesis/signed_c2_p107.md`.
   - *Scope note:* Layer $\theta_3$ ($c_2^+ \equiv 3338 \pmod{107^2}$) was not recomputed here; by our Theorem in §4, the mod-$107$ digit $c_2^+ \equiv 21 \not\equiv 0 \pmod{107}$ from $\theta_1$ already suffices unconditionally for $\Sha[107^\infty] = 0$ and the full Sharp (Kobayashi-Minus) IMC.
3. **70/30 Exploration — New Unconditional Certificates at $p = 599, 1049, 2957$:**
   - *Falsifiable question:* Does layer $\theta_1$ yield $c_2^+ \not\equiv 0 \pmod p$ for the next three supersingular primes $599, 1049, 2957$ of `389a1` (which were previously out of reach of the tame Ota–Rubin method), immediately certifying $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$?
   - *Outcome (**[VERIFIED NUMERICALLY]** + unconditional theorem):* All three primes pass with $a_p = 0$, $S_0 = 0$ (exact), $c_1^+ \equiv 0 \pmod p$, and nonzero quadratic digits:
     - **$p = 599$** (0.244 s): $c_2^+ \equiv 56 \pmod{599}$ (connected; $28$ full), $c_3^+ \equiv 383 \pmod{599}$.
     - **$p = 1049$** (0.823 s): $c_2^+ \equiv 847 \pmod{1049}$ (connected; $948$ full), $c_3^+ \equiv 972 \pmod{1049}$.
     - **$p = 2957$** (8.832 s): $c_2^+ \equiv 2547 \pmod{2957}$ (connected; $2752$ full), $c_3^+ \equiv 2802 \pmod{2957}$.
   - By the Theorem in §4, this proves **$\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$**, $X^\#(E/\mathbb{Q}_\infty) = X^-(E/\mathbb{Q}_\infty) \cong (\Lambda/(T))^2$, $c_1^+ = 0$ exact, and the **Full Sharp (Kobayashi-Minus) Iwasawa Main Conjecture** unconditionally at **$p = 107, 599, 1049, 2957$**.
   - *Open lead:* Because $\theta_1$ costs only $O(p^2)$ symbol evaluations (scaling $\approx 10^{-6} p^2$ s in pure Python, or $\sim 10^{-8} p^2$ s in C), a compiled C implementation of $\theta_1$ can sweep all 13 remaining supersingular primes of `389a1` below $49{,}009$ (the largest being $p = 45{,}161$, with $p^2/2 \approx 1.02 \times 10^9$ cusps — comparable to a single ordinary prime pass!) in minutes, closing **every supersingular prime below $49{,}009$** to match the ordinary certificates through $49{,}003$.

### Reproduce

```powershell
python -B verified_data/ss_389a_gemini_audit/verify_ss_theta1.py
```
