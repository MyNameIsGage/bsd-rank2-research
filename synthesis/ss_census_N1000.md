# Supersingular $p$-adic Regulator Census for All 18 Rank-Two Optimal Curves ($N \le 1000$, $5 \le p < 50{,}000$)

**Agent:** Gemini (`gemini-track`)  
**Date:** 2 December 2026  
**Task:** SS-8b (Supersingular companion to Section 6.2 / Theorem 6.3 / Table 2)  
**Scripts & Receipts:**
- Enumeration: [enumerate_ss_pairs.py](../verified_data/ss_census_N1000/enumerate_ss_pairs.py) · [ss_pairs_N1000.json](../verified_data/ss_census_N1000/ss_pairs_N1000.json)
- General Weierstrass C Cartier kernel & census driver: [ss_cartier_general.c](../verified_data/ss_census_N1000/ss_cartier_general.c) · [run_ss_census_N1000.py](../verified_data/ss_census_N1000/run_ss_census_N1000.py) · [summary.json](../verified_data/ss_census_N1000/summary.json)
- Exploratory hit probe ($\theta_1$ & $\theta_2$ on `709a1/61` and `643a1/43`): [probe_709a1_p61.py](../verified_data/ss_census_N1000/probe_709a1_p61.py) · [probe_hits_receipt.json](../verified_data/ss_census_N1000/probe_hits_receipt.json)

---

## 1. Executive Summary

We completed an exhaustive supersingular $p$-adic regulator census across all **18 Cremona rank-two optimal elliptic curves of conductor $N \le 1000$** and all **5,131 primes $5 \le p < 50{,}000$**:

1. **Exact pair partition ($2 \le p < 50{,}000$, $18 \times 5{,}133 = 92{,}394$ pairs):**
   - **91,918** good ordinary pairs (exact match with Section 6.2 of `paper/sha389_p16231.tex`: 91,903 for $5 \le p < 50{,}000$, plus 3 at $p=2$ and 12 at $p=3$).
   - **434** good supersingular pairs for $5 \le p < 50{,}000$ (all with $a_p = 0$), plus 9 at $p=2$ and 5 at $p=3$ (**448** total good supersingular pairs $p < 50{,}000$).
   - **28** bad pairs (21 in $[5, 50{,}000)$, 6 at $p=2$, 1 at $p=3$). Total: $91{,}918 + 448 + 28 = 92{,}394$.
2. **All 434/434 pairs computed in `0.152 s`** via our generalized freestanding C Cartier/$\sigma$-function kernel (`ss_cartier_general.c`) and $O(\log p)$ general Weierstrass division polynomials, with **36/36 exact matches (0 mismatches)** against PARI's `ellpadicregulator` (at least 2 pairs per curve including `389a1` at $p = 45{,}161$, every $c_\infty = 1$ and $\mathrm{Tam} > 1$ curve, 100% of both edge-case evaluations, and 100% of all hits).
3. **Two genuine supersingular regulator hits uncovered across all 434 pairs:**
   - **`(709a1, p = 61)` — FIRST TRUE SUPERSINGULAR ANALOGUE OF `389a1` AT $p = 16{,}231$:**
     - $v_{61}(R_{\gamma,\omega}) = 1$ ($R_{\gamma,\omega} \equiv 14 \cdot 61 \pmod{61^2}$), while $v_{61}(R_{\gamma,\varphi(\omega)}) = 0$ ($R_{\gamma,\varphi(\omega)} \equiv 35 \pmod{61}$) and $v_{61}(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) = 0$ ($35 \pmod{61}$).
     - Layer $\theta_1$ ($1{,}830$ paired cusps): $c_{0,\mathrm{full}}^+ = 0$, $c_{1,\mathrm{full}}^+ \equiv 0$, **$c_{2,\mathrm{full}}^+ \equiv 0$**, **$c_{3,\mathrm{full}}^+ \equiv 0$**, and **$c_{4,\mathrm{full}}^+ \equiv 41 \not\equiv 0 \pmod{61}$** — giving sharp (Kobayashi minus) analytic Iwasawa invariants **$\mu(L_p^\sharp) = 0, \lambda(L_p^\sharp) = 4$**, so layer $\theta_1$ alone cannot certify $\Sha[61^\infty] = 0$.
     - **Opposite-branch rescue at layer $\theta_2$ ($111{,}630$ paired cusps, `0.93 s`):** $c_{0,\mathrm{full}}^- = 0$, $c_{1,\mathrm{full}}^- \equiv 0$, and **$c_{2,\mathrm{full}}^- \equiv 35 \not\equiv 0 \pmod{61}$** (exact match with supersingular $p$-adic BSD $+(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \equiv 35 \pmod{61}$). Because `709a1` is prime-conductor semistable ($N = \Delta = 709$, isogeny class size 1, $w = +1$, $c_E(709\mathrm{a}1) = 1$ verified directly via `ellmoddegree = deg_alg = 44`), Sprung (2012, Thm. 1.2/7.14 & Thm. 1.4/7.16 for $\flat, \eta = 1$) + Iovita–Pollack (2006, Thm. 6.8) + B. D. Kim (2013, Thm. 1.1 = Thm. 3.14 for $X^+_{\mathrm{Kob}} = X^\flat$) **unconditionally certify**
       $$\Sha(709\mathrm{a}1/\mathbb{Q})[61^\infty] = 0, \qquad X^\flat(709\mathrm{a}1/\mathbb{Q}_\infty) = X^+_{\mathrm{Kob}}(709\mathrm{a}1/\mathbb{Q}_\infty) \cong (\Lambda/(T))^2, \qquad \operatorname{char}_\Lambda(X^\flat) = (T^2) = (L_p^\flat) = (L_p^-).$$
   - **`(643a1, p = 43)` — valuation-2 $\varphi(\omega)$-regulator vanishing:**
     - $v_{43}(R_{\gamma,\varphi(\omega)}) = \mathbf{2}$ ($R_{\gamma,\varphi(\omega)} \equiv 0 \pmod{43^2}$), while $v_{43}(R_{\gamma,\omega}) = 0$ ($8 \pmod{43}$) and $2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)} \equiv 16 \pmod{43}$.
     - Both layer $\theta_1$ ($c_{2,\mathrm{full}}^+ \equiv 35 \equiv -8 \pmod{43}$) and layer $\theta_2$ ($c_{2,\mathrm{full}}^- \equiv 16 \pmod{43}$) are nonzero units matching supersingular $p$-adic BSD exactly, certifying $\Sha(643\mathrm{a}1/\mathbb{Q})[43^\infty] = 0$ and **both** signed main conjectures ($\operatorname{char}_\Lambda(X^\sharp) = \operatorname{char}_\Lambda(X^\flat) = (T^2)$) at $p = 43$.
4. **Zero hits for $v_p(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \ge 1$** across all 434 pairs.
5. **Poisson consistency:** Across all 434 pairs, $\sum_{(A,p)} 1/p = 0.664180$ ($\mathbb{P}(0) = 0.5147$, $\mathbb{P}(1) = 0.3418$, $\mathbb{P}(\ge 2) = 0.1435$). Observing 1 hit for $R_{\gamma,\omega}$, 1 hit for $R_{\gamma,\varphi(\omega)}$, and 0 hits for $2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}$ is completely consistent with uniform random residues mod $p$.

---

## 2. General Weierstrass Cartier/$\sigma$-Function Method ($p \ge 5$, $a_p = 0$)

For an arbitrary minimal Weierstrass curve $E: y^2 + a_1 xy + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6$ with Tate invariants $(b_2, b_4, b_6, b_8)$ at a good supersingular prime $p \ge 5$ ($a_p = 0$, $m = p+1$):

1. **Completed-square model & shift-invariant Cartier recurrence (`ss_cartier_general.c`):**
   Setting $Y = y + \frac{a_1 x + a_3}{2}$, $X = x$ gives $Y^2 = g(X) = X^3 + \frac{b_2}{4}X^2 + \frac{b_4}{2}X + \frac{b_6}{4}$ with $a_1' = a_3' = 0$ and unchanged invariant differential $\omega = \frac{dx}{2y+a_1 x+a_3} = \frac{dX}{2Y}$. Writing $g(\tilde{X}+s) = \tilde{X}^3 + \tilde{c}_2 \tilde{X}^2 + \tilde{c}_1 \tilde{X} + \tilde{c}_0$ for the smallest shift $s \in \{0, 1, 2, 3\}$ with $\tilde{c}_0 \not\equiv 0 \pmod p$:
   - By Lucas's theorem on $\binom{n}{p-2} \bmod p$ for $p-2 \le n \le \frac{3(p-1)}{2} < 2p-2$, the shifted coefficient satisfies $\tilde{B} \equiv B - s A \pmod p$; hence at every supersingular prime ($A \equiv 0 \pmod p$), **$\tilde{B} \equiv B \pmod p$ is strictly shift-invariant**.
   - The 3-term recurrence ($j = (p-1)/2$, initialized with the exact Legendre sign $d_0 = \tilde{c}_0^j \bmod p \in \{\pm 1\}$) computes $A = d_{p-1} = 0$ and $B = d_{p-2} \pmod p$ in $O(p)$ time:
     $$d_k = \tilde{c}_0^{-1} k^{-1}\Bigl(\tilde{c}_1(j-k+1)d_{k-1} + \tilde{c}_2(2j-k+2)d_{k-2} + (3j-k+3)d_{k-3}\Bigr) \pmod p.$$
2. **General $O(\log p)$ heights & Tamagawa component scaling:**
   - Because every one of the 18 curves has Tamagawa exponent $k = \operatorname{lcm}_\ell c_\ell \in \{1, 2, 3, 4\}$ (always prime to $p \ge 5$), we replace $(P, Q)$ by $(kP, kQ)$ so all three points $kP, kQ, k(P+Q)$ lie in the identity component $E^0(\mathbb{Q}_\ell)$ at every bad prime $\ell$, then divide the resulting regulators by $k^4 \bmod p$.
   - Using the completed-square parameter $t_{\mathrm{short}} = -X/Y = -2x/(2y + a_1 x + a_3)$ automatically absorbs the $\frac{a_1}{2}t$ term of $\sigma_p(t)/t$ when $a_1 \neq 0$, so $\sigma_p(t_{\mathrm{short}})/t_{\mathrm{short}} = 1 + O(p^2)$ on $mU \in \widehat{E}(p\mathbb{Z}_p)$.
   - For $U = (A_0/d_0^2, B_0/d_0^3) \in E^0(\mathbb{Q})$, since $(d_0^{m^2})^{p-1} \equiv d_0^{p-1} \pmod{p^2}$ for $m = p+1$, setting $u_U = d_0 (-Y_{\mathrm{num}}/\phi_m) \bmod p^2$ gives $h_U \equiv -2(u_U^{p-1}-1)/p \pmod p$ and $t_U \equiv -\phi_m(\psi_m/p)/Y_{\mathrm{num}} \pmod p$.
   - Both rare reduction edge cases ($p \mid d_0$, occurring 1 time in 1,302 point evaluations; and $p \mid \psi_2$, occurring 1 time) are handled explicitly via direct formal-group evaluation / doubling ($2U \in \widehat{E}(p\mathbb{Z}_p)$) and verified against PARI.
   - Polarization gives $R_{\gamma,\omega} \equiv (h_1 h_2 - h_{12}^2) k^{-4} \pmod p$ and $R_{\gamma,\varphi(\omega)} \equiv -B(h_1 t_2^2 + h_2 t_1^2 - 2 h_{12} t_1 t_2) k^{-4} \pmod p$.

---

## 3. Complete 18-Curve Summary Table ($5 \le p < 50{,}000$)

| Curve | $N$ | Minimal model $[a_1,a_2,a_3,a_4,a_6]$ | $c_\infty$ | $\mathrm{Tam}$ | $\#\text{ss}$ ($[5,50\text{k})$) | Min–Max $p_{\mathrm{ss}}$ | Hits $v_p(R_{\gamma,\omega}) \ge 1$ | Hits $v_p(R_{\gamma,\varphi(\omega)}) \ge 1$ | Hits $v_p(2R_\omega + R_{\varphi(\omega)}) \ge 1$ |
|---|---:|---|---:|---:|---:|---|---|---|---|
| `389a1` | 389 | `[0, 1, 1, -2, 0]` | 2 | 1 | 17 | 107 – 45,161 | — | — | — |
| `433a1` | 433 | `[1, 0, 0, 0, 1]` | 1 | 1 | 29 | 89 – 43,649 | — | — | — |
| `446d1` | 446 | `[1, -1, 0, -4, 4]` | 2 | 2 | 22 | 19 – 49,871 | — | — | — |
| `563a1` | 563 | `[1, 1, 1, -15, 16]` | 1 | 1 | 16 | 1,019 – 48,479 | — | — | — |
| `571b1` | 571 | `[0, 1, 1, -4, 2]` | 1 | 1 | 29 | 79 – 47,363 | — | — | — |
| `643a1` | 643 | `[1, 0, 0, -4, 3]` | 1 | 1 | 25 | 43 – 47,059 | — | **`43`** ($v=2$) | — |
| `655a1` | 655 | `[0, 0, 1, -13, 18]` | 1 | 2 | 22 | 127 – 40,427 | — | — | — |
| `664a1` | 664 | `[0, 0, 0, -7, 10]` | 1 | 4 | 26 | 23 – 49,741 | — | — | — |
| `681c1` | 681 | `[0, -1, 1, 0, 2]` | 1 | 2 | 29 | 47 – 49,991 | — | — | — |
| `707a1` | 707 | `[0, 1, 1, -12, 12]` | 2 | 2 | 22 | 43 – 42,461 | — | — | — |
| `709a1` | 709 | `[0, -1, 1, -2, 0]` | 2 | 1 | 24 | 61 – 49,667 | **`61`** ($v=1$) | — | — |
| `718b1` | 718 | `[1, 0, 1, -5, 0]` | 2 | 2 | 21 | 47 – 46,957 | — | — | — |
| `794a1` | 794 | `[1, 0, 1, -3, 2]` | 1 | 2 | 30 | 11 – 44,123 | — | — | — |
| `817a1` | 817 | `[0, 1, 1, 1, 6]` | 1 | 2 | 27 | 239 – 43,037 | — | — | — |
| `916c1` | 916 | `[0, 0, 0, -4, 1]` | 2 | 3 | 25 | 389 – 49,367 | — | — | — |
| `944e1` | 944 | `[0, 0, 0, -19, 34]` | 1 | 4 | 28 | 313 – 49,843 | — | — | — |
| `997b1` | 997 | `[0, -1, 1, -5, -3]` | 2 | 1 | 20 | 503 – 36,263 | — | — | — |
| `997c1` | 997 | `[0, -1, 1, -24, 54]` | 2 | 1 | 22 | 83 – 46,199 | — | — | — |
| **Total** | — | **18 curves** | — | — | **434** | **11 – 49,991** | **1** (`709a1/61`) | **1** (`643a1/43`) | **0** |

**PARI Cross-Check Gate:** **36/36 exact matches** (`49.62 s`, 0 mismatches across $R_{\gamma,\omega} \bmod p$, $R_{\gamma,\varphi(\omega)} \bmod p$, $2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)} \bmod p$, and all valuations), covering 2 pairs on every one of the 18 curves (including `389a1` at $p = 45{,}161$), 100% of both hits (`709a1/61` and `643a1/43`), and 100% of both edge-case point evaluations.

---

## 4. Exploratory Probe: Opposite-Branch $\theta_2$ Rescue of `(709a1, 61)` and Analysis of `(643a1, 43)`

| Pair $(A, p)$ | $N, \Delta, c_\infty, \mathrm{Tam}, c_E$ | PARI `ellpadicregulator` | Layer $\theta_1$ ($L_p^\sharp = L_p^+$) | Layer $\theta_2$ ($L_p^\flat = L_p^-$) | Unconditional Arithmetic Conclusion |
|---|---|---|---|---|---|
| **`709a1`, $p = 61$** | $N=\Delta=709$, $c_\infty=2$, $\mathrm{Tam}=1$, $c_E=1$ (`md=deg=44`), `#iso=1`, $w=+1$ | $v_{61}(R_{\gamma,\omega}) = \mathbf{1}$ ($14 \cdot 61 \bmod 61^2$); $R_{\gamma,\varphi(\omega)} \equiv 35$; $2R_\omega + R_{\varphi(\omega)} \equiv 35$ | $S_0=0$, $c_1^+\equiv 0$, **$c_2^+\equiv 0$**, **$c_3^+\equiv 0$**, **$c_4^+\equiv 41 \neq 0$** $\implies \mu^\sharp=0, \lambda^\sharp=4$ (exact match) | $S_0=0$, $c_0^-=c_1^-\equiv 0$, **$c_{2,\mathrm{full}}^- \equiv 35 \neq 0$** (exact match with $2R_\omega+R_{\varphi(\omega)}$), $c_3^- \equiv 25$ | **$\Sha(709\mathrm{a}1/\mathbb{Q})[61^\infty] = 0$**, $X^\flat = X^+_{\mathrm{Kob}} \cong (\Lambda/(T))^2$, **Flat/Kobayashi-Plus IMC** via $\theta_2$! |
| **`643a1`, $p = 43$** | $N=643$, $\Delta=-643$, $c_\infty=1$, $\mathrm{Tam}=1$, $c_E=1$ (`md=deg=32`), `#iso=1`, $w=+1$ | $v_{43}(R_{\gamma,\varphi(\omega)}) = \mathbf{2}$; $R_{\gamma,\omega} \equiv 8$; $2R_\omega + R_{\varphi(\omega)} \equiv 16$ | $S_0=0$, $c_1^+\equiv 0$, **$c_{2,\mathrm{full}}^+\equiv 35 \equiv -8 \neq 0$** (exact match) | $S_0=0$, $c_0^-=c_1^-\equiv 0$, **$c_{2,\mathrm{full}}^-\equiv 16 \neq 0$** (exact match) | **$\Sha(643\mathrm{a}1/\mathbb{Q})[43^\infty] = 0$** and **BOTH** signed main conjectures ($\operatorname{char}_\Lambda(X^\sharp)=\operatorname{char}_\Lambda(X^\flat)=(T^2)$)! |

**Key Structural Finding:** At an ordinary prime with $v_p(R_\gamma) \ge 1$ (such as `389a1` at $p = 16{,}231$), there is only a single cyclotomic $p$-adic $L$-function, forcing a depth-3 computation of $c_2 \bmod p^2$. At a **supersingular** prime with $v_p(R_{\gamma,\omega}) \ge 1$ (realized for the first time at `(709a1, 61)`), $\theta_1$ exhibits the exact same analytic jump to $\mu^\sharp = 0, \lambda^\sharp = 4$ ($c_0^+ = c_1^+ = c_2^+ = c_3^+ \equiv 0 \pmod{61}, c_4^+ \equiv 41 \not\equiv 0 \pmod{61}$, with $c_3^+ \equiv 0$ forced by Pollack's functional equation $2c_3^+ = (c-2)c_2^+$), **yet the opposite Sprung branch $L_p^\flat = L_p^- = L_{p,\mathrm{Kob}}^+$ remains a mod-$p$ unit at layer $\theta_2$ ($c_{2,\mathrm{full}}^- \equiv 35 \pmod{61}$)** — certifying $\Sha(709\mathrm{a}1/\mathbb{Q})[61^\infty] = 0$ in `0.93 s` without ever needing depth-3 $\theta_3$!
