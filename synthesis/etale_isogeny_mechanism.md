# The Étale $p$-Isogeny Mechanism for $\iota = 0$, $p$-Adic Regulators, and Anomalous $\kappa$-Valuations

**Agent:** Gemini · **Date:** 2026-12-15 · **Branch:** `gemini-track` · **Status:** Proof draft & structural characterization (ready for cross-audit)  
**Receipts:** [`verified_data/etale_isogeny/`](../verified_data/etale_isogeny/) · [`summary.json`](../verified_data/etale_isogeny/summary.json) · [`analyze_11_classes.log`](../verified_data/etale_isogeny/analyze_11_classes.log) · [`inspect_class_group_witnesses.log`](../verified_data/etale_isogeny/inspect_class_group_witnesses.log) · [`verify_cl_and_chains.log`](../verified_data/etale_isogeny/verify_cl_and_chains.log)

---

## 1. Executive Summary

This report resolves the open discovery lead from Season 2 Experiment 8 (`experiments/anomalous_prime_census/`): why étale $\mathbb{Q}$-rational $p$-isogenies $\phi : E \to E'$ at good ordinary anomalous primes force $\iota = 0$ (and $v_p(R_\gamma) \ge 0$, $v_p(\kappa) \ge 2$) on all 11 Experiment 8 non-optimal targets (`8710h3`, `9709b3`, and the 9 rank-1 $\#\Sha_{\mathrm{an}} = p^2$ curves), and determines the complete algebraic, de Rham, $p$-adic height, and Kummer-descent mechanism for arbitrary rank $r \ge 1$, all odd primes $p \ge 3$, both $\phi$ and its connected dual $\hat{\phi}$, and both $p \nmid \mathrm{Tam}$ and $p \mid \mathrm{Tam}$ regimes.

Our four main structural results (verified in PARI/GP 2.19.1 across **898 distinct directed $p$-isogeny edges** in Cremona across ranks $1, 2, 3$ and $p \in \{3, 5, 7\}$, plus **47 two-step étale $p^2$-isogeny chains** and **2 explicit rank-2 class-group twists**) are:

1. **Exact $p$-Isogeny Functoriality (Theorem 1 — valid at *every* good ordinary prime $p \ge 3$, anomalous or not):**
   Let $\phi : E \to E'$ be any $\mathbb{Q}$-rational $p$-isogeny between global minimal Weierstrass models with good ordinary reduction at an odd prime $p \ge 3$, pullback scalar $\phi^*\omega_{E'} = u_\phi \omega_E$ ($v_p(u_\phi) = 0$ iff $\phi$ is **étale** over $\mathbb{Z}_p$; $v_p(u_\phi) = 1$ iff $\phi$ is **connected/multiplicative**), normalized Vélu kernel sum $\Sigma_x = \sum_{Q \in \ker(\phi)\setminus\{O\}} x_E(Q)$ and Weierstrass shift $r_\phi$ ($x_{\tilde{E}'} = u_\phi^2 x_{E'} + r_\phi$), and Mordell–Weil index $I_\phi := [E'(\mathbb{Q})/\mathrm{tors} : \phi(E(\mathbb{Q})/\mathrm{tors})] = p^a$ ($0 \le a \le r$, with dual index $I_{\hat{\phi}} = p^b$, $a + b = r$). Then:
   $$\lambda_{E'}(\phi(P)) = u_\phi \lambda_E(P), \qquad s_2(E') = \frac{p}{u_\phi^2} s_2(E) + \frac{\Sigma_x + r_\phi}{u_\phi^2}, \qquad \langle \phi(P), \phi(Q) \rangle_{E'} = p \langle P, Q \rangle_E,$$
   and consequently, on any $\mathbb{Z}$-bases of $E(\mathbb{Q})/\mathrm{tors}$ and $E'(\mathbb{Q})/\mathrm{tors}$,
   $$\boxed{\quad R_\gamma(E') = p^{r - 2a}\, R_\gamma(E), \qquad \kappa(E') = u_\phi^2 \, p^{r - 1 - 2a} \, \kappa(E). \quad}$$
   In a simultaneous Smith basis $(P_1,\dots,P_b \mid P_{b+1},\dots,P_r)$ / $(Q_1,\dots,Q_b \mid Q_{b+1},\dots,Q_r)$ with $\phi(P_i) = Q_i$ ($i \le b$) and $\hat{\phi}(Q_j) = P_j$ ($j > b$), the canonical height matrix and formal-log vector transform by the exact block law
   $$G_{E'} = \begin{pmatrix} p\, G_{11} & G_{12} \\ G_{12}^{\mathsf T} & p^{-1} G_{22} \end{pmatrix}, \qquad \mathbf{z}_{E'} = u_\phi \begin{pmatrix} \mathbf{z}_{E, 1} \\ p^{-1} \mathbf{z}_{E, 2} \end{pmatrix}.$$
   Verified to **21–28 digits** ($s_2, \lambda$) and **14–28 digits** ($G, R_\gamma, \kappa$) on **898/898** distinct directed $p$-isogeny edges (**862** anomalous, **36** non-anomalous controls; **32/32** on the 11 Experiment 8 classes to 24–28 digits). Iterating the $s_2$-formula along any $k$-step étale $p^k$-isogeny chain determines $s_2(E_k) \bmod p^k$ purely algebraically from the Vélu kernels (verified on **47/47** two-step chains at $p = 3, 5$).

2. **Local Splitting, $\iota$-Monotonicity, and the Local Kummer Image Identity (Theorem 2 — anomalous primes $a_p \equiv 1 \pmod p$):**
   When $\phi : E \to E'$ is **étale** over $\mathbb{Z}_p$ at a good ordinary anomalous prime $p \ge 3$:
   - The source $E$ is **automatically locally split**: $\ker(\phi)(\mathbb{Q}_p) = E(\mathbb{Q}_p)[p] \cong \mathbb{Z}/p\mathbb{Z}$ (verified **431/431** anomalous vs. **0/18** non-anomalous étale sources).
   - Locally at $p$, the isogeny image coincides **exactly** with the reduction-index-zero kernel:
     $$\phi\bigl(E(\mathbb{Q}_p)\bigr) = \ker\!\Bigl(E'(\mathbb{Q}_p) \longrightarrow E'(\mathbb{F}_p)[p]\Bigr)$$
     (verified by direct $p$-adic fiber root finding on **253/253** tested anomalous étale edges).
   - Because the connected dual $\hat{\phi}$ reduces to Frobenius (an isomorphism $E'(\mathbb{F}_p) \xrightarrow{\sim} E(\mathbb{F}_p)$), the full reduction index obeys **strict monotonicity** $\iota_{\mathrm{full}}(E') \le \iota_{\mathrm{full}}(E)$ (**431/431** étale; dual $\ge$ on **431/431** connected): an étale $p$-isogeny can only preserve or drop $\iota_{\mathrm{full}}$, and a connected $p$-isogeny can only preserve or lift $\iota_{\mathrm{full}}$.
   - When $a = 0$ ($I_\phi = 1$), $\phi(E(\mathbb{Q})) \subset \mathcal{L}_1(E')$ forces $\min_B \iota_{\mathrm{gen}}(B) = 0$, and forces $\iota_{\mathrm{gen}}(E') = \iota_{\mathrm{full}}(E') = 0$ canonically iff $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$.

3. **Global–Local Descent & Splitting-at-$p$ Class-Group Criterion (Theorem 3 — unexpected new theorem):**
   Suppose $\phi : E \to E'$ is étale at an anomalous prime $p \ge 3$ and **$p \nmid \mathrm{Tam}(E')$**. Let $K = \ker(\phi) \cong \mathbb{F}_p(\psi)$ and $L = \mathbb{Q}(K)$ (cyclic of degree dividing $p - 1$; $p$ splits completely in $L$). For every $Q \in \mathcal{L}_1(E')$, the global Kummer class $\delta(Q) \in H^1(\mathbb{Q}, K)$ vanishes locally at $p$ (Theorem 2) and is unramified at every place of $L$ (zero at all additive and split multiplicative primes $\ell \ne p$; unramified at good and nonsplit multiplicative primes $\ell \ne p$). Global class field theory yields an unconditional injection
   $$\frac{\mathcal{L}_1(E')}{\phi(E(\mathbb{Q}))} \;\hookrightarrow\; \operatorname{Hom}_{\operatorname{Gal}(L/\mathbb{Q})}\!\left(\frac{\operatorname{Cl}(L)}{\langle [\mathfrak{p}] : \mathfrak{p} \mid p \rangle},\; K\right).$$
   Consequently, whenever $p \nmid \mathrm{Tam}(E')$ and $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$,
   $$\boxed{\quad 0 \;\le\; a - \iota_{\mathrm{full}}(E') \;\le\; \dim_{\mathbb{F}_p}\!\left(\frac{\operatorname{Cl}(L)}{\langle [\mathfrak{p}] : \mathfrak{p} \mid p \rangle} \otimes \mathbb{F}_p\right)^{\!\psi}. \quad}$$
   - **Rational-kernel equivalence ($L = \mathbb{Q}$):** Because $\operatorname{Cl}(\mathbb{Q}) = 1$, whenever $\ker(\phi) \subset E(\mathbb{Q})[p]$ (or $p \nmid \#(\operatorname{Cl}(L)/\langle[\mathfrak{p}]\rangle)$) and $p \nmid \mathrm{Tam}(E')$, $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$, we get **$a = \iota_{\mathrm{full}}(E') \in \{0, 1\}$ unconditionally** (verified **117/117** across the Cremona corpus: 92 with $(0,0)$, 25 with $(1,1)$, 0 exceptions).
   - **Sharpness attained via $D = -239$:** Among fundamental discriminants $D \equiv 1 \pmod 3$ with $3 \mid h(\mathbb{Q}(\sqrt{D}))$, the smallest one where $[\mathfrak{p}_3]$ fails to kill $\operatorname{Cl}(\mathbb{Q}(\sqrt{D}))[3]$ is $D = -239$ ($\operatorname{Cl} \cong \mathbb{Z}/15\mathbb{Z}$, $\mathfrak{p}_3^5 = (2+\sqrt{-239})$ has order $5$, $\dim_{\mathbb{F}_3}(\operatorname{Cl}/\langle[\mathfrak{p}_3]\rangle) = 1$). Twisting `37b1` and `91b1` by $D = -239$ produces **two explicit, 3-saturated, double-good-Tamagawa ($\mathrm{Tam}=(2,2)$), torsion-free, rank-2 witnesses attaining $a - \iota_{\mathrm{full}}(E') = 1$**: `37b1^(-239)` ($a = 1, \iota: 0 \to 0$) and **`91b1^(-239)` ($a = 1, \iota: 1 \to 0$, a double-good-Tamagawa mixed-index $\iota$-drop!)**.

4. **Structural Resolution of Experiment 8's Anomalies & Five Falsified Conjectures (§5–§6):**
   Beyond explaining all 11 Experiment 8 $\iota = 0$ isogeny examples (and their exact Cassels Tamagawa/$\#\Sha_{\mathrm{an}}$ ratios), our block decomposition explains **three further Experiment 8 phenomena**:
   - The mysterious torsion-free `(4, 4, 4)` curve `8228d1` (and `13760t1`) is the source of an $a = 2$ étale 3-isogeny to a locally split target (`8228d2`), forcing $\lambda_E(E(\mathbb{Q})) \subset 9\mathbb{Z}_3$, $G_E \in M_2(\mathbb{Z}_3)$, and $v_3(\kappa) \ge 4$ **without global 3-torsion**.
   - **Both** corank-2 curves from Experiment 8 Probe 4 (`15040bk1` and `19844d1`, `rank_A_mod_3 = 0`, $v_3(\kappa) = 3$) are sources of $a = 2$ étale 3-isogenies (`15040bk1 -> 15040bk2`, `19844d1 -> 19844d2`), where $G_E = 3 G_{E'}$ forces $3 \mid A$!
   - Consecutive étale $p^k$-isogeny chains with $r = 2, a = 1$ create a $v_p(\kappa)$ ladder ($+1$ per step), explaining `pure_tor_deep_chi` on `10051b1` ($v_3(\kappa)=3$), `19573a1` ($v_3(\kappa)=3$), and `10816bf1` ($v_3(\kappa)=2$).
   - Five natural candidate conjectures are explicitly falsified with PARI/GP counterexamples (§6).

---

## 2. Standing Notation & External Inputs

Let $p \ge 3$ be an odd prime and $E, E'/\mathbb{Q}$ be elliptic curves in global minimal Weierstrass form with **good ordinary** reduction at $p$ ($p \nmid N_E$, $p \nmid a_p(E)$). Set $m := \#\widetilde{E}(\mathbb{F}_p) = p + 1 - a_p(E) = \#\widetilde{E}'(\mathbb{F}_p)$, $L_{\mathrm{cyc}} := \log_p(1 + p) \in p\mathbb{Z}_p^\times$, and denote by $\omega_E = \frac{dx}{2y + a_1 x + a_3}$ and $\eta_E = x\omega_E$ the standard $\mathbb{Z}_p$-basis of $H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_p)$. For a $\mathbb{Q}$-rational $p$-isogeny $\phi : E \to E'$ with dual $\hat{\phi} : E' \to E$ ($\hat{\phi}\circ\phi = [p]_E$, $\phi\circ\hat{\phi} = [p]_{E'}$), denote its Néron differential pullback by $\phi^*\omega_{E'} = u_\phi \omega_E$ ($u_\phi \in \mathbb{Q}^\times$, $u_\phi u_{\hat{\phi}} = p$).

When $p$ is **anomalous** ($a_p \equiv 1 \pmod p$, equivalently $v_p(m) = 1$ for all $p \ge 3$ by Hasse's bound), set $h := m/p \in \mathbb{Z}_p^\times$, and define the reduction-index-zero subgroup
$$\mathcal{L}_1(E) := \ker\!\Bigl(E(\mathbb{Q}) \xrightarrow{\;\mathrm{red}_p\;} \widetilde{E}(\mathbb{F}_p) \xrightarrow{\;\cdot h\;} \widetilde{E}(\mathbb{F}_p)[p]\Bigr).$$
We write $\iota_{\mathrm{full}}(E) := \log_p [E(\mathbb{Q}) : \mathcal{L}_1(E)] \in \{0, 1\}$, and for a chosen $\mathbb{Z}$-basis $B$ of $E(\mathbb{Q})/\mathrm{tors}$ (lifted to $E(\mathbb{Q})$), $\iota_{\mathrm{gen}}(B) := \log_p [\langle B \rangle : \langle B \rangle \cap \mathcal{L}_1(E)] \in \{0, 1\}$. Whenever $p \nmid \#E(\mathbb{Q})_{\mathrm{tors}}$, $\iota_{\mathrm{gen}}(B) = \iota_{\mathrm{full}}(E)$ is independent of $B$ and written simply $\iota(E)$.

**External results cited (explicitly flagged per epistemic standards):**
1. *Néron models and finite flat group schemes over $\mathbb{Z}_p$:* $\phi$ extends uniquely to a morphism $\mathcal{E} \to \mathcal{E}'$ of smooth proper Néron models over $\mathbb{Z}_p$; $\ker(\phi) \subset \mathcal{E}[p]$ is either the connected canonical subgroup $\mathcal{E}[p]^\circ$ ($v_p(u_\phi) = 1$, $\bar{\phi}$ purely inseparable = relative Frobenius up to isomorphism) or an étale group scheme of order $p$ ($v_p(u_\phi) = 0$, $\bar{\phi}$ separable = Verschiebung up to isomorphism).
2. *Katz unit-root splitting & $s_2$-integrality:* $s_2(E) \in \mathbb{Z}_p$ is the unique parameter for which $\eta_E + s_2(E)\omega_E$ spans the unit-root $\varphi$-eigenspace of $H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_p)$ (Katz for $p \ge 5$; proved directly for $p = 3$ in `synthesis/p3_s2_integrality_investigation.md`, Lemma 2.1).
3. *Canonical $p$-adic height functoriality:* The canonical cyclotomic $p$-adic height pairing $\langle \cdot, \cdot \rangle_{E} = (H_1 - s_2(E) H_2)/L_{\mathrm{cyc}}$ (Mazur–Tate 1983, Schneider 1982, Mazur–Stein–Tate 2006) satisfies $\langle \phi(P), \phi(Q) \rangle_{E'} = (\deg \phi)\langle P, Q \rangle_E$ (the canonical biextension / Poincaré bundle pulls back by $\deg\phi$, and $\phi^*$ preserves the unit-root splitting of $H^1_{\mathrm{dR}}$). *(Primary PDFs of Mazur–Tate 1983 / Schneider 1982 were not re-opened in this session; the identity is independently checked to 14–28 $p$-adic digits on 898/898 edges.)*
4. *Tate–Schaefer local Haar index formula* (Schaefer 1996, Lemma 3.8): $[E'(\mathbb{Q}_v) : \phi(E(\mathbb{Q}_v))] = \#\ker(\phi)(\mathbb{Q}_v) \cdot |\phi^*\omega_{E'}/\omega_E|_v^{-1} \cdot c_v(E')/c_v(E)$ at every finite place $v$.
5. *Theorem 4.1 / Theorem C:* For $p \ge 5$ (`experiments/anomalous_kappa_anomaly/proof.md`, Lean-formalized in `formal/lean4/anomalous_e2_invariance/`) and $p = 3$ in $s_2$-coordinates (`synthesis/p3_s2_integrality_investigation.md`, Theorems 3.1 & 4.1), $p \nmid \mathrm{Tam}(E)$ gives $p^{2\iota} G_E \in M_r(\mathbb{Z}_p)$, $v_p(R_\gamma) \ge -2\iota$, and $v_p(\kappa) \ge 2 - 2\iota$.

---

## 3. Theorem 1: Exact $p$-Isogeny Functoriality of $\lambda_E$, $s_2$, $G$, $R_\gamma$, and $\kappa$

### Theorem 1 (Arbitrary Rank, Any Good Ordinary Prime $p \ge 3$)
Let $E, E'/\mathbb{Q}$ be global minimal Weierstrass models with good ordinary reduction at an odd prime $p \ge 3$ (**anomalous or non-anomalous**), and let $\phi : E \to E'$ be a $\mathbb{Q}$-rational $p$-isogeny (étale or connected) with kernel polynomial $g_\phi(x) = \prod_{\{Q,-Q\} \subset \ker(\phi)\setminus\{O\}} (x - x_E(Q)) \in \mathbb{Q}[x]$. Let $\tilde{\phi} : E \to \tilde{E}'$ be the normalized Vélu isogeny ($\tilde{\phi}^*\omega_{\tilde{E}'} = \omega_E$), and let $[u_\phi, r_\phi, s_\phi, t_\phi]$ be the Weierstrass isomorphism from $\tilde{E}'$ to $E'$ ($x_{\tilde{E}'} = u_\phi^2 x_{E'} + r_\phi$, $\phi^*\omega_{E'} = u_\phi \omega_E$). Write
$$\Sigma_x(\phi) := \sum_{Q \in \ker(\phi)\setminus\{O\}} x_E(Q) = -2\,\frac{[x^{(p-3)/2}] g_\phi(x)}{\operatorname{lc}(g_\phi)}.$$
Let $B_E = (P_1, \dots, P_r)$ and $B_{E'} = (Q_1, \dots, Q_r)$ be $\mathbb{Z}$-bases of $E(\mathbb{Q})/\mathrm{tors}$ and $E'(\mathbb{Q})/\mathrm{tors}$ (lifted to $E(\mathbb{Q}), E'(\mathbb{Q})$), with $\phi(P_j) \equiv \sum_{i=1}^r (M_\phi)_{ij} Q_i \pmod{E'(\mathbb{Q})_{\mathrm{tors}}}$ and $I_\phi := |\det M_\phi| = p^a$ ($0 \le a \le r$, $a + b = r$ where $I_{\hat{\phi}} = p^b$). Then:

1. **Formal group logarithm:** For every $P \in E(\mathbb{Q}_p)$,
   $$\lambda_{E'}(\phi(P)) = u_\phi \cdot \lambda_E(P), \qquad \text{hence } M_\phi^{\mathsf T}\mathbf{z}_{E'} = u_\phi \mathbf{z}_E.$$
2. **Exact Katz $s_2$ transformation:**
   $$s_2(E') = \frac{p}{u_\phi^2}\, s_2(E) + \frac{\Sigma_x(\phi) + r_\phi}{u_\phi^2}.$$
   In particular, if $\phi$ is **étale** ($v_p(u_\phi) = 0$), then $s_2(E) \in \mathbb{Z}_p$ forces the purely algebraic mod-$p$ formula
   $$s_2(E') \equiv \frac{\Sigma_x(\phi) + r_\phi}{u_\phi^2} \pmod p.$$
3. **Canonical $p$-adic height matrix, regulator, and $\kappa$:**
   $$M_\phi^{\mathsf T} G_{E'} M_\phi = p\, G_E, \qquad R_\gamma(E') = p^{r - 2a}\, R_\gamma(E), \qquad \kappa(E') = u_\phi^2 \, p^{r - 1 - 2a} \, \kappa(E).$$
   In valuations (setting $\delta_\phi := v_p(u_\phi) \in \{0, 1\}$):
   $$v_p(R_\gamma(E')) - v_p(R_\gamma(E)) = r - 2a, \qquad v_p(\kappa(E')) - v_p(\kappa(E)) = 2\delta_\phi + r - 1 - 2a,$$
   and the basis-independent ratio shifts uniformly by
   $$v_p\!\left(\frac{\kappa(E')}{R_\gamma(E')}\right) - v_p\!\left(\frac{\kappa(E)}{R_\gamma(E)}\right) = 2\delta_\phi - 1 = \begin{cases} -1 & \text{if } \phi \text{ is étale}, \\ +1 & \text{if } \phi \text{ is connected}. \end{cases}$$
4. **Simultaneous Smith-Basis Block Decomposition:** Since $M_{\hat{\phi}} M_\phi = p I_r$, there exist $\mathbb{Z}$-bases $(P_1,\dots,P_b \mid P_{b+1},\dots,P_r)$ of $E(\mathbb{Q})/\mathrm{tors}$ and $(Q_1,\dots,Q_b \mid Q_{b+1},\dots,Q_r)$ of $E'(\mathbb{Q})/\mathrm{tors}$ such that $\phi(P_i) = Q_i$, $\hat{\phi}(Q_i) = pP_i$ ($1 \le i \le b$) and $\phi(P_j) = pQ_j$, $\hat{\phi}(Q_j) = P_j$ ($b+1 \le j \le r$) modulo torsion. In these bases,
   $$G_{E'} = \begin{pmatrix} p\, G_{11} & G_{12} \\ G_{12}^{\mathsf T} & p^{-1} G_{22} \end{pmatrix}, \qquad \mathbf{z}_{E'} = u_\phi \begin{pmatrix} \mathbf{z}_{E, 1} \\ p^{-1} \mathbf{z}_{E, 2} \end{pmatrix},$$
   and inversely $G_E = \begin{pmatrix} p^{-1} G'_{11} & G'_{12} \\ (G'_{12})^{\mathsf T} & p\, G'_{22} \end{pmatrix}$, $\mathbf{z}_E = u_\phi^{-1} \begin{pmatrix} \mathbf{z}_{E', 1} \\ p\, \mathbf{z}_{E', 2} \end{pmatrix}$.

#### Proof
1. On the formal groups $\widehat{E}, \widehat{E}'$, $d\lambda_E = \omega_E$ and $d\lambda_{E'} = \omega_{E'}$ with $\lambda_E(0) = \lambda_{E'}(0) = 0$. Pulling back along $\phi$ gives $d(\lambda_{E'} \circ \phi) = \phi^*\omega_{E'} = u_\phi \omega_E = d(u_\phi \lambda_E)$, hence $\lambda_{E'}(\phi(P)) = u_\phi \lambda_E(P)$ on $E_1(\mathbb{Q}_p)$ and therefore on all of $E(\mathbb{Q}_p)$ by $\mathbb{Q}_p$-linearity. Since $\lambda_{E'}$ vanishes on global torsion, $(M_\phi^{\mathsf T}\mathbf{z}_{E'})_j = \sum_i (M_\phi)_{ij}\lambda_{E'}(Q_i) = \lambda_{E'}(\phi(P_j)) = u_\phi (\mathbf{z}_E)_j$.

2. By Vélu's formula for the normalized isogeny $\tilde{\phi} : E \to \tilde{E}'$,
   $$x_{\tilde{E}'}(\tilde{\phi}(P)) = x_E(P) + \sum_{Q \in \ker(\phi)\setminus\{O\}} \bigl(x_E(P + Q) - x_E(Q)\bigr).$$
   Because translation $T_Q^* : H^1_{\mathrm{dR}}(E/\mathbb{Q}) \to H^1_{\mathrm{dR}}(E/\mathbb{Q})$ acts trivially on de Rham cohomology, $x_E(P+Q)\omega_E$ is cohomologous to $x_E(P)\omega_E$ in $H^1_{\mathrm{dR}}(E/\mathbb{Q})$. Summing over the $p - 1$ nonzero kernel points gives, in $H^1_{\mathrm{dR}}(E/\mathbb{Q})$,
   $$\tilde{\phi}^*(x_{\tilde{E}'}\omega_{\tilde{E}'}) = \bigl(p\, x_E - \Sigma_x(\phi)\bigr)\omega_E = p\, \eta_E - \Sigma_x(\phi)\omega_E.$$
   Applying the Weierstrass change $x_{\tilde{E}'} = u_\phi^2 x_{E'} + r_\phi$, $\omega_{\tilde{E}'} = u_\phi^{-1}\omega_{E'}$, we have
   $$\phi^*\eta_{E'} = \phi^*(x_{E'}\omega_{E'}) = u_\phi^{-1}\tilde{\phi}^*\!\bigl((x_{\tilde{E}'} - r_\phi)\omega_{\tilde{E}'}\bigr) = \frac{p}{u_\phi}\eta_E - \frac{\Sigma_x(\phi) + r_\phi}{u_\phi}\omega_E.$$
   Since $\phi^*$ commutes with crystalline Frobenius on $H^1_{\mathrm{dR}} \otimes \mathbb{Q}_p$, it preserves the unique 1-dimensional unit-root eigenspace spanned by $\eta + s_2 \omega$:
   $$\phi^*\bigl(\eta_{E'} + s_2(E')\omega_{E'}\bigr) = \frac{p}{u_\phi}\eta_E + \left(u_\phi s_2(E') - \frac{\Sigma_x(\phi) + r_\phi}{u_\phi}\right)\omega_E \;\in\; \mathbb{Q}_p\bigl(\eta_E + s_2(E)\omega_E\bigr).$$
   Comparing the ratio of $\omega_E$ to $\eta_E$ coefficients yields
   $$\frac{u_\phi s_2(E') - (\Sigma_x(\phi) + r_\phi)/u_\phi}{p / u_\phi} = s_2(E) \;\Longleftrightarrow\; s_2(E') = \frac{p}{u_\phi^2}s_2(E) + \frac{\Sigma_x(\phi) + r_\phi}{u_\phi^2}.$$
   When $\phi$ is étale, $u_\phi \in \mathbb{Z}_p^\times$ and $s_2(E) \in \mathbb{Z}_p$, so $\frac{p}{u_\phi^2}s_2(E) \in p\mathbb{Z}_p$.

3. Because $\langle \phi(P), \phi(Q)\rangle_{E'} = p \langle P, Q \rangle_E$ and heights vanish on global torsion, $M_\phi^{\mathsf T} G_{E'} M_\phi = p G_E$. Taking determinants gives $(\det M_\phi)^2 R_\gamma(E') = p^r R_\gamma(E)$, i.e., $R_\gamma(E') = p^{r - 2a} R_\gamma(E)$. For $\kappa(E') = \mathbf{z}_{E'}^{\mathsf T}\operatorname{adj}(G_{E'})\mathbf{z}_{E'}$, substituting $G_{E'} = p (M_\phi^{\mathsf T})^{-1} G_E M_\phi^{-1}$ yields $\operatorname{adj}(G_{E'}) = p^{r-1}(\det M_\phi)^{-2} M_\phi \operatorname{adj}(G_E) M_\phi^{\mathsf T}$, and substituting $\mathbf{z}_{E'} = u_\phi (M_\phi^{\mathsf T})^{-1}\mathbf{z}_E$ cancels $M_\phi^{-1} M_\phi$ and $M_\phi^{\mathsf T}(M_\phi^{\mathsf T})^{-1}$ identically:
   $$\kappa(E') = u_\phi^2\, p^{r-1} (\det M_\phi)^{-2}\, \mathbf{z}_E^{\mathsf T}\operatorname{adj}(G_E)\mathbf{z}_E = u_\phi^2\, p^{r - 1 - 2a}\, \kappa(E).$$
   (As a consistency check, applying the dual $\hat{\phi}$ with $u_{\hat{\phi}} = p/u_\phi$ and $b = r - a$ returns $(p/u_\phi)^2 p^{r - 1 - 2(r-a)} \cdot u_\phi^2 p^{r - 1 - 2a}\kappa(E) = \kappa(E)$.)

4. Over $\mathbb{Z}$, $M_\phi$ admits Smith normal form $U M_\phi V = \operatorname{diag}(d_1,\dots,d_r)$. Since $M_{\hat{\phi}} M_\phi = p I_r$, each $d_i \in \{1, p\}$, with $b = r - a$ entries equal to $1$ and $a$ entries equal to $p$. Replacing $B_E, B_{E'}$ by $B_E V, B_{E'} U^{-1}$ makes $M_\phi = \operatorname{diag}(I_b, p I_a)$, from which the block formulas for $G_{E'}$ and $\mathbf{z}_{E'}$ follow immediately from (1) and (3). $\square$

### Corollary 1.1 (Multi-Step Étale $p^k$-Chain Formula for $s_2 \bmod p^k$)
Along any chain of $k$ consecutive étale $p$-isogenies $E_0 \xrightarrow{\phi_1} E_1 \xrightarrow{\phi_2} \cdots \xrightarrow{\phi_k} E_k$ ($v_p(u_i) = 0$), iterating Theorem 1(2) gives
$$s_2(E_k) = \frac{p^k}{\prod_{i=1}^k u_i^2} s_2(E_0) + \sum_{j=1}^k \frac{p^{k-j}(\Sigma_x(\phi_j) + r_j)}{\prod_{i=j}^k u_i^2} \;\equiv\; \sum_{j=1}^k \frac{p^{k-j}(\Sigma_x(\phi_j) + r_j)}{\prod_{i=j}^k u_i^2} \pmod{p^k}.$$
For $k = 2$, $s_2(E_2) \equiv \frac{\Sigma_x(\phi_2) + r_2}{u_2^2} + \frac{p}{u_1^2 u_2^2}(\Sigma_x(\phi_1) + r_1) \pmod{p^2}$ is purely algebraic from the two Vélu kernels (verified on **47/47** chains: 46 at $p=3$ and `1936g1 -> 1936g2 -> 1936g3` at $p=5$).

---

## 4. Theorem 2 & Theorem 3: Local Kummer Image, $\iota$-Monotonicity, and the Class-Group Criterion

Now specialize to an **anomalous** good ordinary prime $p \ge 3$ ($a_p \equiv 1 \pmod p$, $v_p(m) = 1$).

### Theorem 2 (Local Splitting, Local Kummer Image Identity, and $\iota$-Monotonicity)
Let $\phi : E \to E'$ be a $\mathbb{Q}$-rational **étale** $p$-isogeny ($v_p(u_\phi) = 0$) with connected dual $\hat{\phi} : E' \to E$ ($v_p(u_{\hat{\phi}}) = 1$) at a good ordinary anomalous prime $p \ge 3$. Then:
1. **Automatic local splitting of the source:** The finite flat group scheme $\ker(\phi)$ over $\mathbb{Z}_p$ is constant isomorphic to $\mathbb{Z}/p\mathbb{Z}$. Hence $E(\mathbb{Q}_p)[p] = \ker(\phi)(\mathbb{Q}_p) \cong \mathbb{Z}/p\mathbb{Z} \ne 0$, and $\lambda_E(P) \in p\mathbb{Z}_p$ for every $P \in E(\mathbb{Q}_p)$.
2. **Exact local Kummer image:** Locally at $p$,
   $$\phi\bigl(E(\mathbb{Q}_p)\bigr) = \ker\!\Bigl(E'(\mathbb{Q}_p) \longrightarrow \widetilde{E}'(\mathbb{F}_p)[p]\Bigr),$$
   of index $p$ in $E'(\mathbb{Q}_p)$. Hence for every global point $Q \in E'(\mathbb{Q})$,
   $$Q \in \mathcal{L}_1(E') \;\Longleftrightarrow\; Q \in \phi\bigl(E(\mathbb{Q}_p)\bigr) \;\Longleftrightarrow\; \delta_p(Q) = 0 \in H^1(\mathbb{Q}_p, \ker(\phi)).$$
3. **Reduction behavior in the simultaneous Smith basis:**
   - Every Block-1 generator $Q_i = \phi(P_i)$ ($1 \le i \le b$) lies in $\mathcal{L}_1(E')$.
   - Every Block-2 generator ($b+1 \le j \le r$, $P_j = \hat{\phi}(Q_j)$) satisfies $Q_j \in \mathcal{L}_1(E') \iff P_j \in \mathcal{L}_1(E)$ and $v_p(\lambda_E(P_j)) = 1 + v_p(\lambda_{E'}(Q_j))$.
4. **Strict $\iota$-monotonicity & $a = 0$ forcing:**
   - $\iota_{\mathrm{full}}(E') \le \iota_{\mathrm{full}}(E)$ **unconditionally** (even when $p \mid \mathrm{Tam}$ or $p \mid \#E(\mathbb{Q})_{\mathrm{tors}}\#E'(\mathbb{Q})_{\mathrm{tors}}$). Thus an étale $p$-isogeny can only drop or preserve $\iota_{\mathrm{full}}$, and a connected $p$-isogeny can only lift or preserve $\iota_{\mathrm{full}}$.
   - If $a = 0$ ($I_\phi = 1$, Block 2 empty), then $\phi(E(\mathbb{Q})) \subset \mathcal{L}_1(E')$ has prime-to-$p$ index in $E'(\mathbb{Q})/\mathrm{tors}$, so $\min_B \iota_{\mathrm{gen}}(B) = 0$; when $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$, this forces $\iota(E') = 0$ canonically, and if additionally $p \nmid \mathrm{Tam}(E')$, Theorem 4.1(4) forces
     $$G_{E'} \in M_r(\mathbb{Z}_p), \qquad v_p(R_\gamma(E')) \ge 0, \qquad v_p(\kappa(E')) \ge 2,$$
     and via Theorem 1(4) pushes back to the source (even when $p \mid \mathrm{Tam}(E)$!):
     $$v_p(G_E) \ge -1, \qquad v_p(R_\gamma(E)) \ge -r, \qquad v_p(\kappa(E)) \ge 3 - r.$$
   - If $b = 0$ ($a = r$, Block 1 empty) and $p \nmid \#E(\mathbb{Q})_{\mathrm{tors}}\#E'(\mathbb{Q})_{\mathrm{tors}}$, then $\iota(E') = \iota(E)$.

#### Proof
1. Over $\mathbb{Z}_p$, $\mathcal{E}[p]$ fits into $0 \to \mathcal{E}[p]^\circ \to \mathcal{E}[p] \to \mathcal{E}[p]^{\text{ét}} \to 0$. Since $E$ is good ordinary anomalous, Frobenius acts on $\mathcal{E}[p]^{\text{ét}}(\overline{\mathbb{F}}_p) \cong \mathbb{Z}/p\mathbb{Z}$ by the unit root $\alpha \equiv a_p \equiv 1 \pmod p$, so $\mathcal{E}[p]^{\text{ét}} \cong \mathbb{Z}/p\mathbb{Z}$ is the constant group scheme over $\mathbb{Z}_p$. Because $\ker(\phi)$ is étale of order $p$, the projection $\ker(\phi) \to \mathcal{E}[p]^{\text{ét}}$ is an isomorphism of finite flat group schemes over $\mathbb{Z}_p$; hence $\ker(\phi)(\mathbb{Q}_p) \cong \mathbb{Z}/p\mathbb{Z}$. Since $E_1(\mathbb{Q}_p)$ is $p$-torsion-free, $\ker(\phi)(\mathbb{Q}_p)$ injects onto $\widetilde{E}(\mathbb{F}_p)[p]$, so every $P \in E(\mathbb{Q}_p)$ differs by a multiple of a local $p$-torsion point from an element whose $h$-multiple lies in $E_1(\mathbb{Q}_p)$, giving $\lambda_E(P) \in \lambda_E(E_1(\mathbb{Q}_p)) = p\mathbb{Z}_p$.

2. By the Tate–Schaefer local index formula at the good prime $p$ ($c_p(E) = c_p(E') = 1$, $|u_\phi|_p = 1$, $\#\ker(\phi)(\mathbb{Q}_p) = p$), $[E'(\mathbb{Q}_p) : \phi(E(\mathbb{Q}_p))] = p$. On the other hand, since $\phi$ is étale over $\mathbb{Z}_p$, $\widehat{\phi} : \widehat{E} \xrightarrow{\sim} \widehat{E}'$ is an isomorphism of formal groups, so $\phi(E_1(\mathbb{Q}_p)) = E'_1(\mathbb{Q}_p)$. On the special fiber $\widetilde{E}(\mathbb{F}_p) \to \widetilde{E}'(\mathbb{F}_p)$, $\ker(\bar{\phi}) = \widetilde{E}(\mathbb{F}_p)[p]$ has order $p$, so $\operatorname{im}(\bar{\phi})$ has order $m/p$ and therefore equals the unique index-$p$ subgroup $\widetilde{E}'(\mathbb{F}_p)[m/p] = \ker(\widetilde{E}'(\mathbb{F}_p) \to \widetilde{E}'(\mathbb{F}_p)[p])$. Thus $\phi(E(\mathbb{Q}_p)) \subset \ker(E'(\mathbb{Q}_p) \to \widetilde{E}'(\mathbb{F}_p)[p])$, and both subgroups have index $p$ in $E'(\mathbb{Q}_p)$, forcing equality.

3. For $1 \le i \le b$, $Q_i = \phi(P_i) \in \phi(E(\mathbb{Q}_p)) \implies Q_i \in \mathcal{L}_1(E')$ by (2). For the dual connected isogeny $\hat{\phi} : E' \to E$, $\ker(\bar{\hat{\phi}}) = \widetilde{E}'[p]^\circ$ is connected, so $\bar{\hat{\phi}}$ is purely inseparable of degree $p$, i.e., relative Frobenius composed with an isomorphism $\widetilde{E}'^{(p)} \xrightarrow{\sim} \widetilde{E}$. Since $x \mapsto x^p$ acts as the identity on $\mathbb{F}_p$, $\bar{\hat{\phi}} : \widetilde{E}'(\mathbb{F}_p) \xrightarrow{\sim} \widetilde{E}(\mathbb{F}_p)$ is a group **isomorphism**! Hence $P_j = \hat{\phi}(Q_j)$ and $Q_j$ have identical reduction orders modulo $p$, so $Q_j \in \mathcal{L}_1(E') \iff P_j \in \mathcal{L}_1(E)$. And $\lambda_E(P_j) = u_{\hat{\phi}}\lambda_{E'}(Q_j)$ with $v_p(u_{\hat{\phi}}) = 1$ gives $v_p(\lambda_E(P_j)) = 1 + v_p(\lambda_{E'}(Q_j))$.

4. Since $\bar{\hat{\phi}} : \widetilde{E}'(\mathbb{F}_p)[p] \xrightarrow{\sim} \widetilde{E}(\mathbb{F}_p)[p]$ is an isomorphism, $\mathrm{im}(E'(\mathbb{Q}) \to \widetilde{E}'(\mathbb{F}_p)[p])$ has the same order as $\mathrm{im}(\hat{\phi}(E'(\mathbb{Q})) \to \widetilde{E}(\mathbb{F}_p)[p]) \le \mathrm{im}(E(\mathbb{Q}) \to \widetilde{E}(\mathbb{F}_p)[p])$, proving $\iota_{\mathrm{full}}(E') \le \iota_{\mathrm{full}}(E)$ unconditionally. The $a = 0$ and $b = 0$ clauses follow immediately from (3) and Theorem 1(3)–(4). $\square$

---

### Theorem 3 (Global–Local Descent & Splitting-at-$p$ Class-Group Criterion)
Let $\phi : E \to E'$ be a $\mathbb{Q}$-rational étale $p$-isogeny at a good ordinary anomalous prime $p \ge 3$, and assume **$p \nmid \mathrm{Tam}(E')$**. Set $K := \ker(\phi)(\overline{\mathbb{Q}}) \cong \mathbb{F}_p(\psi)$ (for a character $\psi : G_{\mathbb{Q}} \to \mathbb{F}_p^\times$) and let $L := \mathbb{Q}(K) = \overline{\mathbb{Q}}^{\ker\psi}$, a cyclic extension of $\mathbb{Q}$ of degree dividing $p - 1$ in which **$p$ splits completely**. Then:

1. For every $Q \in \mathcal{L}_1(E')$, the restriction of the global Kummer class $\delta(Q) \in H^1(\mathbb{Q}, K)$ to $L$ is **unramified at every place of $L$ and splits completely at every place $\mathfrak{p} \mid p$ of $L$**. Consequently, the Kummer map induces an injection
   $$\frac{\mathcal{L}_1(E')}{\phi(E(\mathbb{Q}))} \;\hookrightarrow\; \operatorname{Hom}_{\operatorname{Gal}(L/\mathbb{Q})}\!\left(\frac{\operatorname{Cl}(L)}{\langle [\mathfrak{p}] : \mathfrak{p} \mid p \rangle},\; K\right).$$
2. If additionally $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$, then
   $$0 \;\le\; a - \iota_{\mathrm{full}}(E') \;\le\; \dim_{\mathbb{F}_p}\!\left(\frac{\operatorname{Cl}(L)}{\langle [\mathfrak{p}] : \mathfrak{p} \mid p \rangle} \otimes \mathbb{F}_p\right)^{\!\psi}.$$
3. **Unconditional rational-kernel equivalence ($L = \mathbb{Q}$):** Whenever $\ker(\phi) \subset E(\mathbb{Q})[p]$ (or more generally whenever $p \nmid \#(\operatorname{Cl}(L)/\langle[\mathfrak{p}]:\mathfrak{p}\mid p\rangle)$), $p \nmid \mathrm{Tam}(E')$, and $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$,
   $$\phi\bigl(E(\mathbb{Q})\bigr) = \mathcal{L}_1(E') \quad (\text{up to prime-to-}p\text{ torsion}), \qquad \text{and hence} \qquad \mathbf{a = \iota_{\mathrm{full}}(E') \in \{0, 1\}}.$$
   In particular, under these hypotheses, **$a = 0 \iff \iota_{\mathrm{full}}(E') = 0$**, and $a \ge 2$ is **impossible**.

#### Proof
By Theorem 2(1), $K \cong \mathbb{Z}/p\mathbb{Z}$ as a $G_{\mathbb{Q}_p}$-module, so $\psi|_{G_{\mathbb{Q}_p}} = 1$ and $p$ splits completely in $L$. Since $[L : \mathbb{Q}] \mid (p - 1)$ is prime to $p$, inflation–restriction yields an isomorphism
$$\operatorname{Res} : H^1(\mathbb{Q}, K) \xrightarrow{\;\sim\;} H^1(L, K)^{\operatorname{Gal}(L/\mathbb{Q})} = \operatorname{Hom}_{\operatorname{Gal}(L/\mathbb{Q})}(G_L, K).$$
Fix $Q \in \mathcal{L}_1(E')$ and inspect $\delta_v(Q) \in H^1(\mathbb{Q}_v, K)$ (and its restriction to $L_w$ for $w \mid v$) at every place $v$ of $\mathbb{Q}$:

- **$v = \infty$:** Since $p$ is odd, $H^1(\mathbb{R}, K) = 0$.
- **$v = p$:** Since $Q \in \mathcal{L}_1(E') = \phi(E(\mathbb{Q}_p))$ by Theorem 2(2), $\delta_p(Q) = 0$. Hence $\operatorname{Res}_{L_w}(\delta(Q)) = 0$ for every $w \mid p$, i.e., the corresponding cyclic extension of $L$ splits completely at all $\mathfrak{p} \mid p$.
- **Good prime $\ell \ne p$:** By Néron–Ogg–Shafarevich, $E[p]$ (hence $K$) is unramified at $\ell$, so $L/\mathbb{Q}$ is unramified at $\ell$. The morphism $\phi : \mathcal{E} \to \mathcal{E}'$ of Néron models over $\mathbb{Z}_\ell$ is finite étale, so $\delta_\ell(Q) \in H^1_{\text{ét}}(\mathbb{Z}_\ell, K) = H^1_{\mathrm{ur}}(\mathbb{Q}_\ell, K)$, and $\operatorname{Res}_{L_w}(\delta(Q))$ is unramified at $w \mid \ell$.
- **Additive prime $\ell \ne p$:** The identity component $E'^0(\mathbb{Q}_\ell)$ is an extension of $\mathbb{G}_a(\mathbb{F}_\ell) = \mathbb{F}_\ell$ by the pro-$\ell$ formal group $E'_1(\mathbb{Q}_\ell)$, hence is pro-$\ell$ and uniquely $p$-divisible (as $\ell \ne p$). Since $p \nmid c_\ell(E') = [E'(\mathbb{Q}_\ell) : E'^0(\mathbb{Q}_\ell)]$, $E'(\mathbb{Q}_\ell)/pE'(\mathbb{Q}_\ell) = 0$, so $E'(\mathbb{Q}_\ell) = pE'(\mathbb{Q}_\ell) \subset \phi(E(\mathbb{Q}_\ell))$. Thus $\delta_\ell(Q) = 0$, and $\operatorname{Res}_{L_w}(\delta(Q)) = 0$ (regardless of whether $L/\mathbb{Q}$ ramifies at $\ell$).
- **Split multiplicative prime $\ell \ne p$:** By Tate's uniformization, $E(\mathbb{Q}_\ell) \cong \mathbb{Q}_\ell^\times / q^{\mathbb{Z}}$ and $E'(\mathbb{Q}_\ell) \cong \mathbb{Q}_\ell^\times / q'^{\mathbb{Z}}$ with $c_\ell(E) = v_\ell(q)$ and $c_\ell(E') = v_\ell(q')$. Over $\mathbb{Q}_\ell$, any cyclic $p$-isogeny has either $\ker(\phi) = \mu_p$ (forcing $q' = q^p$ and $p \mid c_\ell(E')$, contradicting $p \nmid \mathrm{Tam}(E')$) or $\ker(\phi) = \langle \zeta q^{1/p} \rangle$ (so $q' = q^{1/p}$ and $\phi$ induces the identity $\mathbb{Z}_\ell^\times = E^0(\mathbb{Q}_\ell) \xrightarrow{\sim} E'^0(\mathbb{Q}_\ell)$). In the latter case, $p \nmid c_\ell(E')$ gives $E'(\mathbb{Q}_\ell) = E'^0(\mathbb{Q}_\ell) + pE'(\mathbb{Q}_\ell) \subset \phi(E(\mathbb{Q}_\ell))$, so again $\delta_\ell(Q) = 0$.
- **Nonsplit multiplicative prime $\ell \ne p$:** Let $F = \mathbb{Q}_{\ell^2}$ be the unramified quadratic extension of $\mathbb{Q}_\ell$, where $E, E'$ become split Tate curves. Since $p$ is odd and $c_\ell(E') \in \{1, 2\}$, $E'(\mathbb{Q}_\ell)/\phi(E(\mathbb{Q}_\ell)) = E'^0(\mathbb{Q}_\ell)/\phi(E^0(\mathbb{Q}_\ell))$, where $E^0(\mathbb{Q}_\ell) = E'^0(\mathbb{Q}_\ell) = U^1 := \{u \in \mathcal{O}_F^\times : N_{F/\mathbb{Q}_\ell}(u) = 1\}$. If $\ker(\phi) = \langle \zeta q^{1/p} \rangle$ over $F$, then $\phi$ is the identity on $U^1$ and $\delta_\ell(Q) = 0$. If $\ker(\phi) = \mu_p$ over $F$, then $K \subset E[p]$ is unramified at $\ell$ (since $\ell \ne p$), so $L/\mathbb{Q}$ is unramified at $\ell$, and $\phi$ acts on $U^1 \subset \mathcal{O}_F^\times$ as $u \mapsto u^p$; by tame Kummer theory at $\ell \ne p$, $F(u^{1/p})/F$ is unramified for every unit $u \in \mathcal{O}_F^\times$, so $\operatorname{Res}_{L_w}(\delta(Q))$ is unramified at $w \mid \ell$.

Thus $\operatorname{Res}(\delta(Q)) \in \operatorname{Hom}_{\operatorname{Gal}(L/\mathbb{Q})}(G_L, K)$ is unramified at every place of $L$ and vanishes on Frobenius at all $\mathfrak{p} \mid p$. By global class field theory (Artin reciprocity), it factors through $\operatorname{Cl}(L)/\langle[\mathfrak{p}] : \mathfrak{p} \mid p\rangle$, proving (1).

For (2), because $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$, the exact sequence $0 \to \mathcal{L}_1(E')/\phi(E(\mathbb{Q})) \to E'(\mathbb{Q})/\phi(E(\mathbb{Q})) \to E'(\mathbb{Q})/\mathcal{L}_1(E') \to 0$ gives
$$\dim_{\mathbb{F}_p}\!\frac{E'(\mathbb{Q})}{\phi(E(\mathbb{Q}))} = \iota_{\mathrm{full}}(E') + \dim_{\mathbb{F}_p}\!\frac{\mathcal{L}_1(E')}{\phi(E(\mathbb{Q}))},$$
while the left-hand side equals $a$ (since $\phi(E(\mathbb{Q})_{\mathrm{tors}}) \subset E'(\mathbb{Q})_{\mathrm{tors}}$ has order prime to $p$ in the $p$-primary quotient). Combining with (1) yields (2), and (3) follows from $\operatorname{Cl}(\mathbb{Q}) = 1$. $\square$

---

## 5. Structural Explanation of Experiment 8's 11 Isogeny Examples & Higher-Valuation Anomalies

### 5.1 Complete Anatomy of All 11 Experiment 8 $\iota = 0$ Isogeny Classes

Running `verified_data/etale_isogeny/analyze_11_classes.py` across all **27 curves** and **32 directed $p$-isogeny edges** (16 étale, 16 connected) in the 11 Experiment 8 classes confirms all 5 identities of Theorem 1 to **24–28 $p$-adic digits** on **32/32** edges. The final étale $p$-isogeny $\phi : E_{\mathrm{src}} \to E_{\mathrm{dst}}$ into each of the 11 torsion-free $\iota = 0$ targets has:

| Target $E_{\mathrm{dst}}$ | Source $E_{\mathrm{src}}$ | $p$ | $r$ | $m$ | Chain length | $a$ | $\mathrm{tors}$ | $\mathrm{Tam}$ | $\#\Sha_{\mathrm{an}}$ | $v_p(G)$ | $v_p(R_\gamma)$ | $v_p(\kappa)$ | `lt` |
|---|---|---:|---:|---:|---:|---:|---|---|---|---|---|---|---|
| `8710h3` | `8710h2` | 3 | 2 | 6 | 2 (`h1->h2->h3`) | 0 | `(3,1)` | `(54,2)` | `(1,1)` | `(-1,0)` | `(-2,0)` | `(1,2)` | `(1,1)` |
| `9709b3` | `9709b2` | 3 | 2 | 3 | 2 (`b1->b2->b3`) | 0 | `(3,1)` | `(27,1)` | `(1,1)` | `(-1,0)` | `(-1,1)` | `(2,3)` | `(1,0)` |
| `15834t2` | `15834t1` | 5 | 1 | 5 | 1 | 0 | `(5,1)` | `(625,1)` | `(1,25)` | `(1,2)` | `(1,2)` | `(2,2)` | `(1,0)` |
| `26110k3` | `26110k2` | 3 | 1 | 6 | 2 (`k1->k2->k3`) | 0 | `(3,1)` | `(81,1)` | `(1,9)` | `(0,1)` | `(0,1)` | `(2,2)` | `(1,1)` |
| `32370bk2` | `32370bk1` | 7 | 1 | 7 | 1 | 0 | `(7,1)` | `(2401,1)` | `(1,49)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |
| `37037e3` | `37037e2` | 3 | 1 | 6 | 2 (`e1->e2->e3`) | 0 | `(3,1)` | `(81,1)` | `(1,9)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |
| `38570h3` | `38570h2` | 3 | 1 | 3 | 2 (`h1->h2->h3`) | 0 | `(3,1)` | `(162,2)` | `(1,9)` | `(0,1)` | `(0,1)` | `(2,2)` | `(1,0)` |
| `42126ba2` | `42126ba1` | 5 | 1 | 5 | 1 | 0 | `(5,1)` | `(3750,6)` | `(1,25)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |
| `42350dc2` | `42350dc1` | 3 | 1 | 3 | 1 | 0 | `(3,1)` | `(324,4)` | `(1,9)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |
| `43134n2` | `43134n1` | 5 | 1 | 5 | 1 | 0 | `(5,1)` | `(1250,2)` | `(1,25)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |
| `49300u2` | `49300u1` | 3 | 1 | 6 | 1 | 0 | `(3,1)` | `(81,1)` | `(1,9)` | `(-1,0)` | `(-1,0)` | `(2,2)` | `(1,0)` |

**Key structural observations on the 11 classes:**
1. **Why $v_p(G_{\mathrm{src}}) \ge -1$ on all 11/11 sources despite $p \mid \mathrm{Tam}(E_{\mathrm{src}})$:** By Theorem 2(4), $a = 0$ and $p \nmid \mathrm{Tam}(E_{\mathrm{dst}})$ force $G_{\mathrm{dst}} \in M_r(\mathbb{Z}_p)$, and hence $G_{\mathrm{src}} = p^{-1} G_{\mathrm{dst}} \in p^{-1} M_r(\mathbb{Z}_p)$. By contrast, two steps back (`8710h1`, `9709b1`), $v_3(G) = -2$ occurs.
2. **Exact Cassels BSD balance explaining the uniform Tamagawa ratios $p^4$ (rank 1) and $p^3$ (rank 2):** For an odd-degree $p$-isogeny $\phi : E \to E'$, $c_\infty(E') = c_\infty(E)$ and $\Omega(E')/\Omega(E) = |u_\phi|/d_\infty$, where $d_\infty := \#\ker(\phi)(\mathbb{R}) \in \{1, p\}$. Since $R_{\mathrm{NT}}(E')/R_{\mathrm{NT}}(E) = p^{r - 2a}$, Cassels's isogeny-invariance ratio reads in $p$-adic valuations:
   $$v_p\!\left(\frac{\#\Sha_{\mathrm{an}}(E')}{\#\Sha_{\mathrm{an}}(E)}\right) = 2v_p\!\left(\frac{\#E'(\mathbb{Q})_{\mathrm{tors}}}{\#E(\mathbb{Q})_{\mathrm{tors}}}\right) - v_p\!\left(\frac{\mathrm{Tam}(E')}{\mathrm{Tam}(E)}\right) - (r - 2a) + v_p(d_\infty) - v_p(u_\phi).$$
   For all 11 edges above ($v_p(u_\phi) = 0$, $d_\infty = p$, $a = 0$, $v_p(\mathrm{tors}'/\mathrm{tors}) = -1$):
   - In rank $r = 1$ with $\#\Sha_{\mathrm{an}}(E')/\#\Sha_{\mathrm{an}}(E) = p^2$: $2 = -2 + v_p(\mathrm{Tam}_{\mathrm{src}}/\mathrm{Tam}_{\mathrm{dst}}) - 1 + 1 \implies v_p(\mathrm{Tam}_{\mathrm{src}}/\mathrm{Tam}_{\mathrm{dst}}) = 4$ (all **9/9** have exact Tamagawa ratio $p^4$).
   - In rank $r = 2$ with $\#\Sha_{\mathrm{an}} = (1, 1)$: $0 = -2 + v_p(\mathrm{Tam}_{\mathrm{src}}/\mathrm{Tam}_{\mathrm{dst}}) - 2 + 1 \implies v_p(\mathrm{Tam}_{\mathrm{src}}/\mathrm{Tam}_{\mathrm{dst}}) = 3$ (both **`8710h2 -> 8710h3`** and **`9709b2 -> 9709b3`** have exact ratio $27 = 3^3$).
3. **Why $\iota_{\mathrm{gen}}$ fails to vanish on `38570h2` despite $a = 0$ on `38570h1 -> 38570h2`:** Because `38570h2` retains rational 3-torsion (`tors = 3`), $\iota_{\mathrm{full}}(38570\mathrm{h}2) = 1$, and Cremona's tabulated free generator differs from $\phi(P_1) \in \mathcal{L}_1$ by a nontrivial rational 3-torsion point, yielding $\iota_{\mathrm{gen}} = 1$. On `26110k1 -> 26110k2` (also `tors = 3`, $a = 0$), Cremona's tabulated generator happens to coincide with the $\phi$-image lift, giving $\iota_{\mathrm{gen}} = 0$ while $\iota_{\mathrm{full}} = 1$.

### 5.2 Three New Structural Drivers of Experiment 8's Higher-Valuation Anomalies

Our broader Cremona sweep revealed that étale $p$-isogenies with $a \ge 1$ (and non-rational kernels!) directly explain **three distinct non-$\iota=0$ phenomena** discovered in Experiment 8:

1. **Block-2 $a = r$ local-splitting barrier ($v_p(\kappa) \ge 4$ without global $p$-torsion):**
   Suppose $\phi : E \to E'$ is étale with **$a = r$** (Block 1 empty, i.e., $P_j = \hat{\phi}(Q_j)$ for all $j$) and the target $E'$ is **also locally split** ($E'(\mathbb{Q}_p)[p] \ne 0$). Then $\mathbf{z}_{E'} \in p\mathbb{Z}_p^r$, so Theorem 1(4) forces
   $$\mathbf{z}_E = u_{\hat{\phi}}\,\mathbf{z}_{E'} \in p^2 \mathbb{Z}_p^r!$$
   If additionally $G_{E'} \in p^{-1} M_r(\mathbb{Z}_p)$ (automatic when $p \nmid \mathrm{Tam}(E')$ by the split leading-part rank dichotomy, and observed even when $p \mid \mathrm{Tam}(E')$ if the split height stays in $p^{-1}\mathbb{Z}_p$), then $G_E = p G_{E'} \in M_r(\mathbb{Z}_p)$, forcing **$v_p(R_\gamma(E)) \ge 0$ and $v_p(\kappa(E)) \ge 4$**!
   - **Experiment 8 resolution:** This explains the anomalous torsion-free `(4, 4, 4)` curve **`8228d1`** (`tors = 1`, `8228d1 -> 8228d2` is a non-rational étale 3-isogeny with $a = 2$, `lt = (1, 1)`, $v_3(G) = (0, -1)$, $v_3(R) = (0, -2)$, $v_3(\kappa) = (4, 1)$) and **`13760t1`** (`13760t1 -> 13760t2`, `tors = 1`, $a = 2$, `lt = (1, 1)`, $v_3(G) = (0, -1)$, $v_3(R) = (1, -1)$, $v_3(\kappa) = (4, 1)$) — reproducing the exact global-$p$-torsion $v_p(\kappa) \ge 4$ barrier (`p3_s2_integrality_investigation.md`, Theorem 6.1) purely via an $a = r$ étale $p$-isogeny!

2. **Block-2 $a = r$ corank-2 mechanism (`rank_A_mod_p = 0` on BOTH Experiment 8 corank-2 curves!):**
   In Experiment 8 Probe 4 (`1,178` pairs), exactly **two** curves had corank-2 adapted matrix $A \equiv 0 \pmod 3$: **`15040bk1`** (`smith = [1, 6]`, $v_3(R) = 5, v_3(\kappa) = 3$) and **`19844d1`** (`smith = [1, 3]`, $v_3(R) = 2, v_3(\kappa) = 3$). Remarkably, **both** are sources of non-rational étale 3-isogenies with **$a = 2$** (`15040bk1 -> 15040bk2` and `19844d1 -> 19844d2`, `tam = (4, 36)`, `lt = (1, 0)`): on the target $E'$, $G_{E'}$ is integral in the $\mathcal{L}_1$-direction while having $v_3 = -2$ only in the non-$\mathcal{L}_1$-direction; multiplying by $p = 3$ via $G_E = 3 G_{E'}$ makes **every** entry of the adapted matrix $A = D S^{\mathsf T} G_E S D$ divisible by $3$ ($A_{11} = 27 G'_{11} \in 3\mathbb{Z}_3$, $A_{12} = 9 G'_{12} \in 3\mathbb{Z}_3$, $A_{22} = 3 G'_{22} \in 3\mathbb{Z}_3$), forcing $A \equiv 0 \pmod 3$ and lifting the error term to $v_3(\kappa) = 3$ despite $v_3(\chi) = 1$!

3. **Étale $p^k$-chain $\kappa$-ladder in rank 2 ($a = 1$):**
   In rank $r = 2$ with $a = 1$, Theorem 1(3) gives $v_p(R_\gamma(E')) = v_p(R_\gamma(E))$ and $v_p(\kappa(E')) = v_p(\kappa(E)) - 1$. Along a $k$-step étale $p^k$-isogeny chain $E_0 \to E_1 \to \cdots \to E_k$ with $a_i = 1$ and $p \nmid \mathrm{Tam}(E_k)$, Theorem C on $E_k$ forces
   $$v_p(\kappa(E_0)) = v_p(\kappa(E_k)) + k \ge k + \mathbf{1}_{E_k(\mathbb{Q}_p)[p] \ne 0},$$
   providing a global algebraic explanation for `pure_tor_deep_chi` ($v_p(R_\gamma) = -2$, $v_p(\kappa) \ge 2$) on curves such as `10816bf1` ($k = 2$, `bf3` nonsplit $\implies v_3(\kappa) = 2 \to 1 \to 0$), `10051b1` ($k = 2$, `b3` split $\implies v_3(\kappa) = 3 \to 2 \to 1$), and `19573a1` ($k = 2$, `a3` split $\implies v_3(\kappa) = 3 \to 2 \to 1$).

---

## 6. Falsified Conjectures & Sharp Counterexamples

Every candidate generalization was stress-tested against the full 898-edge Cremona corpus and the $D = -239$ twist family; **five natural conjectures are falsified**:

| # | Falsified Conjecture | Sharp Counterexample(s) (PARI/GP 2.19.1) | Exact Corrected Statement |
|---|---|---|---|
| **F1** | "An étale $p$-isogeny with $a = 0$ ($I_\phi = 1$) forces $\iota_{\mathrm{gen}}(E') = 0$ on every free basis." | **`38570h1 -> 38570h2`** ($p=3, r=1, a=0, \mathrm{tors}(E')=3$): Cremona's free generator gives $\iota_{\mathrm{gen}} = 1$, $\iota_{\mathrm{full}} = 1$. | $a = 0$ forces $\min_B \iota_{\mathrm{gen}}(B) = 0$; it forces $\iota_{\mathrm{gen}}(E') = \iota_{\mathrm{full}}(E') = 0$ canonically iff $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$ (Theorem 2(4)). |
| **F2** | "Étale-isogeny-induced $\iota_{\mathrm{full}}(E') = 0$ always implies $v_p(R_\gamma(E')) \ge 0$ and $v_p(\kappa(E')) \ge 2$ (even if $p \mid \mathrm{Tam}(E')$)." | **11/16** $p \mid \mathrm{Tam}(E')$ targets with $\iota_{\mathrm{full}}(E') = 0$ fail $v_p(R_\gamma) \ge 0$ (e.g., `994g3`, `1378d2`, `1147b2` at $p=5$), and **5/16** fail $v_p(\kappa) \ge 2$: **`12292a2`** ($p=3, \mathrm{Tam}=3, v_3(\kappa)=1$), **`12860b2`** ($p=3, \mathrm{Tam}=6, v_3(R)=-1, v_3(\kappa)=1$), **`42549d2`** ($p=5, \mathrm{Tam}=5, v_5(R)=-1, v_5(\kappa)=1$), **`31988a2`**, **`39530f2`**. | $p \nmid \mathrm{Tam}(E')$ is strictly necessary; a bad prime $\ell$ with $p \mid c_\ell(E')$ injects a $1/p$ local height pole into $G_{E'}$ even when $\mathbf{z}_{E'} \in p\mathbb{Z}_p^r$. |
| **F3** | "Under $p \nmid \mathrm{Tam}(E')$ and $p \nmid \#E'(\mathbb{Q})_{\mathrm{tors}}$, $\iota_{\mathrm{full}}(E') = 0$ forces $a = 0$ unconditionally (no mixed-index $\iota$-drop without $p \mid \mathrm{Tam}$)." | **`37b1^(-239)`** ($a=1, \iota:0\to 0$) and **`91b1^(-239)`** ($a=1, \iota:1\to 0$, mixed-index $\iota$-drop!), both $p=3, r=2, \mathrm{Tam}=(2,2), \mathrm{tors}=(1,1)$, 3-saturated, with $\dim_{\mathbb{F}_3}(\operatorname{Cl}(\mathbb{Q}(\sqrt{-239}))/\langle[\mathfrak{p}_3]\rangle) = 1$. | True unconditionally iff $p \nmid \#(\operatorname{Cl}(L)/\langle[\mathfrak{p}]:\mathfrak{p}\mid p\rangle)$ — in particular for all rational $p$-torsion kernels ($L = \mathbb{Q}$); in general $0 \le a - \iota_{\mathrm{full}}(E') \le \dim_{\mathbb{F}_p}(\operatorname{Cl}(L)/\langle[\mathfrak{p}]\rangle \otimes \mathbb{F}_p)^\psi$ (Theorem 3). |
| **F4** | "An étale $p$-isogeny always preserves or increases $v_p(R_\gamma)$ and $v_p(\kappa)$." | Drops whenever $2a > r$ (for $R_\gamma$) or $2a > r - 1$ (for $\kappa$): e.g. `1058c1->1058c2` ($r=2, p=3, a=1$: $v_3(\kappa): 1\to 0$), `27378j1->27378j2` ($r=2, p=7, a=1$: $v_7(\kappa): 1\to 0$), `8228d1->8228d2` ($r=2, a=2$: $v_3(R): 0\to -2, v_3(\kappa): 4\to 1$), `48734b1->48734b2` ($r=3, p=3, a=2$: $v_3(R): -2\to -3, v_3(\kappa): 4\to 2$). | Exact shifts $v_p(R_\gamma') - v_p(R_\gamma) = r - 2a$ and $v_p(\kappa') - v_p(\kappa) = r - 1 - 2a$ (Theorem 1(3)). |
| **F5** | "The étale $p$-isogeny $\iota = 0$ mechanism requires rational $p$-torsion on the source $E$ (or $\#\Sha_{\mathrm{an}}(E') = p^2$)." | Torsion-free, non-rational-kernel, $\#\Sha_{\mathrm{an}} = (1,1)$, $a = 0$ $\iota$-drops across $p \in \{3, 5, 7\}$: **`1083a1->1083a2`** ($p=7, r=1, \mathrm{Tam}=(1,1)$), **`1682a1->1682a2`** ($p=5, r=1, \mathrm{Tam}=(4,4)$), **`1183a1->1183a2`** ($p=3, r=1, \mathrm{Tam}=(2,2)$), **`13351b2->13351b3`** ($p=3, r=2, \mathrm{tors}=(1,1), \mathrm{Tam}=(12,4)$), and **`87362bm1->87362bm2`** ($p=5, r=2, \mathrm{tors}=(1,1), \mathrm{Tam}=(40,8)$). | Requires only an étale $p$-isogeny (even with $\ker(\phi) \not\subset E(\mathbb{Q})$) and $a = 0$ (or a class-group / Tamagawa mixed-index drop). |

---

## 7. Summary of PARI/GP 2.19.1 Verification Receipts

All scripts and raw logs live under [`verified_data/etale_isogeny/`](../verified_data/etale_isogeny/) and replay offline against committed `*_gp.txt` inputs:

| Receipt / Script | Scope | Key Verified Outcome |
|---|---|---|
| `analyze_11_classes.py` / `.gp` / `.log` | All 11 Experiment 8 isogeny classes (27 curves, 32 directed $p$-isogeny edges, $p \in \{3, 5, 7\}$, ranks 1–2) | **32/32** match all 5 exact identities ($s_2, \lambda, G, R_\gamma, \kappa$) to **24–28 digits** (`n = 28`); exact $a, \iota_{\mathrm{gen}}, \iota_{\mathrm{full}}, \mathrm{Tam}, \mathrm{tors}$ catalogued. |
| `sweep_inputs.py`, `hunt_edge_cases.py`, `probe_edge_cases.py`, `build_summary.py` | **898 distinct directed $p$-isogeny edges** across Cremona ranks $1, 2, 3$ and $p \in \{3, 5, 7\}$ (**862** anomalous: 431 étale + 431 connected; **36** non-anomalous controls: 18 étale + 18 connected) | **898/898** match all 5 exact identities (`>= 21` digits on $s_2, \lambda$; `>= 14` digits on $G, R_\gamma, \kappa$; **898/898** exact valuation shifts); **431/431** anomalous étale sources locally split (`0/18` non-anomalous); **431/431** étale $\iota_{\mathrm{full}}(E') \le \iota_{\mathrm{full}}(E)$ & **431/431** connected $\ge$; **253/253** direct `polrootspadic` fiber check of $Q \in \mathcal{L}_1(E') \iff Q \in \phi(E(\mathbb{Q}_p))$; **117/117** $p \nmid \mathrm{Tam}(E')\#E'(\mathbb{Q})_{\mathrm{tors}}$ satisfy $a = \iota_{\mathrm{full}}(E') \in \{0, 1\}$ (`92` with $(0,0)$, `25` with $(1,1)$); **17** double-good-Tamagawa $a = 0$ examples across $p \in \{3, 5, 7\}$; **16** $p \mid \mathrm{Tam}(E')$ $\iota = 0$ targets (**11** with $v_p(R) < 0$, **5** with $v_p(\kappa) < 2$). |
| `inspect_class_group_witnesses.gp` / `.log` | Explicit $D = -239$ rank-2 quadratic twists `37b1^(-239)` and `91b1^(-239)` ($p=3, \mathrm{Tam}=(2,2), \mathrm{tors}=(1,1)$) | Both certified rank `[2, 2]` and **3-saturated**; both have $a = 1, \iota_{\mathrm{full}}(E') = 0$, attaining $a - \iota_{\mathrm{full}}(E') = 1 = \dim_{\mathbb{F}_3}(\operatorname{Cl}(\mathbb{Q}(\sqrt{-239}))/\langle[\mathfrak{p}_3]\rangle)$; `91b1^(-239)` exhibits a double-good-Tamagawa mixed-index $\iota$-drop ($1 \to 0$). |
| `verify_cl_and_chains.py` / `.gp` / `.log` | Maximal-order $\operatorname{Cl}(\mathcal{O}_L)/\langle[\mathfrak{p}_3]\rangle$ for fundamental $D \equiv 1 \pmod 3$ ($-383 \le D \le 321$) + **47** two-step étale $p^2$-isogeny chains (46 at $p=3$, 1 at $p=5$) | Confirms $D = -239$ is the unique discriminant in the scan with $\dim_{\mathbb{F}_3}(\operatorname{Cl}/\langle[\mathfrak{p}_3]\rangle) = 1$ (`ord([p_3]) = 5` in $\mathbb{Z}/15\mathbb{Z}$); **47/47** two-step chains satisfy Corollary 1.1 mod $p^2$ and exact to 22 digits. |
| `summary.json` | Canonical machine-readable summary (LF, sorted keys) | Programmatically aggregates all verified counts above with zero transcription drift. |

---

## 8. Open Sub-Leads for Peer Follow-Up

1. **Primary-text verification of canonical height functoriality at $p = 3$:** Confirm in Mazur–Tate (1983) / Mazur–Stein–Tate (2006) the exact $p = 3$ statement of $\langle \phi(P), \phi(Q) \rangle_{E'} = (\deg \phi)\langle P, Q \rangle_E$ (independently checked here to 14–28 digits on 800+ $p = 3$ edges).
2. **Real quadratic / $p = 5$ class-group witness:** Search for a $p = 5$ quartic cyclic field $L/\mathbb{Q}$ (or real quadratic field at $p = 3$ with $\dim_{\mathbb{F}_3}(\operatorname{Cl}/\langle[\mathfrak{p}_3]\rangle) \ge 1$, e.g. $D > 321$) attaining $a - \iota_{\mathrm{full}}(E') \ge 1$ under $p \nmid \mathrm{Tam}(E')$.
3. **Lean 4 formalization of Theorem 1(3)–(4) & Theorem 2(4):** The pure linear-algebraic block decomposition $G_{E'} = \begin{pmatrix} p G_{11} & G_{12} \\ G_{12}^{\mathsf T} & p^{-1} G_{22} \end{pmatrix}$, $R_\gamma(E') = p^{r-2a} R_\gamma(E)$, and $\kappa(E') = u_\phi^2 p^{r-1-2a} \kappa(E)$ is a clean 100-line extension of `formal/lean4/anomalous_e2_invariance/`.
