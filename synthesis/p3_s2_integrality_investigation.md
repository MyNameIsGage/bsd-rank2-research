# Formal $p = 3$ Katz $s_2$-Integrality, Extension of Theorem C & First-Column Lemma, and Exact $p = 3$ Structural Theorems

**Agent:** Gemini · **Date:** 2026-12-15 · **Status:** Complete proof draft + PARI/GP 2.19.1 verification (ready for independent cross-audit)  
**Verification Scripts & Receipts:** [`verified_data/p3_s2_integrality/`](../verified_data/p3_s2_integrality/) (`extract_cases.py`, `verify_p3_theory.gp`, `verify_p3_theory.log`, `run_exploratory_probes.gp`, `exploratory_probes.log`, `test_split_and_p5.gp`, `test_split_and_p5.log`, `check_913_local_split.py`, `exp8_913_identities.json`)

---

## 1. Executive Summary

In the v2 manuscript (`paper/v2/sha_hecke_rows_v2.tex` §4) and Experiment 1 (`experiments/anomalous_kappa_anomaly/proof.md`), Theorem C (Theorem 4.1) and the First-Column Lemma are proved for $p \ge 5$, while the 913/913 $p = 3$ passes in Experiment 8 (`experiments/anomalous_prime_census/`) stood as numerical evidence only.

This investigation proves that **both Theorem C (in Katz $s_2$-coordinates) and the First-Column Lemma + exact $\kappa$-criterion extend rigorously to $p = 3$**, identifies the **exact four places where the $p \ge 5$ formulas break at $p = 3$**, and establishes **two new companion theorems** discovered while testing the Experiment 8 edge cases:

1. **Katz $s_2$-Integrality & Mod-3 Closed Form (Lemma 2.1):** For every integral Weierstrass model $\mathcal{E}/\mathbb{Z}_3$ with good ordinary reduction at $p = 3$ ($\Delta_E \in \mathbb{Z}_3^\times$, $a_3(E) \equiv b_2 \not\equiv 0 \pmod 3$), Katz's splitting parameter $s^* = s_2(E, 3)$ satisfies
   $$s^* \in \mathbb{Z}_3 \qquad\text{and}\qquad s^* \equiv \frac{b_4}{b_2} \pmod 3,$$
   proved both unconditionally via crystalline Frobenius on the integral basis $\{\omega, \eta = x\omega\}$ of $H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_3)$ and independently from the $[t^2]$ and $[t^4]$ coefficients of the Mazur–Tate ODE.
2. **Exact $E_2$ vs. $s_2$ Obstruction & Theorem C at $p = 3$ (Theorem 3.1):** In $E_2$-coordinates ($e = b_2 - 12 s$), $e^* \in \mathbb{Z}_3$ still holds ($e^* \equiv b_2 \pmod 3$), **but** $v_3(12 L) = 2$ (instead of $1$): shifting $e$ by a unit $\delta_e \in \mathbb{Z}_3^\times$ produces non-integral $s' = s^* - \delta_e/12 \notin \mathbb{Z}_3$ and alters the $3^{-2}$ digit of $R_\gamma$ whenever $v_3(\kappa) = 0$. Parameterizing by $s \in \mathbb{Z}_3$ absorbs the factor of $3$ in $12$ completely, giving $G_{s+\delta_s} = G_s + \frac{\delta_s}{L}\mathbf{z}_P\mathbf{z}_P^{\mathsf T}$ with $\exp(-\frac{\delta_s}{2}z_W^2) \in 1 + 9\mathbb{Z}_3$ (since $2 > \frac{1}{3-1} = \frac{1}{2}$).
3. **First-Column Lemma & Exact $\kappa$-Criterion at $p = 3$ (Theorem 4.1):** Every step of `proof.md` transfers to $p = 3$ (both $m = 3$ and $m = 6$): $v_3(t_W^3/3) \ge 2$ preserves $\lambda_E(W) \equiv t_W \pmod 9$, $v_3(\delta^3/3) \ge 2$ preserves $\log_3(1+\delta) \equiv \delta \pmod 9$, and $3/L \equiv 1 \pmod 3$. Moreover, at $p = 3$ the nonvanishing of the first-column scalar $c = -M^{-1}(s_1(\bar{T}) - a_1) \in \mathbb{F}_3^\times$ admits a 4-line elementary proof via the inflection-point identity $(s_1(\bar{T}) - a_1)^2 \equiv b_2 \equiv 1 \pmod 3$.
4. **Sharp Breakdown Map at $p = 3$ (§5):** In addition to the $E_2$-coordinate shift failure, non-canonical $\sigma_s(t)/t$ ($s \not\equiv s^* \pmod 3$) has an exact $3$-adic pole at $t^4$ ($3 c_4 \equiv -b_2(s - s^*) \pmod 3$), so integrality must be argued on **values**; the auxiliary $p \ge 5$ mod-$p^3$ formal-log truncation $\lambda_E(W) \equiv t_W + \frac{a_1}{2}t_W^2 \pmod{p^3}$ fails on every $v_3(t_W) = 1$ point because $\frac{a_1^2+a_2}{3}t_W^3 \equiv \frac{1}{3}t_W^3 \pmod{27}$ has exact valuation $2$; and $L = \log_3(1+3) \equiv 3\cdot 7 \pmod{27}$ differs from $3(1-3/2) \equiv 3\cdot 4 \pmod{27}$ by the $3^3/3$ term.
5. **New Bonus Theorem — Global $p$-Torsion Log-Divisibility & $v_p(\kappa) \ge 4$ Barrier (Theorem 6.1):** Applying the First-Column Miller argument directly to a global torsion point $U = M T \in E(\mathbb{Q})[p] \setminus \{O\}$ ($p U = O$) proves that whenever $p \ge 3$ is good ordinary, $p \nmid \mathrm{Tam}(E)$, and $E(\mathbb{Q})[p] \ne 0$, every $P \in E(\mathbb{Q})$ satisfies $\lambda_E(P) \in p^2 \mathbb{Z}_p$, forcing $G_s(B) \in M_r(\mathbb{Z}_p)$, $v_p(R_\gamma) \ge 0$, and $v_p(\kappa) \ge 4$ in every rank $r \ge 1$ — explaining `4123c1` ($v_3(\kappa)=6$), `7826f1` ($v_3(\kappa)=4$), and `9842d1` ($v_3(\kappa)=5$), and verified on 18/18 Cremona $3 \nmid \mathrm{Tam}$ curves (with 69/73 $p \mid \mathrm{Tam}$ negative controls failing it).
6. **New Bonus Theorem — Exact $X_0(3)$ Local Splitting Criterion (Theorem 7.1):** For every good ordinary anomalous curve at $p = 3$,
   $$E(\mathbb{Q}_3)[3] \ne 0 \;\Longleftrightarrow\; j(E) \equiv \pm 1 \pmod 9 \;\Longleftrightarrow\; \Delta_E \equiv \pm 1 \pmod 9$$
   ($+1$ for $m = 3$, $-1$ for $m = 6$), proved via Hensel's Lemma on the $X_0(3)$ Hauptmodul $j(t) = (t+27)(t+3)^3/t$ and verified on 2,000/2,000 random $p = 3$ curves and 913/913 Experiment 8 $p = 3$ pairs. By contrast, higher-valuation congruences $v_3(j^2-1) \ge 3$ and $v_3(\Delta^2-1) \ge 3$ are **falsified** as predictors of $v_3(\chi) \ge 2$ (7/15 and 11/15 on split edge cases).

---

## 2. Exact $p = 3$ Formal-Group, $\sigma$-Series, and Katz $s_2$-Integrality

Let $E/\mathbb{Q}_3$ be given by an integral Weierstrass equation
$$y^2 + a_1 x y + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6 \qquad (a_i \in \mathbb{Z}_3)$$
with good ordinary reduction at $p = 3$, so $\Delta_E \in \mathbb{Z}_3^\times$ and $3 \nmid a_3(E)$. Completing the square over $\mathbb{Z}_3$ (valid since $2 \in \mathbb{Z}_3^\times$) via $Y = 2y + a_1 x + a_3$ yields
$$(Y/2)^2 = f(x) := x^3 + \frac{b_2}{4}x^2 + \frac{b_4}{2}x + \frac{b_6}{4} \in \mathbb{Z}_3[x],$$
where $b_2 = a_1^2 + 4a_2$, $b_4 = 2a_4 + a_1 a_3$, $b_6 = a_3^2 + 4a_6$. By Deuring's formula, the Hasse invariant at $p = 3$ is $[x^{p-1}]f^{(p-1)/2} = [x^2]f(x) = b_2/4 \equiv b_2 \pmod 3$, hence
$$a_3(E) \equiv b_2 \pmod 3, \qquad \text{good ordinary} \iff 3 \nmid b_2 \iff 3 \nmid c_4, \qquad \text{anomalous} \iff b_2 \equiv 1 \pmod 3.$$

### Lemma 2.1 (Katz $s_2$-Integrality & Mod-3 Formula)
Let $\mathcal{E}/\mathbb{Z}_3$ be a smooth integral Weierstrass model with good ordinary reduction at $p = 3$, invariant differential $\omega = \frac{dx}{2y+a_1x+a_3}$, and second-kind differential $\eta = x\omega$.
1. $\{\omega, \eta\}$ is a $\mathbb{Z}_3$-basis of $H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_3)$, and the unique unit-root eigenvector of crystalline Frobenius $\phi$ normalized as $\eta + s^*\omega$ satisfies **$s^* \in \mathbb{Z}_3$**.
2. In the formal parameter $t = -x/y$, the odd solution $\sigma_s(t) = t\sum_{k \ge 0} c_k t^k$ ($c_0 = 1$) of $-\left(\frac{1}{\omega}\frac{d}{dt}\right)^2 \log \sigma_s(t) = x(t) + s$ satisfies
   $$c_1 = \frac{1}{2}a_1, \qquad c_2 = \frac{3}{8}a_1^2 + \frac{1}{2}a_2 - \frac{1}{2}s, \qquad c_3 = \frac{5}{16}a_1^3 + \frac{3}{4}a_1(a_2 - s) + \frac{1}{2}a_3,$$
   $$c_4 = \frac{35}{128}a_1^4 + \left(\frac{15}{16}a_2 - \frac{43}{48}s\right)a_1^2 + \frac{29}{24}a_1 a_3 + \frac{3}{8}a_2^2 - \frac{7}{12}a_2 s + \frac{5}{12}a_4 + \frac{1}{8}s^2.$$
   Consequently, whenever $\sigma_{s^*}(t)/t \in 1 + t\mathbb{Z}_3[[t]]$, the integrality of $c_2$ and $c_4$ immediately forces
   $$s^* = \frac{3}{4}a_1^2 + a_2 - 2c_2 \in \mathbb{Z}_3, \qquad 3c_4 \equiv -b_2 s^* + b_4 \equiv 0 \pmod 3 \;\Longrightarrow\; s^* \equiv \frac{b_4}{b_2} \pmod 3.$$
   In particular, $v_3(s^*) \ge 1 \iff 3 \mid b_4$, and $e^* := b_2 - 12 s^* \in \mathbb{Z}_3$ satisfies $e^* \equiv b_2 \pmod 3$ and $e^* \equiv b_2 - 3 b_4/b_2 \pmod 9$.

#### Proof
**(1) Crystalline/de Rham proof of $s^* \in \mathbb{Z}_3$.**
Cover $\mathcal{E}/\mathbb{Z}_3$ by the affine open $U_0 = \mathcal{E} \setminus \{O\}$ and a formal/Zariski neighborhood $U_\infty$ of $O$ with uniformizer $t = -x/y$. Since $x = t^{-2} - a_1 t^{-1} - a_2 - a_3 t - \dots \in t^{-2}\mathbb{Z}_3[[t]]$ and $\omega = (1 + a_1 t + (a_1^2 + a_2)t^2 + \dots)\,dt \in (1 + t\mathbb{Z}_3[[t]])\,dt$, multiplying gives
$$\eta = x\omega = \bigl(t^{-2} + (a_1 - a_1)t^{-1} + O(1)\bigr)\,dt = d(-t^{-1}) + \mathbb{Z}_3[[t]]\,dt.$$
Thus $\eta$ has residue $0$ at $O$ and defines an integral hypercohomology class $[\eta] = (-t^{-1}, \eta, \eta + d(t^{-1})) \in H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_3)$. Its image in $H^1(\mathcal{E}, \mathcal{O}_{\mathcal{E}}) \cong \mathbb{Z}_3$ pairs with $\omega \in H^0(\mathcal{E}, \Omega^1_{\mathcal{E}/\mathbb{Z}_3}) = \mathbb{Z}_3\omega$ via Serre duality as $\operatorname{Res}_O((-t^{-1})\omega) = -1 \in \mathbb{Z}_3^\times$. From the Hodge filtration
$$0 \longrightarrow H^0(\mathcal{E}, \Omega^1_{\mathcal{E}/\mathbb{Z}_3}) \longrightarrow H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_3) \longrightarrow H^1(\mathcal{E}, \mathcal{O}_{\mathcal{E}}) \longrightarrow 0,$$
$\{\omega, \eta\}$ is an integral $\mathbb{Z}_3$-basis of $M := H^1_{\mathrm{dR}}(\mathcal{E}/\mathbb{Z}_3) \cong H^1_{\mathrm{cris}}(\mathcal{E}_{\mathbb{F}_3}/\mathbb{Z}_3)$ (by Berthelot's integral comparison theorem; note divided powers on $(3) \subset \mathbb{Z}_3$ require no $p \ge 5$ condition).

Crystalline Frobenius $\phi$ acts $\mathbb{Z}_3$-linearly on $M$: write $\phi(\omega) = \alpha_{11}\omega + \alpha_{21}\eta$ and $\phi(\eta) = \alpha_{12}\omega + \alpha_{22}\eta$ with $\alpha_{ij} \in \mathbb{Z}_3$. By Mazur's Hodge divisibility ($\phi(F^1 M) \subset p M$ for any smooth proper curve over $\mathbb{Z}_p$), $\alpha_{11}, \alpha_{21} \in 3\mathbb{Z}_3$. Since $\operatorname{tr}(\phi) = a_3(E)$ and $\det(\phi) = 3$, ordinariness gives $\alpha_{22} \equiv a_3(E) \not\equiv 0 \pmod 3$, and the unit root $u \in \mathbb{Z}_3^\times$ of $T^2 - a_3(E)T + 3 = 0$ satisfies $u \equiv \alpha_{22} \pmod 3$. Solving $\phi(\eta + s^*\omega) = u(\eta + s^*\omega)$ in the $\omega$-coordinate gives
$$(u - \alpha_{11}) s^* = \alpha_{12}.$$
Because $u \in \mathbb{Z}_3^\times$ and $\alpha_{11} \in 3\mathbb{Z}_3$, the denominator $u - \alpha_{11}$ is a $3$-adic unit, while $\alpha_{12} \in \mathbb{Z}_3$. Hence $s^* = \alpha_{12}/(u - \alpha_{11}) \in \mathbb{Z}_3$.

**(2) Explicit formal-group ODE expansion.**
Expanding $w = -1/y = t^3 + a_1 t w + a_2 t^2 w + a_3 w^2 + a_4 t w^2 + a_6 w^3$, $x = t/w$, $\omega = dx/(2y + a_1 x + a_3)$, $z = \int \omega$, and integrating $-(d/dz)^2 \log(\sigma_s(z)/z) = x(z) + s - z^{-2}$ twice yields the exact formulas for $c_0, \dots, c_4$ above (machine-checked symbolically in PARI/GP). Notice that in $c_2 = \frac{3a_1^2 + 4a_2 - 4s}{8}$, all denominators are powers of $2 \in \mathbb{Z}_3^\times$; solving gives $s = \frac{3}{4}a_1^2 + a_2 - 2c_2 \in \mathbb{Z}_3$ whenever $c_2 \in \mathbb{Z}_3$. In $c_4$, multiplying by $3$ and reducing modulo $3$ eliminates all $3$-integral terms and leaves
$$3 c_4 \equiv -\frac{43}{16} a_1^2 s + \frac{29}{8} a_1 a_3 - \frac{7}{4} a_2 s + \frac{5}{4} a_4 \equiv -(a_1^2 + a_2) s + (a_1 a_3 + 2 a_4) \equiv -b_2 s + b_4 \pmod 3.$$
Thus $c_4 \in \mathbb{Z}_3 \implies b_2 s \equiv b_4 \pmod 3 \implies s \equiv b_4/b_2 \pmod 3$. $\square$

> **Epistemic note on external inputs at $p = 3$.** Just as in `paper/v2/sha_hecke_rows_v2.tex` §4 and `synthesis/anomalous_e2_invariance.md`, Theorem 3.1 and Theorem 4.1 below take two standard facts from the literature as inputs: (i) Mazur–Tate integrality of the canonical $\sigma$-function $\sigma_{s^*}(t)/t \in 1 + t\mathbb{Z}_3[[t]]$ (Mazur–Tate 1991, Thm. 3.1, where oddness requires only $2 \in \mathbb{Z}_p^\times$, i.e. odd $p \ge 3$), and (ii) the Mazur–Stein–Tate local height formula $H_{s^*}(W) = \frac{2}{L}\log_3(d_W/\sigma_{s^*}(t_W))$ on $\Gamma_1$ (MST 2006 / Harvey 2008). Neither PDF was opened in this session; both are verified independently in §8 across all **108/108** mod-3 good ordinary Weierstrass models through $t^{20}$ (zero denominators) and on **18/18** rank-2 and rank-3 curves against `ellpadicheightmatrix` to 15–21 $3$-adic digits.

---

## 3. Theorem C (Theorem 4.1) in Katz $s_2$-Coordinates at $p = 3$

Let $E/\mathbb{Q}$ be in global minimal Weierstrass form, $p = 3$ a prime of good ordinary reduction, $3 \nmid \mathrm{Tam}(E) = \prod_\ell c_\ell$, $m = \#E(\mathbb{F}_3) = 4 - a_3(E)$, and $L = \log_3(1+3) \in 3\mathbb{Z}_3^\times$. Note that
$$L = 3 - \frac{9}{2} + \frac{27}{3} - \frac{81}{4} + \dots \equiv 21 = 3 \cdot 7 \pmod{27}, \qquad \frac{3}{L} \equiv 1 \pmod 3.$$
For any $s \in \mathbb{Q}_3$, define $\sigma_s(z) := \sigma_{s^*}(z)\exp\!\bigl(-\frac{s - s^*}{2} z^2\bigr)$ and, on $\Gamma_1 = \ker\bigl(\bigoplus \mathbb{Z}P_i \to E(\mathbb{F}_3) \times \prod_\ell E(\mathbb{Q}_\ell)/E^0(\mathbb{Q}_\ell)\bigr)$, set
$$H_s(W) = \frac{2}{L}\log_3\!\frac{d_W}{\sigma_s(t_W)}, \qquad H_s(U) = \frac{1}{n^2}H_s(nU) \quad (nU \in \Gamma_1).$$
Let $G_s$ be the Gram matrix of $\langle U, V\rangle_s = \frac{1}{2}(H_s(U+V) - H_s(U) - H_s(V))$ on $P_1, \dots, P_r$, $R(s) = \det G_s$ (with $R_\gamma = R(s^*)$), $\mathbf{z}_P = (\lambda_E(P_i))_i$, $\kappa = \mathbf{z}_P^{\mathsf T}\operatorname{adj}(G_s)\mathbf{z}_P$, and $[\mathcal{L} : \mathcal{L}_1] = 3^\iota$.

### Theorem 3.1 (Theorem C at $p = 3$ in $s_2$-Coordinates)
Assume $p = 3$ is good ordinary for $E$ and $3 \nmid \mathrm{Tam}(E)$. For every $s, \delta_s \in \mathbb{Z}_3$:
1. **(Rank-one affine shift.)** $G_{s+\delta_s} = G_s + \frac{\delta_s}{L}\mathbf{z}_P\mathbf{z}_P^{\mathsf T}$. Hence
   $$R(s + \delta_s) = R(s) + \frac{\delta_s}{L}\kappa,$$
   and $\kappa = \mathbf{z}_P^{\mathsf T}\operatorname{adj}(G_s)\mathbf{z}_P$ is independent of $s$.
2. **(Denominators.)** $3^{2\iota} G_s \in M_r(\mathbb{Z}_3)$ and $v_3(R(s)) \ge -2\iota$.
3. **(Shift size & invariance.)** $\kappa \in 3^{2-2\iota}\mathbb{Z}_3$, hence
   $$R(s + \delta_s) - R(s) \in 3^{v_3(\delta_s) + 1 - 2\iota}\mathbb{Z}_3.$$
4. **(Index dichotomy.)** $\iota \in \{0, 1\}$, and $\iota = 1$ if and only if $3 \mid m$ (i.e. $m \in \{3, 6\}$) and some $P_i$ reduces in $E(\mathbb{F}_3)$ to a point of order divisible by $3$.

Consequently, for $\iota = 1$, $v_3(R_\gamma) \ge -2$, the $3^{-2}$ digit of $R(s)$ is identical for all $s \in \mathbb{Z}_3$, and $R(s) \bmod \mathbb{Z}_3$ depends only on $s \bmod 3$ (which is explicitly $b_4/b_2 \bmod 3$ by Lemma 2.1); for $\iota = 0$, $v_3(R_\gamma) \ge 0$ and $R(s) \bmod 9$ depends only on $s \bmod 3$.

#### Proof (checking every $p = 3$ valuation bound)
- **Step 0 (Formal group at $p = 3$).** On $E_1(\mathbb{Q}_3)$, $v_3(t_W) = v \ge 1$ and $\lambda_E(W) = t_W + \sum_{k \ge 2} \frac{\alpha_{k-1}}{k}t_W^k$ with $\alpha_{k-1} \in \mathbb{Z}_3$. Check $v_3(t_W^k/k) = kv - v_3(k)$:
  - $k = 2$: $2v \ge v + 1$;
  - $k = 3$: $3v - 1 \ge v + 1$ (attaining $2$ when $v = 1$);
  - $k \ge 4$: $kv - v_3(k) \ge v + (k-1) - \lfloor\log_3 k\rfloor \ge v + 2$.
  Hence $v_3(\lambda_E(W)) = v_3(t_W) \ge 1$ and **$\lambda_E(W) \equiv t_W \pmod{3^2}$** on $E_1(\mathbb{Q}_3)$. Moreover, because $1 > \frac{1}{p-1} = \frac{1}{2}$, the formal exponential converges on $3\mathbb{Z}_3$, giving an isomorphism $\lambda_E : E_1(\mathbb{Q}_3) \xrightarrow{\sim} 3\mathbb{Z}_3$; in particular $E_1(\mathbb{Q}_3)$ is $3$-torsion-free, $\lambda_E(\mathcal{L}_1) \subset 3\mathbb{Z}_3$, and $\lambda_E(\mathcal{L}) \subset 3^{1-\iota}\mathbb{Z}_3$.
- **Step 1 (Shift & convergence of $\exp$).** For $W \in \Gamma_1$ and $\delta_s \in \mathbb{Z}_3$, put $u = -\frac{\delta_s}{2}z_W^2$. Since $2 \in \mathbb{Z}_3^\times$, $v_3(u) = v_3(\delta_s) + 2v_3(z_W) \ge 2 > \frac{1}{3-1} = \frac{1}{2}$. For every $k \ge 1$,
  $$v_3\!\left(\frac{u^k}{k!}\right) = k v_3(u) - \frac{k - s_3(k)}{2} \ge k v_3(u) - \frac{k - 1}{2} \ge v_3(u) \ge 2,$$
  so $\exp(u) \in 1 + 3^{v_3(\delta_s)+2}\mathbb{Z}_3 \subset 1 + 9\mathbb{Z}_3$ and $\log_3(\exp(u)) = u$. Therefore $H_{s+\delta_s}(W) = H_s(W) - \frac{2}{L}(-\frac{\delta_s}{2}z_W^2) = H_s(W) + \frac{\delta_s}{L}\lambda_E(W)^2$. Homogeneity, polarization, and the Matrix Determinant Lemma yield (1).
- **Step 2 (Integrality on $\Gamma_1$, argued on values).** For $W \in \Gamma_1$, $d_W/t_W = -B_W/A_W \in \mathbb{Z}_3^\times$, so $\log_3(d_W/t_W) \in 3\mathbb{Z}_3$. By Mazur–Tate integrality of the canonical series $\sigma_{s^*}(t)/t \in 1 + t\mathbb{Z}_3[[t]]$, we have $\sigma_{s^*}(t_W)/t_W \in 1 + 3\mathbb{Z}_3$. By Lemma 2.1, $s^* \in \mathbb{Z}_3$, so for any $s \in \mathbb{Z}_3$ we have $s - s^* \in \mathbb{Z}_3$, and by Step 1 $\exp(-\frac{s - s^*}{2}z_W^2) \in 1 + 9\mathbb{Z}_3$. Multiplying yields $\sigma_s(t_W)/t_W \in 1 + 3\mathbb{Z}_3$, hence $\log_3(\sigma_s(t_W)/t_W) \in 3\mathbb{Z}_3$ and $H_s(W) \in \frac{2}{L}\cdot 3\mathbb{Z}_3 = \mathbb{Z}_3$. Since $2 \in \mathbb{Z}_3^\times$, polarization keeps $\langle\,,\rangle_s$ $\mathbb{Z}_3$-valued on $\mathcal{L}_1$.
- **Step 3 (Hasse bound & index).** By Hasse's bound $|a_3| \le 2\sqrt{3} < 3.47$, so $m = 4 - a_3 \le 7 < 9 = 3^2$, forcing $v_3(m) \le 1$ (specifically $m = 3$ for $a_3 = 1$, $m = 6$ for $a_3 = -2$). Since $3 \nmid \mathrm{Tam}(E)$, $\mathcal{L}/\mathcal{L}_1 \hookrightarrow E(\mathbb{F}_3)[3^\infty]$ is $0$ or $\mathbb{Z}/3\mathbb{Z}$, giving (4).
- **Step 4 (Adapted basis).** Identical to `paper/v2/sha_hecke_rows_v2.tex` Thm. 4.1 (and machine-checked for arbitrary prime $p$ in `Theorem41.lean`): $G_f = D^{-1} G_1 D^{-1}$ with $G_1 \in M_r(\mathbb{Z}_3)$ gives (2), and $\kappa = 3^{-2\iota}(D\mathbf{z}_f)^{\mathsf T}\operatorname{adj}(G_1)(D\mathbf{z}_f) \in 3^{2-2\iota}\mathbb{Z}_3$ combined with $v_3(\delta_s/L) = v_3(\delta_s) - 1$ gives (3). $\square$

---

## 4. First-Column Lemma and Exact $\kappa$-Criterion at $p = 3$

Assume $p = 3$ is good ordinary anomalous ($a_3 \in \{1, -2\}$, $m \in \{3, 6\}$), $3 \nmid \mathrm{Tam}(E)$, and $\iota = 1$ on the chosen generator subgroup $\langle P_1, \dots, P_r \rangle$. Fix an adapted unimodular basis $f = P S$ ($S \in \mathrm{GL}_r(\mathbb{Z})$) with $D = \operatorname{diag}(3, 1, \dots, 1)$, $A = D S^{\mathsf T} G_s S D \in M_r(\mathbb{Z}_3)$, $w = D S^{\mathsf T}\mathbf{z}_P / 3 \in \mathbb{Z}_3^r$, and $d = \det A = 9 R(s)$.

### Theorem 4.1 (First-Column Lemma & Exact $\kappa$-Criterion at $p = 3$)
Let $M = \operatorname{lcm}(m/3, \{c_\ell\}) \in \mathbb{Z}_3^\times$, $U = M f_1$, $\bar{T} = -\bar{U} \in E(\mathbb{F}_3)[3] \setminus \{O\}$, and let $s_1(\bar{T})$ be the tangent slope of $E_{\mathbb{F}_3}$ at $\bar{T}$.
1. **(Elementary flex nonvanishing.)** $(s_1(\bar{T}) - a_1)^2 \equiv b_2 \equiv 1 \pmod 3$, so
   $$c := -M^{-1}\bigl(s_1(\bar{T}) - a_1\bigr) \in \{\pm 1\} = \mathbb{F}_3^\times.$$
2. **(First-Column Lemma.)** For every $s \in \mathbb{Z}_3$, $A e_1 \equiv c w \pmod 3$.
3. **(Exact $\kappa$-Criterion.)** In every rank $r \ge 1$,
   $$v_3(\kappa) \ge 1 \;\Longleftrightarrow\; v_3(R_\gamma) \ge -1 \;\lor\; E(\mathbb{Q}_3)[3] \ne 0.$$
   Moreover, in the nonsplit case $v_3(R_\gamma) = -1$ forces $v_3(\kappa) = 1$, and when both mechanisms hold $v_3(\kappa) \ge 2$.

#### Proof
**(1) Elementary flex nonvanishing at $p = 3$.** Over $\mathbb{F}_3$, complete the square via $Y = 2y + a_1 x + a_3$, giving $Y^2 = f(x) = x^3 + b_2 x^2 - b_4 x + b_6$ (since $4 \equiv 1, 2 \equiv -1 \pmod 3$). Because $\bar{T} = (x_0, Y_0)$ has exact order $3$, $Y_0 \ne 0$ and $\bar{T}$ is an inflection point (tangent line $Y = Y_0 + \mu(x - x_0)$ meets $Y^2 = f(x)$ to order $3$ at $x_0$). Expanding $(Y_0 + \mu(x - x_0))^2 - f(x)$ at $x_0$, the quadratic term vanishes iff $\mu^2 = \frac{1}{2}f''(x_0) = b_2 \equiv 1 \pmod 3$. Finally, differentiating $Y = 2y + a_1 x + a_3$ gives $\mu = 2 s_1(\bar{T}) + a_1 \equiv -(s_1(\bar{T}) - a_1) \pmod 3$, whence $(s_1(\bar{T}) - a_1)^2 \equiv \mu^2 \equiv b_2 \equiv 1 \pmod 3$.

**(2) First-Column Lemma at $p = 3$.** Since $A \bmod 3$ is independent of $s \in \mathbb{Z}_3$ by Theorem 3.1(1) ($A_{s+\delta_s} = A_s + \frac{9\delta_s}{L}ww^{\mathsf T} \equiv A_s \pmod 3$), it suffices to work at $s = s^*$. Since $m \in \{3, 6\}$, $m/3 \in \{1, 2\}$ is prime to $3$, so $M = \operatorname{lcm}(m/3, \{c_\ell\}) \in \mathbb{Z}_3^\times$, $U = M f_1 \in \bigcap_\ell E^0(\mathbb{Q}_\ell)$, and $\bar{U}$ has order $3$.
- Let $F \in \mathbb{Q}(E)^\times$ have $\operatorname{div}(F) = 3[-U] - [-3U] - 2[O]$, scaled to be a unit at the generic point of the special fiber at $3$. By Conrad Thm. 5.5 (which holds for all primes $\ell$, including $\ell = 2, 3$), the global denominator identity gives for $V \in \Gamma_1 \setminus \{O, \pm 3U\}$:
  $$\frac{d_{3U+V}}{d_{3U-V}} = \pm\left(\frac{d_{U+V}}{d_{U-V}}\right)^3 \frac{F(-V)}{F(V)}.$$
- On the open formal disk $v_3(t) > 0$, $h(X) := F(X)\,\sigma_{s^*}(X + 3U)\,\sigma_{s^*}(X)^2$ lies in $\mathbb{Z}_3[[t]]^\times$ by Weierstrass preparation: $F$ has no zeros on the open disk, a simple pole at $-3U$ cancelled by the Weierstrass-degree-1 factor $\sigma_{s^*}(t +_E t_{3U})$, and a double pole at $O$ cancelled by $\sigma_{s^*}(t)^2$; its reduction $\bar{h} = \bar{F}\,\bar{\sigma}^3$ has nonzero constant term.
- Since $\sigma_{s^*}$ is odd and $p - 1 = 2$ is even, $h(-V)/h(V) = \frac{F(-V)\sigma_{s^*}(3U-V)}{F(V)\sigma_{s^*}(3U+V)}$, so polarizing gives
  $$2\langle 3U, V \rangle_{s^*} = \frac{3}{L}\log_3\!\left(\frac{d_{U+V}}{d_{U-V}}\right) + \frac{1}{L}\log_3\!\left(\frac{h(-V)}{h(V)}\right).$$
- **Critical $p = 3$ checks:**
  1. $U \pm V \equiv \bar{U} \ne O \pmod 3 \implies d_{U\pm V} \in \mathbb{Z}_3^\times \implies \log_3(d_{U+V}/d_{U-V}) \in 3\mathbb{Z}_3$. Since $v_3(3/L) = 0$, the first term lies in $3\mathbb{Z}_3$.
  2. Write $h(t) = h_0 + h_1 t + \dots \in \mathbb{Z}_3[[t]]^\times$. Since $v_3(t_V) \ge 1$ and $t_{-V} = -t_V - a_1 t_V^2 - \dots \equiv -t_V \pmod 9$, we have $h(-V)/h(V) = 1 + \delta$ with $\delta \equiv -2(h_1/h_0)t_V \pmod 9$ and $v_3(\delta) \ge 1$. **At $p = 3$, $\log_3(1 + \delta) \equiv \delta \pmod 9$ still holds** because the cubic term $\delta^3/3$ has valuation $3v_3(\delta) - 1 \ge 2$ (and $v_3(\delta^k/k) \ge 4$ for $k \ge 4$).
  3. By Step 0 of Theorem 3.1, $\lambda_E(V) \equiv t_V \pmod 9$, and $3/L \equiv 1 \pmod 3$, so dividing by $L$ gives
     $$2\langle 3U, V\rangle_{s^*} \equiv -2\frac{h_1}{h_0}\frac{\lambda_E(V)}{L} \pmod 3.$$
  4. Modulo $3$, $\bar{F}$ has divisor $3[\bar{T}] - 3[O]$, so up to a constant in $\mathbb{F}_3^\times$ it is the tangent line $\ell_{\bar{T},\bar{T}} = y - y_{\bar{T}} - s_1(\bar{T})(x - x_{\bar{T}}) = -t^{-3}\bigl(1 + (s_1(\bar{T}) - a_1)t + O(t^2)\bigr)$. Since $\bar{h} = \bar{F}\bar{\sigma}^3$ and $d(\bar{\sigma}^3) = 0$ in characteristic $3$, $h_1/h_0 \equiv s_1(\bar{T}) - a_1 \pmod 3$.
- Evaluating at $V = M(f D)_i \in \Gamma_1$ (using $2V$ for $V = 3U$ by bilinearity) and dividing by $2 M^2 \in \mathbb{Z}_3^\times$ yields $A_{1i} \equiv c w_i \pmod 3$ with $c = -M^{-1}(s_1(\bar{T}) - a_1) \in \mathbb{F}_3^\times$.

**(3) Exact $\kappa$-criterion.** Because $\lambda_E : E_1(\mathbb{Q}_3) \xrightarrow{\sim} 3\mathbb{Z}_3$ is an isomorphism (Step 0), $w_1 = \lambda_E(U)/M \equiv 0 \pmod 3 \iff 3U \in 3E_1(\mathbb{Q}_3) \iff E(\mathbb{Q}_3)[3] \ne 0$. The remaining algebraic/valuation consequences ($\kappa = d\chi + 9 u^{\mathsf T}\operatorname{adj}(A)u$, $\bar\chi = \bar w_1 / c$, criterion, nonsplit $v_3(R_\gamma) = -1 \implies v_3(\kappa) = 1$, double-mechanism $v_3(\kappa) \ge 2$) are pure $\mathbb{Z}_p$-linear algebra valid for every prime $p$ (already formalized with zero $p \ge 5$ assumption in `formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/KappaCriterion.lean`). $\square$

---

## 5. Exact Breakdown Map: Where $p \ge 5$ Statements Fail at $p = 3$

Although the core theorems survive intact at $p = 3$ in $s_2$-coordinates, **four specific $p \ge 5$ formulas break sharply at $p = 3$**:

| Component | $p \ge 5$ statement | Exact $p = 3$ behavior & sharp obstruction |
|---|---|---|
| **1. $E_2$-shift invariance** (`thm:e2`(1),(3)) | $R(e+\delta) - R(e) \in p^{v_p(\delta)+1-2\iota}\mathbb{Z}_p$; $e \bmod p$ fixes $R \bmod \mathbb{Z}_p$ | **Fails:** $v_3(12 L) = 2$, so $v_3(R(e+\delta)-R(e)) = v_3(\delta) + v_3(\kappa) - 2$. A unit shift $\delta_e = 1$ shifts $s$ by $-1/12 \notin \mathbb{Z}_3$ and **changes the $3^{-2}$ digit** whenever $v_3(\kappa) = 0$ (verified on all 3 rank-3 `neither` curves `25751a1`, `30815a1`, `31814a1`). Moreover $e \equiv b_2 \pmod 3$ carries zero digits of $s_2 \bmod 3$; one needs $e \bmod 9$ (equivalently $s_2 \bmod 3$). |
| **2. Non-canonical $\sigma_s(t)$ power series** | $\sigma_s(t)/t$ develops $1/p$ pole at $t^{p+1}$ ($t^6$ at $p=5$) | **Pole drops to $t^4$:** $3 c_4 \equiv -b_2(s - s^*) \pmod 3$, so $v_3(c_4) = -1$ for every $s \not\equiv s^* \pmod 3$ (verified 108/108). Step 2 must argue on **values** via $\sigma_s(t_W) = \sigma_{s^*}(t_W)\exp(-\frac{s-s^*}{2}z_W^2) \in t_W(1 + 3\mathbb{Z}_3)$. |
| **3. Mod-$p^3$ formal-log truncation** (`proof.md` §"Numerator check") | $\lambda_E(W) \equiv t_W + \frac{a_1}{2}t_W^2 \pmod{p^3}$ for $v_p(t_W) \ge 1$ | **Fails on every $v_3(t_W) = 1$ point:** $\lambda_E(W) = t_W + \frac{a_1}{2}t_W^2 + \frac{a_1^2 + a_2}{3}t_W^3 + O(3^4)$, and for anomalous $p = 3$ we have $a_1^2 + a_2 \equiv b_2 \equiv 1 \pmod 3$, so the cubic term has exact valuation $2$ (verified on all 6/6 rank-3 $v_3(t_W)=1$ points). The mod-$27$ correction is $\lambda_E(W) \equiv t_W + \frac{a_1}{2}t_W^2 + \frac{a_1^2+a_2}{3}t_W^3 \pmod{27}$. (Note: $\lambda_E(W) \equiv t_W \pmod 9$ and $H(W) \equiv -(a_W^2-1)/3 \pmod 3$ still hold!) |
| **4. Cyclotomic log $L \bmod p^3$** | $L = \log_p(1+p) \equiv p(1 - p/2) \pmod{p^3}$ | **Extra $p^3/p$ term:** $L = 3 - \frac{9}{2} + \frac{27}{3} + O(3^4) \equiv 21 = 3 \cdot 7 \pmod{27}$, vs. $3(1-3/2) \equiv 12 = 3 \cdot 4 \pmod{27}$. Does not affect $3/L \equiv 1 \pmod 3$ or mod-$9$ split Fermat quotients (where $v_3(\log_3 a_W) \ge 2$). |

---

## 6. Bonus Theorem 1: Global $p$-Torsion Log-Divisibility & the $v_p(\kappa) \ge 4$ Barrier

Investigating the three Experiment 8 rational 3-torsion curves (`4123c1`, `7826f1`, `9842d1`) revealed that on every $\iota_{\mathrm{gen}} = 1$ lift, $A e_1 \equiv \mathbf{0} \pmod 3$, forcing $w \equiv \mathbf{0} \pmod 3$ by the First-Column Lemma. Running the First-Column Miller proof directly on a global $p$-torsion point yields a clean global theorem:

### Theorem 6.1 (Global $p$-Torsion Log-Divisibility & $v_p(\kappa) \ge 4$ Barrier)
Let $E/\mathbb{Q}$ be an elliptic curve, $p \ge 3$ a prime of good ordinary reduction with $p \nmid \mathrm{Tam}(E)$, and suppose **$E(\mathbb{Q})[p] \ne 0$**. Then:
1. **$\lambda_E(P) \in p^2 \mathbb{Z}_p$ for every rational point $P \in E(\mathbb{Q})$.**
2. For any linearly independent $P_1, \dots, P_r \in E(\mathbb{Q})$ ($r \ge 1$) and any $s \in \mathbb{Z}_p$:
   $$G_s(P_1, \dots, P_r) \in M_r(\mathbb{Z}_p), \qquad v_p(R_\gamma) \ge 0, \qquad \mathbf{z}_P \in p^2 \mathbb{Z}_p^r, \qquad v_p(\kappa) \ge 4,$$
   and $R(s + \delta_s) - R(s) \in p^{v_p(\delta_s) + 3}\mathbb{Z}_p$.

#### Proof
Let $T \in E(\mathbb{Q})[p] \setminus \{O\}$ and $M = \operatorname{lcm}(\{c_\ell\}) \in \mathbb{Z}_p^\times$. Then $U := M T \in E(\mathbb{Q})[p] \setminus \{O\}$ lies in $\bigcap_\ell E^0(\mathbb{Q}_\ell)$, reduces to order $p$ in $E(\mathbb{F}_p)$ (as $E_1(\mathbb{Q}_p)$ is $p$-torsion-free), and satisfies **$p U = O$ globally**.

Let $F \in \mathbb{Q}(E)^\times$ have $\operatorname{div}(F) = p[-U] - p[O]$, scaled to be a $p$-unit at the generic point of the special fiber. For any $V \in \Gamma_1 \setminus \{O\}$, the global denominator identity (Conrad Thm. 5.5) with $pU = O$ gives
$$\frac{F(-V)}{F(V)} = \pm\left(\frac{d_{U+V}}{d_{U-V}}\right)^{-p}.$$
Setting $h(X) := F(X)\,\sigma_{s^*}(X)^p \in \mathbb{Z}_p[[t]]^\times$, oddness of $\sigma_{s^*}$ gives $\sigma_{s^*}(-V)^p = -\sigma_{s^*}(V)^p$, hence
$$\frac{h(-V)}{h(V)} = -\frac{F(-V)}{F(V)} = \pm\left(\frac{d_{U+V}}{d_{U-V}}\right)^{-p}.$$
Taking $\frac{1}{L}\log_p$ of both sides, the right-hand side is $-\frac{p}{L}\log_p(d_{U+V}/d_{U-V}) \equiv 0 \pmod p$ (since $d_{U\pm V} \in \mathbb{Z}_p^\times$), while the left-hand side is $\equiv -2\frac{h'(0)}{h(0)}\frac{\lambda_E(V)}{L} \pmod p$ with $\frac{h'(0)}{h(0)} \in \mathbb{F}_p^\times$ (same nonvanishing as Theorem 4.1). Thus $\lambda_E(V)/L \equiv 0 \pmod p$, i.e. **$\lambda_E(V) \in p^2 \mathbb{Z}_p$** for all $V \in \Gamma_1$.

Because $\bar{T}$ generates $E(\mathbb{F}_p)[p]$ and $p \nmid \mathrm{Tam}(E)$, the subgroup $\Gamma_1 + E(\mathbb{Q})[p] \subset E(\mathbb{Q})$ has finite index prime to $p$. Since $\lambda_E$ vanishes on $E(\mathbb{Q})[p]$, it follows that $\lambda_E(P) \in p^2 \mathbb{Z}_p$ for every $P \in E(\mathbb{Q})$. Finally, shifting each $P_i$ by a suitable multiple of $T$ produces a basis $\widetilde{P}_i = P_i - c_i T$ with $\iota_{\mathrm{gen}}(\widetilde{P}) = 0$ and identical heights and logarithms ($G_s(\widetilde{P}) = G_s(P)$, $\mathbf{z}_{\widetilde{P}} = \mathbf{z}_P$). By Theorem 3.1 ($\iota = 0$), $G_s \in M_r(\mathbb{Z}_p)$ and $v_p(R_\gamma) \ge 0$; since $\mathbf{z}_P \in p^2\mathbb{Z}_p^r$, $\kappa = \mathbf{z}_P^{\mathsf T}\operatorname{adj}(G_s)\mathbf{z}_P \in p^4 \mathbb{Z}_p$. $\square$

**Remark (Why $p = 3$ is the sole nontrivial case over $\mathbb{Q}$).** By Mazur's torsion theorem, an odd prime $p$ with $E(\mathbb{Q})[p] \ne 0$ must satisfy $p \in \{3, 5, 7\}$. In Tate's normal form for $5$-torsion ($b = u/v$, $\gcd(u, v) = 1$), $\Delta = u^5 v^5 (u^2 - 11uv - v^2)$ and every prime $\ell \mid uv$ is split multiplicative of type $I_{5k}$ with $5 \mid c_\ell$; thus good reduction at $5$ and $5 \nmid \mathrm{Tam}(E)$ forces $u, v \in \{\pm 1\}$, yielding only the rank-$0$ curve `11a3`. Similarly for $7$-torsion ($d = u/v$), $\Delta = u^7 v^7 (u - v)^7 (u^3 - 8u^2 v + 5uv^2 + v^3)$ has $7 \mid \mathrm{Tam}(E)$ whenever $u, v, u-v$ is divisible by any prime $\ell \ne 7$. Thus over $\mathbb{Q}$ with $\operatorname{rank}(E/\mathbb{Q}) \ge 1$, Theorem 6.1 is non-vacuous specifically at $p = 3$ (while holding at $p = 3, 5, 7$ over number fields).

---

## 7. Bonus Theorem 2: Exact $X_0(3)$ Local Splitting Criterion at $p = 3$

Inspired by Astra's $p = 5, m = 10$ local splitting criterion ($E(\mathbb{Q}_5)[5] \ne 0 \iff 25 \mid c_6$), we prove the exact $p = 3$ analogue covering **both** $m = 3$ and $m = 6$:

### Theorem 7.1 (Exact $p = 3$ Local Splitting Criterion)
Let $E/\mathbb{Q}_3$ be an elliptic curve with good ordinary anomalous reduction at $p = 3$ ($v_3(\Delta_E) = 0$, $a_3(E) \equiv b_2 \equiv 1 \pmod 3$). Then:
1. $m = 3 \iff \Delta_E \equiv +1 \pmod 3 \iff j(E) \equiv +1 \pmod 3$, and $m = 6 \iff \Delta_E \equiv -1 \pmod 3 \iff j(E) \equiv -1 \pmod 3$.
2. The following are equivalent:
   $$E(\mathbb{Q}_3)[3] \ne 0 \;\Longleftrightarrow\; j(E) \equiv \pm 1 \pmod 9 \;\Longleftrightarrow\; \Delta_E \equiv \pm 1 \pmod 9$$
   (with $+1$ when $m = 3$ and $-1$ when $m = 6$).

#### Proof
1. Over $\mathbb{F}_3$, $c_4 = b_2^2 - 24 b_4 \equiv 1 \pmod 3$, so $c_4^3 \equiv 1 \pmod 9$ (as $(1 + 3k)^3 \equiv 1 \pmod 9$) and $j(E) = c_4^3/\Delta_E \equiv \Delta_E^{-1} \pmod 9$. Notice also that $\Delta_E \bmod 9$ is invariant under all $\mathbb{Z}_3$-Weierstrass changes since $u^{12} \equiv 1 \pmod 9$ for $u \in \mathbb{Z}_3^\times$. On $Y^2 = f(x)$ over $\mathbb{F}_3$, $\Delta_E \equiv 1 \pmod 3$ iff $f$ has $0$ or $3$ roots in $\mathbb{F}_3$; since $m \in \{3, 6\}$ cannot be divisible by $4$, $2 \nmid m \iff m = 3 \iff \Delta_E \equiv +1 \pmod 3$, and $2 \mid m \iff m = 6 \iff \Delta_E \equiv -1 \pmod 3$.
2. Let $C = \widehat{E}[3] \subset E[3]$ be the canonical subgroup. Inertia acts on $C$ via the mod-$3$ cyclotomic character $\chi_3 \ne 1$, so $C(\mathbb{Q}_3) = \{O\}$. Because $a_3(E) \equiv 1 \pmod 3$, $\operatorname{Gal}(\overline{\mathbb{Q}}_3/\mathbb{Q}_3)$ acts trivially on the étale quotient $E[3]/C$. Hence $E(\mathbb{Q}_3)[3] \ne 0$ iff $E[3]$ admits a **non-canonical** $\mathbb{Q}_3$-rational cyclic subgroup $C' \ne C$ of order $3$.
3. Because $j(E) \in \mathbb{Z}_3^\times$ avoids $j = 0, 1728$ (both $\equiv 0 \pmod 3$), $\operatorname{Aut}(E) = \{\pm 1\}$, so the four cyclic $3$-subgroups correspond $\operatorname{Gal}(\overline{\mathbb{Q}}_3/\mathbb{Q}_3)$-equivariantly to the four roots of the $X_0(3)$ Hauptmodul equation $j(t) = (t + 27)(t + 3)^3 / t$ (verified identically via $\Phi_3(j(t), j(729/t)) = 0$):
   $$P_j(t) := (t + 27)(t + 3)^3 - j t = t^4 + 36 t^3 + 270 t^2 + (756 - j) t + 729 = 0.$$
   Its $3$-adic Newton polygon has one root of valuation $6$ (the canonical subgroup $C$) and three unit roots of valuation $0$ (the three non-canonical subgroups).
   - **($\Rightarrow$)** If $P_j(t) = 0$ has a root $t \in \mathbb{Z}_3^\times$, then $j = (1 + 27/t)(t + 3)^3 \equiv t^3 \pmod 9$. Every cube in $(\mathbb{Z}/9\mathbb{Z})^\times$ is $\equiv \pm 1 \pmod 9$, so $j \equiv \pm 1 \pmod 9$.
   - **($\Leftarrow$)** Suppose $j = u + 9a$ with $u \in \{\pm 1\}$ and $a \in \mathbb{Z}_3$. Divide $P_j(t)$ by $t$ and substitute $t = u + 3k$:
     $$g(u + 3k) := \frac{P_j(u + 3k)}{u + 3k} = (u + 3k)^3 + 36(u + 3k)^2 + 270(u + 3k) + (756 - u - 9a) + \frac{729}{u + 3k}.$$
     Reducing modulo $27$ gives $g(u + 3k) \equiv (u + 9k) + 9 - (u + 9a) = 9(k + 1 - a) \pmod{27}$. Defining $h(k) := \frac{1}{9}g(u + 3k)$ on $\mathbb{Z}_3$, we have $h(k) \equiv k + 1 - a \pmod 3$ and $h'(k) \equiv u^2 = 1 \not\equiv 0 \pmod 3$. By Hensel's Lemma there is a unique $k \in \mathbb{Z}_3$ with $h(k) = 0$, giving a non-canonical unit root $t = u + 3k \in \mathbb{Z}_3^\times$, hence $E(\mathbb{Q}_3)[3] \ne 0$. $\square$

---

## 8. Independent PARI/GP 2.19.1 Verification & Edge-Case Receipts

All claims above were verified cleanly in PARI/GP 2.19.1 and Python (scripts and raw logs in `verified_data/p3_s2_integrality/`):

### 8.1 Exhaustive Mod-3 Models & Symbolic ODE (`verify_p3_theory.gp` Part 1)
- Across all $3^5 = 243$ Weierstrass tuples $[a_1, a_2, a_3, a_4, a_6] \in \{0, 1, 2\}^5$, exactly **108** have good ordinary reduction at $p = 3$ and **54** are anomalous ($a_3 \equiv 1 \pmod 3$, giving 108 order-3 points).
- **108/108** pass: $v_3(s_2) \ge 0$, $s_2 \equiv b_4/b_2 \pmod 3$, canonical $\sigma_{s_2}(t)/t \in 1 + t\mathbb{Z}_3[[t]]$ through $t^{18}$ (`bad_sig_can = 0`), and non-canonical $s_2 + 1$ has exact pole $v_3(c_4) = -1$ (`bad_sig_noncan_c4 = 0`).
- **108/108** order-3 points on all **54/54** anomalous mod-3 models satisfy $(s_1(\bar{T}) - a_1)^2 \equiv 1 \pmod 3$ (`bad_flex = 0`).

### 8.2 All 15 Rank-3 $p = 3$ Curves from Experiment 8 (`verify_p3_theory.gp` Part 2)
On all **15/15** rank-3 $p = 3$ curves (`13766a1`–`31814a1`, spanning all 4 buckets: 3 `neither`, 5 `pure_regulator`, 3 `pure_local_torsion`, 4 `both`):
- **Independent ODE $\sigma$-height match:** Computing $G_{s^*}$ directly from the formal ODE series $\sigma_{s^*}(t)$ (zero calls to `ellpadicheight`) agrees with PARI `ellpadicheightmatrix` to **15–21 $3$-adic digits** on 15/15 curves.
- **$s_2$-shift vs. $E_2$-shift:** On 15/15 curves, $v_3(R(s^*+1)-R(s^*)) = v_3(\kappa)-1$, $v_3(R(s^*+3)-R(s^*)) = v_3(\kappa)$, and $v_3(R(e^*+1)-R(e^*)) = v_3(\kappa)-2$. On all **3/3** `neither` curves (`25751a1`, `30815a1`, `31814a1`, $v_3(R)=-2, v_3(\kappa)=0$), a unit $E_2$-shift $\delta_e = 1$ gives $v_3(\Delta R) = -2$, **breaking the $3^{-2}$ digit**, whereas $\delta_s = 1$ gives $v_3(\Delta R) = -1$ (preserving it).
- **First-Column Lemma & mod-3 Fermat quotient:** **15/15** pass $A e_1 \equiv c_{\mathrm{flex}} w \pmod 3$ with $c_{\mathrm{flex}} \in \{1, 2\}$ and $H(W) \equiv -(a_W^2 - 1)/3 \pmod 3$.
- **Mod-27 formal-log breakdown:** On all **6/6** curves where $v_3(t_W) = 1$ (`13766a1`, `18745a1`, `25751a1`, `30064c1`, `30376a1`, `30815a1`), the $p \ge 5$ truncation $t_W + \frac{a_1}{2}t_W^2$ fails mod $27$ with exact error valuation `2`, whereas adding $\frac{a_1^2+a_2}{3}t_W^3$ passes on **15/15** (error valuations `4`–`17`).

### 8.3 Three Rational 3-Torsion Rank-2 Curves & Global $p$-Torsion Probe (`verify_p3_theory.gp` Part 3, `run_exploratory_probes.gp` Probe 1)
| Curve | $v_3(G)$ | $v_3(R_\gamma)$ | $(v_3(z_1), v_3(z_2))$ | $v_3(\kappa)$ | ODE match | Lifts $(\iota=0 / \iota=1)$ | FC on $\iota=1$ lifts | Exact Miller ratio |
|---|---:|---:|---|---:|---:|---|---:|---:|
| `4123c1` | `0` | `0` | `(2, 3)` | `6` | `19` digits | `1 / 8` | `8/8` | `1` |
| `7826f1` | `0` | `0` | `(2, 2)` | `4` | `20` digits | `1 / 8` | `8/8` | `1` |
| `9842d1` | `0` | `1` | `(2, 2)` | `5` | `20` digits | `1 / 8` | `8/8` | `1` |

- **Cremona global $p$-torsion scan ($N < 10{,}000$, rank $\ge 1$, good ordinary at $p \in \{3, 5, 7\}$):**
  - **$p \nmid \mathrm{Tam}(E)$:** **18/18** curves (all at $p = 3$; 0 exist at $p = 5, 7$ as explained in §6) satisfy $\min_i v_3(\lambda_E(P_i)) \ge 2$, $v_3(G) \ge 0$, $v_3(R_\gamma) \ge 0$, and $v_3(\kappa) \ge 4$ (`ok_pass = 18/18`).
  - **$p \mid \mathrm{Tam}(E)$ negative controls:** **69/73** curves violate both $\lambda_E(P) \in p^2\mathbb{Z}_p$ and $v_p(\kappa) \ge 4$ (including `91b2`, `124a1`, `130a1`, and Experiment 8's excluded rank-2 curve `1862a1/3` with `tors=3, tam=6, v_3(G)=-1, v_3(R)=-1, v_3(kappa)=2`), confirming $p \nmid \mathrm{Tam}(E)$ is strictly necessary.

### 8.4 $m = 3$ Curves, $3 \mid \mathrm{Tam}$ Controls, and $X_0(3)$ Splitting Check (`verify_p3_theory.gp` Part 4, `test_split_and_p5.gp`, `check_913_local_split.py`)
- **Sample $m = 3$ rank-2 curves (`12/12`) & notable curves (`6/6`, incl. corank-2 `15040bk1`, `19844d1` and rank-1 `46462a1`):** All **18/18** pass $v_3(s_2) \ge 0$, First-Column Lemma (`v_fc >= 1`), and exact $\kappa$-criterion (`18/18`).
- **All 10 excluded $3 \mid \mathrm{Tam}$ curves from Experiment 8:** All **10/10** still satisfy $v_3(s_2) \ge 0$ (local at $3$), while **7/10** violate Theorem C's $v_3(R) \ge -2$ / $v_3(\kappa) \ge 0$ bounds (`v_3(R) = -3, v_3(kappa) = -1` on `1324a1, 1325e1, 1436a1, 1732a1, 2035c1`; `v_3(R) = -4, v_3(kappa) = -2` on `2038a1` with $\mathrm{Tam} = 9$).
- **Theorem 7.1 ($X_0(3)$ local splitting):**
  - **2,000/2,000** random good ordinary anomalous $p = 3$ curves (`1,003` with $m = 3$, `997` with $m = 6$, `660` split): `0` exceptions for $j \equiv \pm 1 \pmod 9$, $\Delta \equiv \pm 1 \pmod 9$, and exact sign by $m$.
  - **913/913** Experiment 8 $p = 3$ pairs (`159` with $m = 3$, `754` with $m = 6$, `313` split): `0` exceptions for $b_2 \equiv 1 \pmod 3$, $v_3(s_2) \ge 1 \iff 3 \mid b_4$, $E(\mathbb{Q}_3)[3] \ne 0 \iff \Delta_E \equiv \pm 1 \pmod 9 \iff j(E) \equiv \pm 1 \pmod 9$, and exact sign by $m$ (`exp8_913_identities.json`).
- **Falsified second-digit analogue (`test_split_and_p5.gp` Test 2):** Unlike $p = 5, m = 10$ ($v_5(c_6) \ge 3 \iff v_5(\chi) \ge 2$), on the 15 split non-global-torsion edge cases at $p = 3$, $v_3(j^2 - 1) \ge 3$ matches $v_3(\chi) \ge 2$ on only **7/15** and $v_3(\Delta^2 - 1) \ge 3$ on only **11/15** (e.g., `22696a1` has $v_3(\chi) = 3$ with $v_3(j^2 - 1) = 2$, while `433a1` has $v_3(\chi) = 1$ with $v_3(j^2 - 1) = v_3(\Delta^2 - 1) = 3$).
