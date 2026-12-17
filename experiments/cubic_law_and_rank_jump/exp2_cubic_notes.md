# Objective 2: Algebraic Derivation, Coordinate-Invariant Cross-Height Operator, and Higher $\pi$-adic / Mod-$p^2$ Analysis of the $(-1/2)^r$ Two-Variable Ratio Law

**Worktree / Branch:** `BSD_Gemini` (`gemini-track`)  
**Artifact Directory:** `experiments/cubic_law_and_rank_jump/`  

> **Epistemic and Precision Hygiene Statement**
> - Every mathematical and computational claim in this document carries an explicit epistemic tag: `[PROVED]`, `[CITED]`, `[VERIFIED NUMERICALLY]`, `[CONJECTURE / LEAD]`, or `[FALSIFIED]`.
> - **Separation of Exact Algebraic Arithmetic vs. Floating-Point Recognitions:**
>   - **Exact algebraic, symbolic, and $p$-adic computations:** All symbolic polynomial determinant checks, power-series parity checks, Galois trace/norm identities in $\mathbb{Q}(\zeta_p)$ (`exp2_cubic_taylor_check.gp`), PARI/GP modular symbols $S_E(\psi_p^k)$, and $O(p^8)$ Mazur–Tate $\sigma_p$-function height matrices (`exp2_cubic_algebraic_heights.json`) are exact integer, rational, or $p$-adic calculations.
>   - **Floating-point numerical recognitions:** All degree-4 Rankin–Selberg central values $L(E/F, \chi_{\mathfrak{p}}^k, 1)$ (evaluated to 41–43 decimal digits via a 180-bit fixed-point Bessel-$K_1$ functional-equation integrator in `exp2_cubic_highprec_lval_modp2.py`) and quadratic-twist central values $L(E^{D_F}, \psi_p^{-k}, 1)$ (evaluated at 57-digit working precision in PARI/GP `lfun`), together with their integer recognitions in $\mathbb{Z}[\zeta_p]$ via `lindep` (residuals $1.12 \times 10^{-43}$ to $3.90 \times 10^{-42}$ across all Galois conjugates), are strictly tagged `[VERIFIED NUMERICALLY]` and are never claimed as unconditional algebraic certificates.
> - **Separation of Published Literature vs. Preprints and Conjectures:**
>   - Published foundational results — Mazur–Tate–Teitelbaum (1986) `[CITED]`, Schneider (1985) `[CITED]`, Perrin-Riou (1992, 1993) `[CITED]`, Hida (1988) `[CITED]`, Rubin (1992) `[CITED]`, Bertolini–Darmon (1996, 2001) `[CITED]`, Nekovář (*Selmer Complexes*, Astérisque 310, 2006) `[CITED]`, and Disegni (2017) `[CITED]` — are strictly separated from the unrefereed preprint of Calonge Fabregat (`arXiv:2611.09192`) `[CITED]`, which is referenced solely as motivation for testing rank-$(2+1)$ two-variable $p$-adic height determinants.
>   - Unconditional algebraic theorems on two-variable power series, block height determinants, Gauss sums, and Euler-factor cancellations (`[PROVED]`) are explicitly separated from the two-variable $p$-adic Birch and Swinnerton-Dyer leading-term conjecture (`[CITED]` / `[CONJECTURE / LEAD]`), which remains open in rank $r \ge 2$. No claim of unconditional finiteness of $\Sha$ is made.

---

## 1. Exact Normalization Audit and Two-Variable $p$-adic $L$-Function Setup

### 1.1 Characters, Completions, and Gauss Sums (`[PROVED]`)

Let $E/\mathbb{Q}$ be a modular elliptic curve of conductor $N_E$ and root number $w(E) \in \{\pm 1\}$. Let $F = \mathbb{Q}(\sqrt{D_F})$ be an imaginary quadratic field of fundamental discriminant $D_F = -d < 0$ with $\gcd(N_E, D_F) = 1$, complex conjugation $\tau \in \mathrm{Gal}(F/\mathbb{Q})$, different $\mathfrak{d}_{F/\mathbb{Q}} = (\sqrt{D_F})$, and quadratic Dirichlet character $\chi_{D_F} = \left(\frac{D_F}{\cdot}\right)$. Let $p \ge 5$ be a prime of good ordinary reduction for $E$ ($p \nmid N_E$, $p \nmid a_p(E)$) that splits in $F$:
$$p \mathcal{O}_F = \mathfrak{p} \bar{\mathfrak{p}}, \qquad \mathfrak{p} \neq \bar{\mathfrak{p}}, \qquad \bar{\mathfrak{p}} = \tau(\mathfrak{p}),$$
and assume $p \nmid h_F$ (in all Wave 3 and Wave 4 test cases, $h_F = 1$). Let $\alpha_p \in \mathbb{Z}_p^\times$ denote the unique $p$-adic unit root of $X^2 - a_p(E) X + p = 0$ ($\alpha_p \equiv a_p(E) \pmod p$), and set $\beta_p = p / \alpha_p$.

1. **Order-$p$ Dirichlet character $\psi_p$ and exact Gauss sum `[PROVED]`:**  
   For $u \in (\mathbb{Z}/p^2\mathbb{Z})^\times$, Fermat's congruence yields $u^{p-1} \equiv 1 + p\, e(u) \pmod{p^2}$, defining a surjective homomorphism $e : (\mathbb{Z}/p^2\mathbb{Z})^\times \to \mathbb{Z}/p\mathbb{Z}$ with kernel $\mu_{p-1}(\mathbb{Z}/p^2\mathbb{Z})$ and value
   $$(1 + p)^{p-1} \equiv 1 + (p - 1)p \equiv 1 - p \pmod{p^2} \quad\Longrightarrow\quad e(1 + p) \equiv -1 \pmod p.$$
   Fixing $\zeta_p = e^{2\pi i / p}$, the character $\psi_p(u) := \zeta_p^{e(u)}$ is a primitive even ($\psi_p(-1) = +1$) Dirichlet character of conductor $p^2$ and order $p$ satisfying $\psi_p(1 + p) = \zeta_p^{-1}$. For every $k \in \{1, \dots, p-1\}$, its Gauss sum admits the exact closed form (`[PROVED]`, verified in `exp2_cubic_taylor_check.gp`):
   $$\tau(\psi_p^k) := \sum_{u \in (\mathbb{Z}/p^2\mathbb{Z})^\times} \psi_p^k(u)\, e^{2\pi i u / p^2} = p\, \psi_p^k(k)\, e^{2\pi i k / p^2}, \qquad \overline{\tau(\psi_p^k)} = \tau(\psi_p^{-k}) = p\, \psi_p^{-k}(k)\, e^{-2\pi i k / p^2}.$$
   *Proof:* Writing $u \equiv a(1 + pb) \pmod{p^2}$ with $a \in \{1, \dots, p-1\}$ and $b \in \{0, \dots, p-1\}$, one has $\psi_p^k(a(1+pb)) = \psi_p^k(a)\zeta_p^{-kb}$ and $e^{2\pi i a(1+pb)/p^2} = e^{2\pi i a/p^2}\zeta_p^{ab}$. Summing over $b$ yields $\sum_{b=0}^{p-1} \zeta_p^{(a-k)b} = p\,\delta_{a,k}$; for $k = 1$, $\psi_p(1) = 1$, giving $\tau(\psi_p) = p\,e^{2\pi i / p^2}$. $\square$

2. **Single-prime ray class character $\chi_{\mathfrak{p}}$ and cyclotomic norm character $\chi_{\mathrm{cyc}}$ `[PROVED]`:**  
   **Lemma 1.1 (`[PROVED]`).** *For every imaginary quadratic field $F$ and every odd prime $p$ splitting in $F$, $\#\mathcal{O}_F^\times \mid (p - 1)$.*  
   *Proof:* If $D_F = -4$, $\left(\frac{-4}{p}\right) = +1 \implies 4 \mid (p-1)$; if $D_F = -3$, $\left(\frac{-3}{p}\right) = +1$ and $2 \mid (p-1) \implies 6 \mid (p-1)$; if $D_F < -4$, $\#\mathcal{O}_F^\times = 2 \mid (p-1)$. $\square$

   Consequently, under the canonical completion isomorphism $\iota_{\mathfrak{p}} : (\mathcal{O}_F/\mathfrak{p}^2)^\times \xrightarrow{\sim} (\mathbb{Z}/p^2\mathbb{Z})^\times$, the character $\psi_p \circ \iota_{\mathfrak{p}}$ vanishes identically on the global unit group $\mathcal{O}_F^\times$. Since $p \nmid h_F$, it defines a unique order-$p$ ray class character $\chi_{\mathfrak{p}} : \mathrm{Cl}_F(\mathfrak{p}^2) \to \mu_p$ of conductor $\mathfrak{p}^2$ (unramified at $\bar{\mathfrak{p}}$). Its $\tau$-conjugate $\chi_{\bar{\mathfrak{p}}} := \chi_{\mathfrak{p}} \circ \tau$ has conductor $\bar{\mathfrak{p}}^2$ with $\iota_{\bar{\mathfrak{p}}}(\alpha) \equiv \iota_{\mathfrak{p}}(\tau\alpha) \pmod{p^2}$. For every principal ideal $(\alpha)$ coprime to $p$, $N_{F/\mathbb{Q}}(\alpha) = \alpha\,\tau(\alpha) \equiv \iota_{\mathfrak{p}}(\alpha)\iota_{\bar{\mathfrak{p}}}(\alpha) \pmod{p^2}$, proving the exact character factorization (`[PROVED]`):
   $$\chi_{\mathrm{cyc}} := \psi_p \circ N_{F/\mathbb{Q}} = \chi_{\mathfrak{p}} \cdot \chi_{\bar{\mathfrak{p}}} : \mathrm{Cl}_F(\mathfrak{p}^2 \bar{\mathfrak{p}}^2) \longrightarrow \mu_p.$$

3. **Exact audit of the Wave 3 / Wave 4 tested quantities (`[PROVED]`):**  
   Let $\Omega_1(E) = \text{`E.omega[1]`}$ and $\Omega_1(E^{D_F}) = \text{`Ed.omega[1]`}$ denote the real Néron periods on minimal Weierstrass models of $E$ and its quadratic twist $E^{D_F}$. In `mission1b_analytic_cubic_engine.py` and `frontier1c_cubic_ratio_verify.py`, the algebraic special values and $p$-adic $L$-evaluations are defined by:
   $$S_E := \frac{\tau(\psi_p)\, L(E, \psi_p^{-1}, 1)}{\Omega_1(E)}, \qquad S_{E^{D_F}} := \frac{\tau(\psi_p)\, L(E^{D_F}, \psi_p^{-1}, 1)}{\Omega_1(E^{D_F})}, \qquad A_{\chi_{\mathfrak{p}}} := \frac{\overline{\tau(\psi_p)}\, L(E/F, \chi_{\mathfrak{p}}, 1)}{\Omega_1(E)\,\Omega_1(E^{D_F})},$$
   and
   $$L_p^{\mathrm{W4}}(\chi_{\mathrm{cyc}}) := \alpha_p^{-4}\, S_E \cdot S_{E^{D_F}}, \qquad L_p^{\mathrm{W4}}(\chi_{\mathfrak{p}}^{-1}) := \alpha_p^{-2}\, E_{\bar{\mathfrak{p}}}(\chi_{\mathfrak{p}}^{-1})\, A_{\chi_{\mathfrak{p}}},$$
   where $E_{\bar{\mathfrak{p}}}(\chi_{\mathfrak{p}}^{-1}) := (1 - \alpha_p^{-1}\chi_{\mathfrak{p}}(\bar{\mathfrak{p}}))(1 - \alpha_p^{-1}\chi_{\mathfrak{p}}^{-1}(\bar{\mathfrak{p}}))$, so that the Wave 3/4 analytic ratio is
   $$R_{\mathrm{Wave4}} := \frac{L_p^{\mathrm{W4}}(\chi_{\mathfrak{p}}^{-1})}{L_p^{\mathrm{W4}}(\chi_{\mathrm{cyc}})} = \frac{\bigl(\alpha_p - \chi_{\mathfrak{p}}(\bar{\mathfrak{p}})\bigr)\bigl(\alpha_p - \chi_{\mathfrak{p}}^{-1}(\bar{\mathfrak{p}})\bigr)\, A_{\chi_{\mathfrak{p}}}}{S_E \cdot S_{E^{D_F}}} \in \mathbb{Q}(\zeta_p).$$
   Notice the critical duality in the complex $L$-function arguments: because $L_p(E/F, \Phi)$ interpolates $L(E/F, \Phi^{-1}, 1)$, the product $S_E S_{E^{D_F}} \propto L(E/F, \psi_p^{-1} \circ N_{F/\mathbb{Q}}, 1)$ evaluates the two-variable $p$-adic $L$-function at $\Phi_1 = \chi_{\mathrm{cyc}} = \chi_{\mathfrak{p}}^{+1}\chi_{\bar{\mathfrak{p}}}^{+1}$, whereas $A_{\chi_{\mathfrak{p}}} \propto L(E/F, \chi_{\mathfrak{p}}^{+1}, 1) = L(E/F, (\chi_{\mathfrak{p}}^{-1})^{-1}, 1)$ evaluates it at $\Phi_2 = \chi_{\mathfrak{p}}^{-1}\chi_{\bar{\mathfrak{p}}}^{0}$.

### 1.2 Two-Variable Interpolation Formula and Exact Phase Reconciliation (`[CITED]` + `[PROVED]`)

Let $F_\infty / F$ be the $\mathbb{Z}_p^2$-extension of $F$ with Galois group $\Gamma_F = \mathrm{Gal}(F_\infty / F) \cong \mathbb{Z}_p^2$, and let $\Lambda(\Gamma_F) = \mathbb{Z}_p[[\Gamma_F]]$ be the two-variable Iwasawa algebra. By Hida (1988) `[CITED]`, Perrin-Riou (1988, 1995) `[CITED]`, and Disegni (2017, Theorem A and §4) `[CITED]`, there exists a two-variable $p$-adic $L$-function $L_p^{\mathrm{can}}(E/F) \in \Lambda(\Gamma_F) \otimes_{\mathbb{Z}_p} \mathbb{Q}_p$ (lying in $\Lambda(\Gamma_F)$ up to a prime-to-$p$ period ratio when the residual representation is irreducible) characterized on finite-order characters $\Phi : \Gamma_F \to \overline{\mathbb{Q}}^\times$ of conductor $\mathfrak{f}(\Phi) = \mathfrak{p}^{n_{\mathfrak{p}}}\bar{\mathfrak{p}}^{n_{\bar{\mathfrak{p}}}}$ by the interpolation law
$$L_p^{\mathrm{can}}(E/F, \Phi) = e_{\mathfrak{p}}(\Phi)\, e_{\bar{\mathfrak{p}}}(\Phi)\, \frac{\tau_F(\Phi)\, L(E/F, \Phi^{-1}, 1)}{\Omega_{E/F}},$$
where:
- $\Omega_{E/F} = C_\Omega(E, F)\,\Omega_1(E)\Omega_1(E^{D_F})$ is the canonical Bianchi/Néron period of $E/F$, where $C_\Omega(E, F) \in \mathbb{Q}^\times$ depends only on $(E, F)$ and is completely independent of $\Phi$;
- For $v \in \{\mathfrak{p}, \bar{\mathfrak{p}}\}$, the Panchishkin / Coates–Perrin-Riou local $p$-adic multiplier is (`[CITED]`, `[PROVED]` equivalence using $\beta_p / p = \alpha_p^{-1}$):
  $$e_v(\Phi) = \begin{cases} \alpha_p^{-n_v} & \text{if } n_v \ge 1 \text{ ($\Phi$ ramified at $v$)}, \\[4pt] \bigl(1 - \alpha_p^{-1} \Phi^{-1}(\mathrm{Frob}_v)\bigr)\bigl(1 - (\beta_p/p)\Phi(\mathrm{Frob}_v)\bigr) = \bigl(1 - \alpha_p^{-1}\Phi^{-1}(v)\bigr)\bigl(1 - \alpha_p^{-1}\Phi(v)\bigr) & \text{if } n_v = 0 \text{ ($\Phi$ unramified at $v$)}; \end{cases}$$
- $\tau_F(\Phi)$ is the global Hecke Gauss sum of $\Phi$ with respect to the canonical additive character $\psi_F = \psi_{\mathbb{Q}} \circ \mathrm{Tr}_{F/\mathbb{Q}}$ of conductor $\mathfrak{d}_{F/\mathbb{Q}}^{-1}$.

**Proposition 1.2 (Exact Conversion Between Wave 3/4 Rational Gauss Sums and Canonical Hecke Gauss Sums) `[PROVED]`.**  
*Define $e_{N_E}, e_{|D_F|}, e_{\bar{\mathfrak{p}}} \in \mathbb{Z}/p\mathbb{Z}$ by $\psi_p(N_E) = \zeta_p^{e_{N_E}}$, $\psi_p(|D_F|) = \zeta_p^{e_{|D_F|}}$, and $\chi_{\mathfrak{p}}(\bar{\mathfrak{p}}) = \zeta_p^{e_{\bar{\mathfrak{p}}}}$. Then:*
1. *At $\Phi_2 = \chi_{\mathfrak{p}}^{-1}$ (conductor $\mathfrak{p}^2$), changing additive denominator from $p^2 = \mathfrak{p}^2\bar{\mathfrak{p}}^2$ to $\mathfrak{d}_{F/\mathbb{Q}}\mathfrak{p}^2$ gives*
   $$\tau_F(\chi_{\mathfrak{p}}^{-1}) = \chi_{\mathfrak{p}}(\mathfrak{d}_{F/\mathbb{Q}})^{-1}\, \chi_{\mathfrak{p}}(\bar{\mathfrak{p}})^{+2}\, \overline{\tau(\psi_p)} = \zeta_p^{-\frac{1}{2} e_{|D_F|} + 2 e_{\bar{\mathfrak{p}}}}\, \overline{\tau(\psi_p)}$$
   *(where $\frac{1}{2} \equiv \frac{p+1}{2} \pmod p$, choosing the sign of $\sqrt{D_F} \bmod \mathfrak{p}^2$ consistently with $\chi_{\mathfrak{p}}(\sqrt{D_F})^2 = \psi_p(-|D_F|) = \psi_p(|D_F|) = \zeta_p^{e_{|D_F|}}$ since $\psi_p(-1) = +1$).*
2. *At $\Phi_1 = \chi_{\mathrm{cyc}} = \psi_p \circ N_{F/\mathbb{Q}}$ (conductor $p^2 \mathcal{O}_F$), using the coprime-conductor Gauss-sum multiplication identity $\tau(\psi_p \chi_{D_F}) = \psi_p(|D_F|)^{+1}\tau(\psi_p)\tau(\chi_{D_F}) = \zeta_p^{+e_{|D_F|}}\tau(\psi_p)\tau(\chi_{D_F})$ (verified directly to $10^{-26}$ in `exp2_cubic_taylor_check.gp`), the canonical Gauss-sum factor differs from $\tau(\psi_p)^2$ by $\Phi_1(\mathfrak{d}_{F/\mathbb{Q}}) = \psi_p(|D_F|) = \zeta_p^{+e_{|D_F|}}$.*
3. *Under the two-variable functional equation on the trivial tame branch (characters $\Phi$ factoring through the pro-$p$ quotient $\Gamma_F \cong \mathbb{Z}_p^2$, so $\Phi(\mathfrak{N}_{E/F})^{1/2} \in \Lambda(\Gamma_F)^\times$ is uniquely defined for odd $p$; `[CITED]` Hida 1988; Perrin-Riou 1988; Disegni 2017),*
   $$L_p^{\mathrm{can}}(E/F, \Phi^{-1}) = w(E/F)\, \Phi(\mathfrak{N}_{E/F})\, L_p^{\mathrm{can}}(E/F, \Phi), \qquad \mathfrak{N}_{E/F} = N_E \mathcal{O}_F,$$
   *the functional-equation-symmetrized $p$-adic $L$-function*
   $$\widetilde{L}_p(E/F, \Phi) := \Phi(\mathfrak{N}_{E/F})^{1/2}\, L_p^{\mathrm{can}}(E/F, \Phi)$$
   *satisfies $\widetilde{L}_p(E/F, \Phi^{-1}) = w(E/F)\,\widetilde{L}_p(E/F, \Phi)$ and relates to $R_{\mathrm{Wave4}}$ by the exact root-of-unity phase (`[PROVED]`):*
   $$R_{\mathrm{sym}} := \frac{\widetilde{L}_p(E/F, \chi_{\mathfrak{p}}^{-1})}{\widetilde{L}_p(E/F, \chi_{\mathrm{cyc}})} = \zeta_p^{-m_{\mathrm{hit}}}\, R_{\mathrm{Wave4}}, \qquad m_{\mathrm{hit}} \equiv \frac{3}{2}\, e_{N_E} + \frac{3}{2}\, e_{|D_F|} - 2\, e_{\bar{\mathfrak{p}}} \pmod p.$$

*Proof of the exponent $m_{\mathrm{hit}}$:* The period constant $C_\Omega(E, F)$ cancels identically between numerator and denominator. Combining (1) with $\Phi_2(N_E\mathcal{O}_F)^{1/2} = \psi_p^{-1}(N_E)^{1/2} = \zeta_p^{-\frac{1}{2}e_{N_E}}$ multiplies $L_p^{\mathrm{W4}}(\chi_{\mathfrak{p}}^{-1})$ by $\zeta_p^{2e_{\bar{\mathfrak{p}}} - \frac{1}{2}e_{|D_F|} - \frac{1}{2}e_{N_E}}$. Combining (2) with $\Phi_1(N_E\mathcal{O}_F)^{1/2} = \psi_p(N_E^2)^{1/2} = \zeta_p^{+e_{N_E}}$ multiplies $L_p^{\mathrm{W4}}(\chi_{\mathrm{cyc}})$ by $\zeta_p^{+e_{|D_F|} + e_{N_E}}$. Dividing the numerator multiplier by the denominator multiplier yields $\zeta_p^{2e_{\bar{\mathfrak{p}}} - \frac{3}{2}e_{|D_F|} - \frac{3}{2}e_{N_E}} = \zeta_p^{-m_{\mathrm{hit}}}$. Because $\zeta_p \equiv 1 \pmod \pi$ for $\pi = \zeta_p - 1$, one has $\zeta_p^{m_{\mathrm{hit}}} \equiv 1 \pmod \pi$, so $R_{\mathrm{Wave4}} \equiv R_{\mathrm{sym}} \pmod \pi$ unconditionally while differing at $O(\pi)$ whenever $m_{\mathrm{hit}} \not\equiv 0 \pmod p$. $\square$

---

## 2. Exact Origin of the Universal $(-1/2)^r$ Prefactor and Complete Scalar Cancellation

### 2.1 Iwasawa Algebra Coordinates and the Integral Symmetric Coordinate $u_{\mathfrak{p}}$ (`[PROVED]`)

A crucial $p$-adic subtlety occurs when specializing two-variable series at finite-order characters of order $p$: because $\log_p(\zeta_p) = 0$, one cannot define character coordinates via $\log_p(\Phi(\gamma))$, nor can one substitute $T = \zeta_p - 1 = \pi$ into the non-integral logarithmic power series $\log(1 + T) = \sum_{m \ge 1} (-1)^{m-1} T^m / m$ (whose $m = p$ term $-\pi^p / p$ has valuation $v_\pi(-\pi^p / p) = p - (p - 1) = 1$, causing the series to sum to $0$). Instead, all specializations must take place inside the integral Iwasawa algebra $\Lambda(\Gamma_F) \cong \mathbb{Z}_p[[T_{\mathfrak{p}}, T_{\bar{\mathfrak{p}}}]]$.

Since $F$ is imaginary quadratic and $p \ge 5$, $\mathcal{O}_F^\times$ is finite of prime-to-$p$ order dividing $p - 1$, so $\mathcal{O}_F^\times \cap (U_1(\mathfrak{p}) \times U_1(\bar{\mathfrak{p}})) = \{1\}$. Because $p \nmid h_F$, global class field theory gives an exact isomorphism of pro-$p$ groups (`[PROVED]`):
$$\mathrm{rec}_F : (1 + p\mathbb{Z}_p)_{\mathfrak{p}} \times (1 + p\mathbb{Z}_p)_{\bar{\mathfrak{p}}} \xrightarrow{\;\sim\;} \Gamma_F = \mathrm{Gal}(F_\infty / F).$$
Set $\gamma_{\mathfrak{p}} := \mathrm{rec}_F(1 + p, 1)$ and $\gamma_{\bar{\mathfrak{p}}} := \mathrm{rec}_F(1, 1 + p) = \tau \gamma_{\mathfrak{p}} \tau^{-1}$ (using the geometric reciprocity convention matching Mazur–Tate polynomials, under which $\chi_{\mathfrak{p}}(\gamma_{\mathfrak{p}}) = \psi_p(1 + p) = \zeta_p^{-1}$; switching to arithmetic reciprocity sends $\zeta_p^{-1} \mapsto \zeta_p$, negating both coordinates simultaneously and leaving every ratio unchanged). Define the Iwasawa variables
$$T_{\mathfrak{p}} := \gamma_{\mathfrak{p}} - 1, \qquad T_{\bar{\mathfrak{p}}} := \gamma_{\bar{\mathfrak{p}}} - 1, \qquad T_c := \frac{T_{\mathfrak{p}} + T_{\bar{\mathfrak{p}}}}{2}, \qquad T_a := \frac{T_{\mathfrak{p}} - T_{\bar{\mathfrak{p}}}}{2} \in \Lambda(\Gamma_F)$$
(noting $2 \in \mathbb{Z}_p^\times$ since $p$ is odd).

To preserve both $p$-adic integrality in $\mathbb{Z}_p[[T_{\mathfrak{p}}, T_{\bar{\mathfrak{p}}}]]$ and exact oddness under the group-inversion involution $\iota : \gamma \mapsto \gamma^{-1}$ ($1 + T \mapsto (1 + T)^{-1}$), introduce the **integral symmetric coordinate** (`[PROVED]`):
$$u(T) := (1 + T)^{1/2} - (1 + T)^{-1/2} = T - \frac{1}{2} T^2 + \frac{3}{8} T^3 - \frac{5}{16} T^4 + \dots \in \mathbb{Z}_p[[T]],$$
and set
$$u_{\mathfrak{p}} := u(T_{\mathfrak{p}}), \qquad u_{\bar{\mathfrak{p}}} := u(T_{\bar{\mathfrak{p}}}), \qquad u_c := \frac{u_{\mathfrak{p}} + u_{\bar{\mathfrak{p}}}}{2}, \qquad u_a := \frac{u_{\mathfrak{p}} - u_{\bar{\mathfrak{p}}}}{2} \in \Lambda(\Gamma_F).$$

**Theorem 2.1 (All-Orders Coordinate Ratio Identity in $\mathbb{Z}[\zeta_p]$) `[PROVED]`.**  
1. *Because the binomial coefficients $\binom{\pm 1/2}{m}$ have denominators equal to powers of $2$, $u(T) \in \mathbb{Z}_p[[T]]$ for every odd prime $p$, with $u(T) \equiv T \pmod{T^2}$, so $\mathbb{Z}_p[[T_c, T_a]] = \mathbb{Z}_p[[u_c, u_a]]$ is an equality of integral formal power series rings, and any power series $F \in \mathbb{Z}_p[[T_c, T_a]]$ has the exact same leading homogeneous form at $(0, 0)$ in $(u_c, u_a)$, $(T_c, T_a)$, and $(\log(1+T_c), \log(1+T_a))$.*
2. *Under $\iota : \gamma \mapsto \gamma^{-1}$, $u_{\mathfrak{p}} \mapsto -u_{\mathfrak{p}}$ and $u_{\bar{\mathfrak{p}}} \mapsto -u_{\bar{\mathfrak{p}}}$, so $(u_c, u_a) \mapsto (-u_c, -u_a)$ is strictly odd; under $\tau \in \mathrm{Gal}(F/\mathbb{Q})$, $u_{\mathfrak{p}} \leftrightarrow u_{\bar{\mathfrak{p}}}$, so $\tau(u_c) = +u_c$ and $\tau(u_a) = -u_a$.*
3. *Under Iwasawa specialization at $\Phi_1 = \chi_{\mathrm{cyc}} = \chi_{\mathfrak{p}}\chi_{\bar{\mathfrak{p}}}$ ($1 + T_{\mathfrak{p}} \mapsto \zeta_p^{-1}$, $1 + T_{\bar{\mathfrak{p}}} \mapsto \zeta_p^{-1}$) and $\Phi_2 = \chi_{\mathfrak{p}}^{-1}$ ($1 + T_{\mathfrak{p}} \mapsto \zeta_p$, $1 + T_{\bar{\mathfrak{p}}} \mapsto 1$), let $\delta_\pi := \zeta_p^{(p+1)/2} - \zeta_p^{-(p+1)/2} = \zeta_p^{+(p-1)/2}\pi \in \mathbb{Z}[\zeta_p]$ ($v_\pi(\delta_\pi) = 1$). Then, **identically to all orders in $\mathbb{Z}[\zeta_p]$** (verified symbolically for all primes $5 \le p \le 19$ in `exp2_cubic_taylor_check.gp`):*
   $$\bigl(u_c(\chi_{\mathfrak{p}}^{-1}),\; u_a(\chi_{\mathfrak{p}}^{-1})\bigr) = \left(+\frac{\delta_\pi}{2},\; +\frac{\delta_\pi}{2}\right), \qquad \bigl(u_c(\chi_{\mathrm{cyc}}),\; u_a(\chi_{\mathrm{cyc}})\bigr) = \bigl(-\delta_\pi,\; 0\bigr),$$
   *and therefore:*
   $$\frac{u_c(\chi_{\mathfrak{p}}^{-1})}{u_c(\chi_{\mathrm{cyc}})} = -\frac{1}{2}, \qquad \frac{u_a(\chi_{\mathfrak{p}}^{-1})}{u_c(\chi_{\mathfrak{p}}^{-1})} = +1, \qquad \frac{u_a(\chi_{\mathrm{cyc}})}{u_c(\chi_{\mathrm{cyc}})} = 0.$$
   *(By contrast, in un-centered Iwasawa coordinates $T = \gamma - 1$, $t_c(\chi_{\mathfrak{p}}^{-1}) = \pi/2$ while $t_c(\chi_{\mathrm{cyc}}) = \zeta_p^{-1} - 1 = -\pi/(1+\pi)$, so $t_c(\chi_{\mathfrak{p}}^{-1})/t_c(\chi_{\mathrm{cyc}}) = -\frac{1}{2}\zeta_p = -\frac{1}{2}(1 + \pi)$, carrying an explicit $+r\pi$ linear phase shift in $(t_c(\chi_{\mathfrak{p}}^{-1})/t_c(\chi_{\mathrm{cyc}}))^r = (-1/2)^r \zeta_p^r$.)*

*Proof:* Since $(\zeta_p^{(p+1)/2})^2 = \zeta_p^{p+1} = \zeta_p$, specializing $(1 + T)^{1/2}$ at $1 + T = \zeta_p^{\pm 1}$ yields $\zeta_p^{\pm(p+1)/2}$ (noting that $(1 + T)^{1/2} = \sum_{m \ge 0} \binom{1/2}{m} T^m \in \mathbb{Z}_p[[T]]$ converges at $T = \zeta_p - 1$ to the unique square root of $\zeta_p$ congruent to $1 \pmod \pi$, which is $\zeta_p^{(p+1)/2} = (1+\pi)^{(p+1)/2} \equiv 1 \pmod \pi$). Hence $u(\zeta_p - 1) = \delta_\pi$, $u(\zeta_p^{-1} - 1) = -\delta_\pi$, and $u(0) = 0$. Substituting into $u_c = (u_{\mathfrak{p}} + u_{\bar{\mathfrak{p}}})/2$ and $u_a = (u_{\mathfrak{p}} - u_{\bar{\mathfrak{p}}})/2$ gives the stated exact values. $\square$

### 2.2 Parity Expansion of $\widetilde{L}_p(E/F, u_c, u_a)$ and Universal Scalar Cancellation (`[PROVED]` + `[CITED]`)

**Theorem 2.2 (Two-Variable Taylor Ratio Theorem) `[PROVED]`.**  
*Suppose $\widetilde{L}_p(E/F, u_c, u_a) \in \mathbb{Z}_p[[u_c, u_a]]$ vanishes at $(0, 0)$ to order $r \ge 0$ with $w(E/F) = (-1)^r$, and expands into homogeneous polynomials $\widetilde{P}_m(u_c, u_a) \in \mathbb{Z}_p[u_c, u_a]$ of degree $m$:*
$$\widetilde{L}_p(E/F, u_c, u_a) = \sum_{m \ge r} \widetilde{P}_m(u_c, u_a).$$
*Assume the cyclotomic leading coefficient $\widetilde{P}_r(1, 0) \in \mathbb{Z}_p^\times$ is a $p$-adic unit (equivalently, $v_\pi(\widetilde{L}_p(E/F, \chi_{\mathrm{cyc}})) = r$). Then:*
1. *By the functional equation $\widetilde{L}_p(E/F, -u_c, -u_a) = w(E/F)\,\widetilde{L}_p(E/F, u_c, u_a) = (-1)^r \widetilde{L}_p(E/F, u_c, u_a)$, **all homogeneous forms of opposite parity vanish identically**:*
   $$\widetilde{P}_{r + 2k + 1}(u_c, u_a) \equiv 0 \qquad (\forall\, k \ge 0).$$
   *In particular, the degree-$(r+1)$ subleading form $\widetilde{P}_{r+1}$ ($c_4$ when $r = 3$; $c_3$ when $r = 2$) vanishes identically.*
2. *Evaluating at $\Phi_2 = \chi_{\mathfrak{p}}^{-1}$ and $\Phi_1 = \chi_{\mathrm{cyc}}$ via Theorem 2.1 gives, in $\mathbb{Z}_p[\zeta_p + \zeta_p^{-1}]$:*
   $$R_{\mathrm{sym}} = \frac{\widetilde{L}_p(E/F, \chi_{\mathfrak{p}}^{-1})}{\widetilde{L}_p(E/F, \chi_{\mathrm{cyc}})} = \left(-\frac{1}{2}\right)^{\!r} \frac{\widetilde{P}_r(1, 1)}{\widetilde{P}_r(1, 0)} + \left(-\frac{1}{2}\right)^{\!r} \left(\frac{\widetilde{P}_{r+2}(1, 1)}{4\,\widetilde{P}_r(1, 0)} - \frac{\widetilde{P}_r(1, 1)\,\widetilde{P}_{r+2}(1, 0)}{\widetilde{P}_r(1, 0)^2}\right)\delta_\pi^2 + O(\delta_\pi^4).$$
   *In particular, $R_{\mathrm{sym}} \equiv (-1/2)^r \frac{\widetilde{P}_r(1,1)}{\widetilde{P}_r(1,0)} \pmod{\pi^2}$ (zero $O(\pi)$ error), while the Wave 3/4 ratio satisfies $R_{\mathrm{Wave4}} = \zeta_p^{m_{\mathrm{hit}}} R_{\mathrm{sym}} \equiv (-1/2)^r \frac{\widetilde{P}_r(1,1)}{\widetilde{P}_r(1,0)}(1 + m_{\mathrm{hit}}\pi) \pmod{\pi^2}$.*

*Proof:* Since $\widetilde{P}_m \in \mathbb{Z}_p[u_c, u_a]$ has $p$-integral coefficients and $v_\pi(\delta_\pi) = 1$, $v_\pi(\widetilde{P}_m(1, 0)(-\delta_\pi)^m) \ge m$ and $v_\pi(\widetilde{P}_m(1, 1)(\delta_\pi/2)^m) \ge m$. Because $\widetilde{P}_r(1, 0) \in \mathbb{Z}_p^\times$, $v_\pi(\widetilde{P}_r(1, 0)(-\delta_\pi)^r) = r$ strictly dominates all $m \ge r + 2$ terms, and dividing numerator by denominator after factoring out $\widetilde{P}_r(1, 0)(-\delta_\pi)^r$ yields the stated $\delta_\pi^2$-expansion (noting $\delta_\pi^2 = \zeta_p + \zeta_p^{-1} - 2 \equiv \pi^2 \pmod{\pi^3}$). $\square$

*(Remark on the unit-leading-coefficient hypothesis $\widetilde{P}_r(1, 0) \in \mathbb{Z}_p^\times$ `[PROVED]`):* Because $v_\pi(p) = p - 1$, if $p \mid \widetilde{P}_r(1, 0)$ (for example at an anomalous prime $a_p \equiv 1 \pmod p$ where $p \mid (1 - \alpha_p^{-1})$, or when $p \mid \#\Sha(E/F)$ or $p \mid R_r^{\mathrm{cyc}}/\log_p(\gamma_0)^r$), then $v_\pi(\widetilde{P}_r(1,0)\delta_\pi^r) \ge r + (p - 1) > r + 2$ for $p \ge 5$, so the degree-$(r+2)$ Taylor form $\widetilde{P}_{r+2}\delta_\pi^{r+2}$ can dominate at order-$p$ characters. In all 8 Wave 3/4 test cases, $v_\pi(S_E S_{E^{D_F}}) = r$ and $p \nmid (1 - \alpha_p^{-1})$, confirming $\widetilde{P}_r(1, 0) \in \mathbb{Z}_p^\times$.

**Corollary 2.3 (Exact Cancellation of Periods, Tamagawa Numbers, $\#\Sha$, Torsion, Lattice Index, and $(1 - \alpha_p^{-1})^4$ under Two-Variable $p$-adic BSD) `[CITED]` + `[PROVED]` (conditional on two-variable $p$-adic BSD).**  
*Under the two-variable $p$-adic Birch and Swinnerton-Dyer leading-term conjecture (Schneider 1985 `[CITED]`; Perrin-Riou 1992, 1993 `[CITED]`; Disegni 2017 `[CITED]`; `[CONJECTURE / LEAD]` in rank $r \ge 2$), for $r = \mathrm{rk}(E/F) = r_+ + r_-$ and any finite-index sublattice $\Lambda \subset E(F)/E(F)_{\mathrm{tors}}$ with unnormalized canonical $\log_p$-height matrices $(H_c, H_a)$ as defined in §3.1, the leading homogeneous polynomial of $\widetilde{L}_p(E/F, u_c, u_a)$ is*
$$\widetilde{P}_r(u_c, u_a) = (1 - \alpha_p^{-1})^4 \cdot \mathcal{A}_{\mathrm{BSD}}(E/F;\, \Lambda) \cdot \frac{\det(u_c H_c + u_a H_a)}{\bigl(2\log_p(1+p)\bigr)^r},$$
*where the scalar arithmetic factor*
$$\mathcal{A}_{\mathrm{BSD}}(E/F;\, \Lambda) = C_{\mathrm{per}}(E, F) \cdot \frac{\#\Sha(E/F) \cdot \prod_{w} c_w(E/F)}{\bigl(\#E(F)_{\mathrm{tors}}\bigr)^2 \cdot [E(F)/E(F)_{\mathrm{tors}} : \Lambda]^2} \in \mathbb{Q}^\times$$
*depends only on $(E, F, \Lambda)$ and is independent of $(u_c, u_a)$.*  
*Consequently, provided $\widetilde{P}_r(1, 0) \in \mathbb{Z}_p^\times$ (`v_\pi(L_p(\chi_{\mathrm{cyc}})) = r$), the entire scalar factor $(1 - \alpha_p^{-1})^4 \cdot \mathcal{A}_{\mathrm{BSD}}(E/F;\, \Lambda) / (2\log_p(1+p))^r$ **cancels identically** in $\widetilde{P}_r(1, 1) / \widetilde{P}_r(1, 0)$:*
$$\frac{\widetilde{P}_r(1, 1)}{\widetilde{P}_r(1, 0)} = \frac{\det(H_c + H_a)}{\det(H_c)}.$$
*In particular, this explains why nontrivial twist Tamagawa numbers (`\mathrm{Tam}(E^{-11}) = 4` on `389a1 / Q(\sqrt{-11})`, `\mathrm{Tam}(E^{-3}) = 2` on `433a1 / Q(\sqrt{-3})`), period ratios (`|\mathrm{Im}\,\Omega_2(E)| / (\sqrt{3}\,\Omega_1(E^{-3})) = 1/2` on `433a1 / Q(\sqrt{-3})`), Heegner-point index factors `[E^{D_F}(\mathbb{Q}) : \mathbb{Z} P_3]`, and eigenspace lattice indices `[E(F) : E(\mathbb{Q}) \oplus E^{D_F}(\mathbb{Q})] \mid 2^r` never alter the ratio.*

---

## 3. Block Height Structure, General $(r_+, r_-)$ Schur Formula, and Nekovář Derived Heights

### 3.1 $\tau$-Eigenspace Block Structure and the Universal $(r_+, r_-)$ Ratio Formula (`[PROVED]`)

Decompose $V := E(F) \otimes_{\mathbb{Z}} \mathbb{Q} = V^+ \oplus V^-$ into $\pm 1$-eigenspaces of $\tau \in \mathrm{Gal}(F/\mathbb{Q})$, where $V^+ = E(\mathbb{Q})\otimes\mathbb{Q}$ has dimension $r_+ = \mathrm{rk}(E/\mathbb{Q})$, $V^- \cong E^{D_F}(\mathbb{Q})\otimes\mathbb{Q}$ has dimension $r_- = \mathrm{rk}(E^{D_F}/\mathbb{Q})$, and $r = r_+ + r_- = \mathrm{rk}(E/F)$.

In `mission1a_cubic_heights.py` and `exp2_cubic_algebraic_heights_verify.py`, for $X \in E(F)$ mapped into the formal group at both primes $\mathfrak{p}, \bar{\mathfrak{p}} \mid p$ via $m = p + 1 - a_p(E)$, the single-place Mazur–Tate $\sigma_p$-heights are $h_{\mathfrak{p}}(X) = -\frac{1}{m^2}\log_p(\sigma_p(t_{\mathfrak{p}}(mX))^2 / B_{\mathfrak{p}})$ and $h_{\bar{\mathfrak{p}}}(X) = -\frac{1}{m^2}\log_p(\sigma_p(t_{\bar{\mathfrak{p}}}(mX))^2 / B_{\bar{\mathfrak{p}}})$, and the cyclotomic and anticyclotomic quadratic height forms are
$$h_c(X) := h_{\mathfrak{p}}(X) + h_{\bar{\mathfrak{p}}}(X), \qquad h_a(X) := h_{\mathfrak{p}}(X) - h_{\bar{\mathfrak{p}}}(X),$$
with associated symmetric bilinear pairings $\langle X, Y \rangle_{c} = \frac{1}{2}(h_c(X+Y) - h_c(X) - h_c(Y))$ and $\langle X, Y \rangle_{a} = \frac{1}{2}(h_a(X+Y) - h_a(X) - h_a(Y))$. (Note that because $E$ is principally polarized, $E \cong E^\vee$, **both** $\langle \cdot, \cdot \rangle_c$ and $\langle \cdot, \cdot \rangle_a$ are **symmetric** bilinear forms on $V \times V$.)

**Theorem 3.1 (Block Decomposition and General $(r_+, r_-)$ Schur Determinant Formula) `[PROVED]`.**  
1. *Because $E$ is defined over $\mathbb{Q}$, $\tau$ swaps the two completions $\iota_{\mathfrak{p}}(\tau X) = \iota_{\bar{\mathfrak{p}}}(X)$ while fixing the $\mathbb{Q}_p$-coefficients of $\sigma_p(t)$. Thus $h_{\mathfrak{p}}(\tau X) = h_{\bar{\mathfrak{p}}}(X)$, giving $h_c(\tau X) = +h_c(X)$ and $h_a(\tau X) = -h_a(X)$. By polarization, for all $X, Y \in V$:*
   $$\langle \tau X, \tau Y \rangle_c = +\langle X, Y \rangle_c, \qquad \langle \tau X, \tau Y \rangle_a = -\langle X, Y \rangle_a.$$
2. *Evaluating on $X \in V^{\epsilon_1}$, $Y \in V^{\epsilon_2}$ ($\epsilon_1, \epsilon_2 \in \{+, -\}$) gives $\langle X, Y \rangle_c = \epsilon_1\epsilon_2 \langle X, Y \rangle_c$ and $\langle X, Y \rangle_a = -\epsilon_1\epsilon_2 \langle X, Y \rangle_a$. Since $2 \neq 0$ in $\mathbb{Q}_p$, $H_c$ vanishes on $V^+ \times V^-$ while $H_a$ vanishes identically on $V^+ \times V^+$ and $V^- \times V^-$:*
   $$H_c = \begin{pmatrix} H_c^+ & 0 \\ 0 & H_c^- \end{pmatrix}, \qquad H_a = \begin{pmatrix} 0 & B_a \\ B_a^{\mathsf{T}} & 0 \end{pmatrix},$$
   *where $H_c^+ \in \mathrm{Sym}_{r_+}(\mathbb{Q}_p)$, $H_c^- \in \mathrm{Sym}_{r_-}(\mathbb{Q}_p)$, and $B_a \in \mathbb{Q}_p^{r_+ \times r_-}$.*
3. *Conjugating $M(T_c, T_a) := T_c H_c + T_a H_a$ by $J = \mathrm{diag}(I_{r_+}, -I_{r_-})$ gives $J M(T_c, T_a) J^{-1} = M(T_c, -T_a)$, so $\det(T_c H_c + T_a H_a) = \det(T_c H_c - T_a H_a)$ contains **only even powers of $T_a$** unconditionally. Moreover, $\mathrm{rank}(H_a) = 2\,\mathrm{rank}(B_a) \le 2\min(r_+, r_-)$, so $T_c^{|r_+ - r_-|}$ divides $\det(T_c H_c + T_a H_a)$.*
4. *Assuming $R_r^{\mathrm{cyc}} := \det(H_c) = \det(H_c^+)\det(H_c^-) \neq 0$, define the **canonical cross-height operator***
   $$S_a := (h_c^-)^{-1} \circ b_a \circ (h_c^+)^{-1} \circ b_a^* \in \mathrm{End}_{\mathbb{Q}_p}(V^-), \qquad \text{represented in matrices by } S_a = (H_c^-)^{-1} B_a^{\mathsf{T}} (H_c^+)^{-1} B_a,$$
   *where $h_c^\pm : V^\pm \xrightarrow{\sim} (V^\pm)^*$ and $b_a^* : V^- \to (V^+)^*$, $b_a : V^+ \to (V^-)^*$ are the linear maps induced by $\langle \cdot, \cdot \rangle_c$ and $\langle \cdot, \cdot \rangle_a$. Then $S_a$ is strictly invariant under arbitrary basis changes in $\mathrm{GL}(V^+) \times \mathrm{GL}(V^-)$, and the Schur complement identity yields (`[PROVED]`, verified symbolically in `exp2_cubic_taylor_check.gp`):*
   $$\det(T_c H_c + T_a H_a) = R_r^{\mathrm{cyc}}\, T_c^{\,r_+ + r_-}\, \det_{V^-}\!\left(I_{r_-} - \left(\frac{T_a}{T_c}\right)^{\!2} S_a\right).$$
5. *Combining Theorem 2.2, Corollary 2.3, and (4) yields the **universal $(r_+, r_-)$ leading-term ratio law** (`[PROVED]` conditional on two-variable $p$-adic BSD and $\widetilde{P}_r(1,0) \in \mathbb{Z}_p^\times$):*
   $$\frac{\widetilde{L}_p(E/F, \chi_{\mathfrak{p}}^{-1})}{\widetilde{L}_p(E/F, \chi_{\mathrm{cyc}})} \equiv \left(-\frac{1}{2}\right)^{\!r_+ + r_-} \det_{V^-}\!\bigl(I_{r_-} - S_a\bigr) \pmod{\pi^2}, \qquad \frac{L_p^{\mathrm{W4}}(\chi_{\mathfrak{p}}^{-1})}{L_p^{\mathrm{W4}}(\chi_{\mathrm{cyc}})} \equiv \left(-\frac{1}{2}\right)^{\!r_+ + r_-} \det_{V^-}\!\bigl(I_{r_-} - S_a\bigr) \pmod{\pi}.$$

**Specializations of Theorem 3.1(5) (`[PROVED]`):**
- **Definite rank-0 twist regime $(r_+, r_-) = (r_+, 0)$ (e.g., $(2, 0)$ on `389a1` over $\mathbb{Q}(\sqrt{-3})$ at $p = 7$):** $V^- = \{0\}$, so the empty determinant is $\det_{V^-}(I_0 - S_a) = 1$, giving $(-1/2)^{r_+}$; for $r_+ = 2$, $(-1/2)^2 = +1/4 \equiv 2 \pmod 7$.
- **Heegner rank-1 twist regime $(r_+, r_-) = (2, 1)$ ($r = 3$):** $\dim V^- = 1$, so $H_c^- = (h_{33})$, $B_a = v_a = (a_1, a_2)^{\mathsf{T}}$, $[T_c^2 T_a] = [T_a^3] = 0$, and $S_a \in \mathrm{End}_{\mathbb{Q}_p}(V^-) = \mathbb{Q}_p$ is the $1 \times 1$ scalar
  $$S_a = \frac{v_a^{\mathsf{T}} (H_c^+)^{-1} v_a}{h_{33}} = \frac{v_a^{\mathsf{T}} \mathrm{adj}(H_c^+)\, v_a}{h_{33}\det(H_c^+)} = \frac{h_{22}a_1^2 - 2h_{12}a_1a_2 + h_{11}a_2^2}{(h_{11}h_{22} - h_{12}^2)h_{33}} = \frac{Q_{\mathrm{cross}}}{R_3^{\mathrm{cyc}}}.$$
  Thus $\rho_{\mathrm{alg}} := -\mathrm{Tr}(S_a) = -Q_{\mathrm{cross}}/R_3^{\mathrm{cyc}}$, $\det(T_c H_c + T_a H_a) = R_3^{\mathrm{cyc}} T_c^3 - Q_{\mathrm{cross}} T_c T_a^2$, and $(-1/2)^3 \det_{V^-}(I_1 - S_a) = -\frac{1}{8}(1 - S_a) = -\frac{1}{8}(1 + \rho_{\mathrm{alg}})$.
- **General $(r_+, 1)$ and $(2, 2)$ regimes:** For arbitrary $(r_+, 1)$, the ratio is $(-1/2)^{r_+ + 1}(1 + \rho_{\mathrm{alg}})$ with $\rho_{\mathrm{alg}} = -v_a^{\mathsf{T}}(H_c^+)^{-1}v_a / h_{r_++1, r_++1}$; for $(2, 2)$, the quartic ratio is $+\frac{1}{16}(1 - \mathrm{Tr}(S_a) + \det(S_a))$.

### 3.2 Connection to Nekovář's Selmer-Complex Heights and Derived Heights (`[CITED]` + `[PROVED]`)

In Nekovář's Selmer-complex formalism (*Selmer Complexes*, Astérisque 310, 2006, §11.1–11.7 `[CITED]`), the two-variable height pairing on the extended Selmer group $\widetilde{H}^1_f(F, V_p E)$ takes values in $\Gamma_F \otimes_{\mathbb{Z}_p} \mathbb{Q}_p = (\Gamma^+ \otimes \mathbb{Q}_p) \oplus (\Gamma^- \otimes \mathbb{Q}_p)$. Restricting along a one-variable quotient $\Gamma_F \twoheadrightarrow \Gamma_L$ corresponds to specializing $(T_c, T_a)$ along a line $L \subset \mathbb{Q}_p^2$. Whenever the specialized one-variable height pairing $H_L$ degenerates ($\ker(H_L) \neq 0$), the Bockstein spectral sequence on the Selmer complex induces a secondary/transverse height pairing on $\ker(H_L)$ valued in $(\Gamma_F / \Gamma_L)$ (Nekovář 2006, §11.6–11.7 `[CITED]`; cf. Rubin 1992 `[CITED]` and Bertolini–Darmon 1996, Theorem B, and 2001 `[CITED]` for derived $p$-adic heights in the anticyclotomic CM and Heegner settings).

**Proposition 3.2 (Exact Kernel-Restriction Identity Along Degenerate One-Variable Lines) `[PROVED]`.**  
*Let $(r_+, r_-) = (2, 1)$ with basis $(P_1, P_2)$ of $V^+$ and $P_3$ of $V^-$.*
1. **Anticyclotomic line $T_c = 0$:** *In the Heegner setting ($w(E) = +1$, $w(E^{D_F}) = -1$, $N_E$ split in $F$), $w(E/F) = -1$ forces $L_p(E/F, 0, T_a) \equiv 0$, matching $\det(H_a) = 0$. Assuming $v_a = (a_1, a_2)^{\mathsf{T}} \neq 0$ (say $a_1 \neq 0$), $H_a$ has rank $2$ with $1$-dimensional degeneration kernel*
   $$K_a := \ker(H_a) = \{x \in V^+ : \langle x, P_3 \rangle_a = 0\} = \mathbb{Q}_p Z_0, \qquad Z_0 := a_2 P_1 - a_1 P_2 \in V^+.$$
   *Under the change of basis $U = \begin{pmatrix} a_2 & 1 & 0 \\ -a_1 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}$ ($\det U = a_1$) adapted to $0 \to K_a \to V \to V/K_a \to 0$, the restricted cyclotomic height on $K_a$ is $\langle Z_0, Z_0 \rangle_c = h_{11}a_2^2 - 2h_{12}a_1a_2 + h_{22}a_1^2 = Q_{\mathrm{cross}}$, the induced non-degenerate anticyclotomic pairing $\overline{H}_a$ on $V/K_a$ has determinant $-a_1^2$, and the transverse leading coefficient $[T_c T_a^2]\det(T_c H_c + T_a H_a) = -Q_{\mathrm{cross}}$ satisfies the exact Bockstein factorization:*
   $$\frac{\det(\overline{H}_a \text{ on } V/K_a) \cdot \det(H_c|_{K_a})}{(\det U)^2} = \frac{(-a_1^2)\, Q_{\mathrm{cross}}}{a_1^2} = -Q_{\mathrm{cross}}.$$
2. **Single-prime ray-class line $T_{\bar{\mathfrak{p}}} = 0$ ($T_c = T_a$):** *Restricting to the one-variable tower unramified outside $\mathfrak{p}$ specializes the height pairing to the single-place height $H_{\mathfrak{p}} = \frac{1}{2}(H_c + H_a)$, whose determinant is*
   $$\det(H_c + H_a) = R_3^{\mathrm{cyc}}\,(1 + \rho_{\mathrm{alg}}).$$
   *Assuming two-variable $p$-adic BSD (`[CONJECTURE / LEAD]`), $\widetilde{L}_p \in \mathbb{Z}_p[[u_c, u_a]]$, $\widetilde{P}_3(1,0) \in \mathbb{Z}_p^\times$, and $p$-integrality of $(H_c, H_a)$ with $R_3^{\mathrm{cyc}} \in \mathbb{Z}_p^\times$, for $r = 3$ and $p \ge 5$ the mod-$p$ vanishing condition $1 + \rho_{\mathrm{alg}} \equiv 0 \pmod p$ is equivalent to $\det(H_{\mathfrak{p}}) \equiv 0 \pmod p$ and forces the sharp parity valuation bound $v_\pi(\widetilde{L}_p(\chi_{\mathfrak{p}}^{-1})) \ge \min(p + 2, 5) = 5$ and $v_\pi(R_{\mathrm{sym}}) = v_\pi(R_{\mathrm{Wave4}}) \ge 2$ (since $\widetilde{P}_4 \equiv 0$ by Theorem 2.2(1) and $v_\pi(p) = p - 1 \ge 4$). Moreover, by Weierstrass preparation along $T_{\bar{\mathfrak{p}}} = 0$ (`[PROVED]`), if $T_{\mathfrak{p}}^3 \Phi_p(1 + T_{\mathfrak{p}}) \mid \widetilde{L}_p(E/F, T_{\mathfrak{p}}, 0)$ in $\mathbb{Z}_p[[T_{\mathfrak{p}}]]$, then $[T_{\mathfrak{p}}^3]\widetilde{L}_p(E/F, T_{\mathfrak{p}}, 0) \in \Phi_p(1)\mathbb{Z}_p = p\mathbb{Z}_p$, so $1 + \rho_{\mathrm{alg}} \equiv 0 \pmod p$ is necessary (under two-variable $p$-adic BSD) for $L(E/F, \chi_{\mathfrak{p}}^k, 1) = 0$, though NOT sufficient by itself to force $L(1) = 0$ beyond $v_\pi = 5$ (confirmed directly in `exp5_corank_and_large_disc_dichotomy.py`, where 4/4 high-scale $p = 5$ hits and 5/5 $|D_F| \ge 31$ $p = 7$ hits realize Branch A with $L(1) \neq 0$ and $v_\pi(A_1) \ge 5$).*

**Proposition 3.3 (= Synthesis Prop. 2.4: Normalized Single-Place Height $\mathbb{F}_p$-Corank Law and Weierstrass Corollary) `[PROVED]`.**  
*For a $(2, 1)$ triple at $p \ge 5$, set $H_c^{\mathrm{norm}} := H_c/\log_p(1+p) = \mathrm{diag}(A^+, c)$ and $H_a^{\mathrm{norm}} := H_a/\log_p(1+p) = \bigl(\begin{smallmatrix} 0 & b \\ b^{\mathsf T} & 0 \end{smallmatrix}\bigr)$ in $M_3(\mathbb{Z}_p)$, with $R_{\gamma,p}^{\mathrm{cyc}} := c\det(A^+)$, $Q_{\mathrm{cross}}^{\mathrm{norm}} := b^{\mathsf T}\operatorname{adj}(A^+) b$, and $H_{\mathfrak{p}}^{\mathrm{norm}} := \frac{1}{2}(H_c^{\mathrm{norm}} + H_a^{\mathrm{norm}})$.*
1. *$v_p(R_3^{\mathrm{cyc}}) = 3 + v_p(R_{\gamma,p}^{\mathrm{cyc}})$ and $\det(H_c^{\mathrm{norm}} + H_a^{\mathrm{norm}}) = R_{\gamma,p}^{\mathrm{cyc}} - Q_{\mathrm{cross}}^{\mathrm{norm}}$ hold identically in $\mathbb{Z}_p$, removing the $R_{\gamma,p}^{\mathrm{cyc}} \in \mathbb{Z}_p^\times$ / $\widetilde{P}_3(1,0) \in \mathbb{Z}_p^\times$ denominator assumption.*
2. *When $v_p(R_{\gamma,p}^{\mathrm{cyc}}) = 0$ ($v_p(R_3^{\mathrm{cyc}}) = 3$), $\operatorname{corank}_{\mathbb{F}_p}(H_{\mathfrak{p}}^{\mathrm{norm}} \bmod p) = 1 \iff 1 + \rho_{\mathrm{alg}} \equiv 0 \pmod p$ (and $0$ otherwise).*
3. *When $v_p(\det A^+) = 1$ and $c \in \mathbb{Z}_p^\times$ ($v_p(R_3^{\mathrm{cyc}}) = 4$), choosing $U \in \mathrm{GL}_2(\mathbb{Z}_p)$ with $U^{\mathsf T} A^+ U = \mathrm{diag}(u_1, p u_2)$ ($u_1, u_2 \in \mathbb{Z}_p^\times$) and setting $U^{\mathsf T} b = (b_1, b_2)^{\mathsf T}$ gives $\rho_{\mathrm{alg}} = -\frac{b_2^2}{p u_2 c} - \frac{b_1^2}{u_1 c}$. Hence: (i) $\rho_{\mathrm{alg}} \in \mathbb{Z}_p \iff p \mid b_2$ (which kills row $2$ and column $2$ of $H_{\mathfrak{p}}^{\mathrm{norm}} \bmod p$, giving $\operatorname{corank}_{\mathbb{F}_p} \ge 1$), and (ii) $1 + \rho_{\mathrm{alg}} \equiv 0 \pmod p$ additionally forces $u_1 c - b_1^2 \equiv 0 \pmod p$, proving $\operatorname{corank}_{\mathbb{F}_p}(H_{\mathfrak{p}}^{\mathrm{norm}} \bmod p) = 2$ on `1933a1 / Q(i) / 5` ($v_5(R_3^{\mathrm{cyc}}) = 4$) versus $\operatorname{corank}_{\mathbb{F}_5} = 1$ on all four $v_5(R_3^{\mathrm{cyc}}) = 3$ hits.*
4. *(Weierstrass Corollary `[PROVED]`): If $p^2 \mid [T_{\mathfrak{p}}^3] f_E(T_{\mathfrak{p}})$ and $f_E(T_{\mathfrak{p}}) = T_{\mathfrak{p}}^3 \Phi_p(1 + T_{\mathfrak{p}}) U_1(T_{\mathfrak{p}})$ in $\mathbb{Z}_p[[T_{\mathfrak{p}}]]$, then $[T_{\mathfrak{p}}^3] f_E(T_{\mathfrak{p}}) = \Phi_p(1) U_1(0) = p U_1(0)$ forces $p \mid U_1(0)$.*

### 3.3 Exact $O(p^8)$ Verification of Block Heights, Schur Invariance, Nekovář Identity, and Proposition 3.3 Corank Law (`[VERIFIED NUMERICALLY]`)

In `exp2_cubic_algebraic_heights_verify.py` (receipt `exp2_cubic_algebraic_heights.json`), all seven $(2, 1)$ curve-field-prime cases from Waves 3 and 4 were recomputed at $p$-adic precision `prec_p = 9`, together with Proposition 3.3 (= Synthesis Prop. 2.4) $\mathbb{Z}_p$-diagonalization and $\mathbb{F}_p$-corank verification across all $5$ `exp4` hits (`corank = 2` with $5 \mid b_2$ and $u_1 c - b_1^2 \equiv 0 \pmod 5$ on `1933a1 / Q(i) / 5` vs. `corank = 1` on `389a1/-19/5`, `571b1/-19/5`, `1094a1/-11/5`, `1477a1/-11/5` and `corank = 0` on non-hits), confirming to $O(p^7)$–$O(p^{12})$:
- Vanishing of $[T_c^2 T_a]$ and $[T_a^3]$ in the unassumed $3 \times 3$ determinant (`v_c21 >= 10`, `v_c03 >= 10` on 7/7);
- Exact agreement between $\rho_{\mathrm{alg}} = -Q_{\mathrm{cross}}/R_3^{\mathrm{cyc}}$ and $-\mathrm{Tr}(S_a)$ (`v_schur >= 7` on 7/7);
- Exact invariance of $S_a$ under a non-unimodular basis change $G \in \mathrm{GL}_2(\mathbb{Q}) \times \mathrm{GL}_1(\mathbb{Q})$ of determinant $6$ (`v_inv >= 7` on 7/7);
- Exact agreement of Proposition 3.2(1)–(2) (`v_nek >= 10`, `v_single >= 10` on 7/7) and exact match of the first four $p$-adic digits against `frontier1_cubic_form_heights.json` and `mission1a_cubic_heights.json`:

| Curve | Field $F$ | $p$ | Exact $\rho_{\mathrm{alg}}$ ($p$-adic digits $[d_0, \dots, d_6]$ to $O(p^7)$) | $\rho_{\mathrm{alg}} \bmod p$ | $\rho_{\mathrm{alg}} \bmod p^2$ | Min self-test valuation |
|---|---|---|---|---|---|---|
| `389a1` | $\mathbb{Q}(i)$ | $5$ | $[0, 2, 2, 4, 4, 4, 4]$ | $0$ | $10$ | $O(5^7)$ |
| `389a1` | $\mathbb{Q}(\sqrt{-11})$ | $5$ | $[1, 2, 1, 4, 1, 0, 1]$ | $1$ | $11$ | $O(5^7)$ |
| `389a1` | $\mathbb{Q}(\sqrt{-19})$ | $5$ | $[4, 3, 1, 1, 3, 2, 0]$ | $4 \equiv -1$ | $19$ | $O(5^7)$ |
| `433a1` | $\mathbb{Q}(\sqrt{-3})$ | $7$ | $[0, 0, 0, 4, 4, 5, 0]$ | $0$ | $0$ | $O(7^7)$ |
| `389a1` | $\mathbb{Q}(\sqrt{-19})$ | $7$ | $[4, 0, 6, 1, 1, 1, 0]$ | $4$ | $4$ | $O(7^9)$ |
| `389a1` | $\mathbb{Q}(\sqrt{-7})$ | $11$ | $[2, 0, 10, 2, 8, 4, 0]$ | $2$ | $2$ | $O(11^7)$ |
| `389a1` | $\mathbb{Q}(i)$ | $13$ | $[5, 4, 8, 1, 5, 11, 7]$ | $5$ | $57$ | $O(13^7)$ |

---

## 4. 41-Digit $L$-Evaluations, Exact $\mathbb{Z}[\zeta_p]$ Lifts, and $\pi$-adic / Mod-$p^2$ Verdict

### 4.1 41-Digit Arbitrary-Precision Bessel-$K_1$ Evaluations and Galois Compatibility (`[VERIFIED NUMERICALLY]`)

To eliminate all 53-bit floating-point ambiguity, `exp2_cubic_highprec_lval_modp2.py` implements an exact 180-bit (7-limb base-$2^{30}$, $\approx 54.18$ decimal digits) fixed-point Numba Bessel-$K_1$ functional-equation integrator using 70-digit PARI/GP anchor values on $u_j = 1 + j/32 \in [1.0, 98.0]$ and the exact degree-24 Bessel ODE recurrence $u_0 m(m-1)c_m = -(m-1)(m-3)c_{m-1} + u_0 c_{m-2} + c_{m-3}$ (kernel self-tested against 70-digit reference values to $\max |\text{err}| = 4.97 \times 10^{-55}$).

For each case, exact integer cyclotomic Dirichlet coefficients $a_n \in \mathbb{Z}[\zeta_p]$ were generated up to $B = \lceil 62\sqrt{N_L}\rceil$ ($u_{\mathrm{tail}} = 91.87$, theoretical truncation tail $\le 1.5 \times 10^{-39}$) and summed simultaneously across **all** Galois conjugates $k \in \{1, \dots, p-1\}$ at three exact rational functional-equation split points $t \in \{1,\, \frac{27}{25},\, \frac{29}{25}\}$. In all 14 conjugate evaluations across the three cases (`exp2_cubic_results.json`):
- Observed root numbers $\varepsilon_k^{\mathrm{obs}} = -(S_+(1) - S_+(27/25))/(S_-(1) - S_-(25/27))$ match the exact theoretical global root-number formula
  $$\varepsilon_k^{\mathrm{th}} = w(E/F)\,\zeta_p^{\,k(e_{N_E} + e_{|D_F|} - 4e_{\bar{\mathfrak{p}}})}\,\psi_p^{2k}(k)\,e^{4\pi i k / p^2}$$
  to $\le 1.96 \times 10^{-39}$ (`3.42e-40` and `2.30e-41` on `389a1 / Q(i) / p=5`; `4.62e-40` and `1.90e-40` on `389a1 / Q(sqrt(-11)) / p=5`).
- Independent split-point invariance $|L(1; t=1) - L(1; t=27/25)|$ and $|L(1; t=1) - L(1; t=29/25)|$ holds to $1.55 \times 10^{-43}$–$1.42 \times 10^{-40}$ (**40 to 42 decimal digits**).
- High-precision PARI/GP `lindep(..., 32)` at `\p 50` recovers unit-denominator (`den = 1`) algebraic integers in $\mathbb{Z}[\zeta_p]$ with residuals **$1.12 \times 10^{-43}$ to $3.90 \times 10^{-42}$**, satisfying 100% exact Galois conjugation equivariance $X(\chi^k) = \sigma_k(X(\chi))$ across all $k = 1, \dots, p-1$:

| Case | $k$ | 34-digit $L(E/F, \chi_{\mathfrak{p}}^k, 1)$ (`[VERIFIED NUMERICALLY]`) | Exact $S_E(\psi_p^k)$ in $\mathbb{Z}[\zeta_p]$ | Recognized $S_{E^{D_F}}(\psi_p^k)$ in $\mathbb{Z}[\zeta_p]$ | Recognized $A_{\chi_{\mathfrak{p}}^k}$ in $\mathbb{Z}[\zeta_p]$ | `lindep` err ($A_k$) |
|---|---|---|---|---|---|---|
| `389a1`, $\mathbb{Q}(i)$, $p=5$ | $1$ | $+1.229254214442370817335069939198869 - 1.0169275260766069680472715016231\,i$ | $[2, 6, 2, 0]$ | $[-2, -4, -8, 4]$ | $[8, -4, 4, 2]$ | $1.12 \times 10^{-43}$ |
| `389a1`, $\mathbb{Q}(i)$, $p=5$ | $2$ | $+0.8470143416180039186564853346440746 + 6.70480890539122147489043026704776\,i$ | $[0, -2, 4, -2]$ | $[6, 12, 4, 8]$ | $[4, -2, -8, -4]$ | $1.28 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(i)$, $p=5$ | $3$ | $+0.8470143416180039186564853346440746 - 6.70480890539122147489043026704776\,i$ | $[2, 2, 0, 6]$ | $[-6, -12, -4, -8]$ | $[6, 2, -2, -6]$ | $1.28 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(i)$, $p=5$ | $4$ | $+1.229254214442370817335069939198869 + 1.0169275260766069680472715016231\,i$ | $[-4, -6, -6, -4]$ | $[2, 4, 8, -4]$ | $[12, 4, 6, 8]$ | $1.12 \times 10^{-43}$ |
| `389a1`, $\mathbb{Q}(\sqrt{-11})$, $p=5$ | $1$ | $+0.7412681820488036075423215373351798 - 0.613230371450993090661957544834142\,i$ | $[2, 6, 2, 0]$ | $[-6, 6, 0, 0]$ | $[8, -4, 4, 2]$ | $1.31 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(\sqrt{-11})$, $p=5$ | $2$ | $+0.5107688660357871411168118981464334 + 4.043151896402941430058629271256207\,i$ | $[0, -2, 4, -2]$ | $[-6, 0, 6, 0]$ | $[4, -2, -8, -4]$ | $3.90 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(\sqrt{-11})$, $p=5$ | $3$ | $+0.5107688660357871411168118981464334 - 4.043151896402941430058629271256207\,i$ | $[2, 2, 0, 6]$ | $[-6, 0, 0, 6]$ | $[6, 2, -2, -6]$ | $3.90 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(\sqrt{-11})$, $p=5$ | $4$ | $+0.7412681820488036075423215373351798 + 0.613230371450993090661957544834142\,i$ | $[-4, -6, -6, -4]$ | $[-12, -6, -6, -6]$ | $[12, 4, 6, 8]$ | $1.31 \times 10^{-42}$ |
| `389a1`, $\mathbb{Q}(\sqrt{-3})$, $p=7$ ($N_E$ inert, definite) | $1$ | $+1.432226763369725659907385523077991 + 0.9322763099791775949240428278962201\,i$ | $[6, 6, 0, 0, 2, 0]$ | $[-4, -4, -4, -4, 0, -8]$ | $[4, 4, 0, 4, -2, 4]$ | $5.75 \times 10^{-43}$ |

*(All six conjugates $k = 1, \dots, 6$ for `389a1 / Q(sqrt(-3)) / p=7` are recorded with 42-digit values in `exp2_cubic_results.json`; note also the remarkable arithmetic coincidence `[VERIFIED NUMERICALLY]` that $A_{\chi_{\mathfrak{p}}} = 8 - 4\zeta_5 + 4\zeta_5^2 + 2\zeta_5^3 \in \mathbb{Z}[\zeta_5]$ is identical on `389a1 / Q(i) / p=5` and `389a1 / Q(sqrt(-11)) / p=5`, while $S_{E^{-4}}$ and $S_{E^{-11}}$ differ by a factor of leading residue $2 \bmod \pi$, shifting the analytic ratio from $3 \pmod 5$ to $1 \pmod 5$ in exact lockstep with $1 + \rho_{\mathrm{alg}}$ shifting from $1 \pmod 5$ to $2 \pmod 5$.)*

### 4.2 Exact $\pi$-adic ($\bmod\,\pi^k$) and $\mathbb{Z}_p$ ($\bmod\,p^2$) Verdict and Correction Formulas (`[PROVED]` + `[VERIFIED NUMERICALLY]` + `[FALSIFIED]`)

Let $c_{\mathrm{BSD}} := (-1/2)^r \det_{V^-}(I_{r_-} - S_a) \in \mathbb{Z}_p$ denote the leading-term algebraic ratio ($-\frac{1}{8}(1 + \rho_{\mathrm{alg}})$ for $(2,1)$; $+\frac{1}{4}$ for $(2,0)$).

1. **Verdict in $\mathbb{Z}_p[\zeta_p]$ modulo $\pi^2, \pi^3, \dots, p = (\pi^{p-1}), p^2 = (\pi^{2p-2})$ (`[PROVED]` + `[VERIFIED NUMERICALLY]` + `[FALSIFIED]` naive exactness):**
   - **Naive exactness beyond $\bmod\,\pi$ / $\bmod\,\pi^2$ is `[FALSIFIED]`:** Neither $R_{\mathrm{Wave4}}$ nor $R_{\mathrm{sym}}$ equals $c_{\mathrm{BSD}}$ modulo $p = (\pi^{p-1})$ or modulo $p^2 = (\pi^{2p-2})$ at characters of order $p$.
   - **Exact $O(\pi)$ phase correction on $R_{\mathrm{Wave4}}$ (`[PROVED]` + `[VERIFIED NUMERICALLY]`):** Because $R_{\mathrm{Wave4}} = \zeta_p^{m_{\mathrm{hit}}} R_{\mathrm{sym}}$ and $\zeta_p^{m_{\mathrm{hit}}} = (1 + \pi)^{m_{\mathrm{hit}}} \equiv 1 + m_{\mathrm{hit}}\pi \pmod{\pi^2}$, $R_{\mathrm{Wave4}}$ deviates from $c_{\mathrm{BSD}}$ at $O(\pi)$ ($v_\pi = 1$) whenever $m_{\mathrm{hit}} \not\equiv 0 \pmod p$, obeying the exact modulo-$\pi^2$ law
     $$R_{\mathrm{Wave4}} \equiv c_{\mathrm{BSD}}\,(1 + m_{\mathrm{hit}}\pi) \pmod{\pi^2}, \qquad m_{\mathrm{hit}} \equiv \frac{3}{2}e_{N_E} + \frac{3}{2}e_{|D_F|} - 2e_{\bar{\mathfrak{p}}} \pmod p.$$
     Subtracting $c_{\mathrm{BSD}}(1 + m_{\mathrm{hit}}\pi)$ raises the $\pi$-adic valuation from $v_\pi = 1$ to $v_\pi = 2$ on all three 41-digit cases:
     - `389a1 / Q(i) / p=5` ($c_{\mathrm{BSD}} \equiv 8 \pmod{25} \equiv 3 \pmod 5$, $m_{\mathrm{hit}} = 2$): $c_{\mathrm{BSD}} m_{\mathrm{hit}} \equiv 3 \cdot 2 \equiv \mathbf{1} \pmod 5$; canonical $\pi$-digits of $R_{\mathrm{Wave4}}$ are **`[3, 1, 4, 1, 4, 4, 3, 2]`** vs $c_{\mathrm{BSD}} = \text{\textbf{`[3, 0, 0, 0, 4, 2, 3, 1]`}}$.
     - `389a1 / Q(sqrt(-11)) / p=5` ($c_{\mathrm{BSD}} \equiv 11 \pmod{25} \equiv 1 \pmod 5$, $m_{\mathrm{hit}} = 4$): $c_{\mathrm{BSD}} m_{\mathrm{hit}} \equiv 1 \cdot 4 \equiv \mathbf{4} \pmod 5$; canonical $\pi$-digits of $R_{\mathrm{Wave4}}$ are **`[1, 4, 2, 2, 3, 4, 3, 1]`** vs $c_{\mathrm{BSD}} = \text{\textbf{`[1, 0, 0, 0, 3, 4, 1, 2]`}}$.
     - `389a1 / Q(sqrt(-3)) / p=7` definite ($c_{\mathrm{BSD}} = 1/4 \equiv 37 \pmod{49} \equiv 2 \pmod 7$, $m_{\mathrm{hit}} = 2$): $c_{\mathrm{BSD}} m_{\mathrm{hit}} \equiv 2 \cdot 2 = \mathbf{4} \pmod 7$; canonical $\pi$-digits of $R_{\mathrm{Wave4}}$ are **`[2, 4, 1, 6, 6, 0, ...]`** vs $c_{\mathrm{BSD}} = \text{\textbf{`[2, 0, 0, 0, 0, 0, ...]`}}$.
   - **Exact $\bmod\,\pi^2$ validity and $O(\pi^2)$ subleading Taylor curvature on $R_{\mathrm{sym}}$ (`[PROVED]` + `[VERIFIED NUMERICALLY]`):** Once symmetrized to $R_{\mathrm{sym}} = \zeta_p^{-m_{\mathrm{hit}}} R_{\mathrm{Wave4}} \in \mathbb{Z}_p[\zeta_p + \zeta_p^{-1}]$, the $O(\pi)$ coefficient **vanishes identically** (`[3, 0, 1, 4, ...]` on `Q(i)/5`, `[1, 0, 1, 4, ...]` on `Q(sqrt(-11))/5`, `[2, 0, 6, 1, ...]` on `Q(sqrt(-3))/7`), verifying Theorem 2.2 ($R_{\mathrm{sym}} \equiv c_{\mathrm{BSD}} \pmod{\pi^2}$). At $O(\pi^2)$ ($v_\pi = 2$), $R_{\mathrm{sym}} - c_{\mathrm{BSD}}$ is genuinely non-zero due to the degree-$(r+2)$ subleading Taylor curvature $\widetilde{P}_{r+2}(u_c, u_a)\delta_\pi^2$ in Theorem 2.2(2) (crucially, on `389a1 / Q(sqrt(-11)) / p=5`, $e_{\bar{\mathfrak{p}}} = 0$ makes $E_{\bar{\mathfrak{p}}}(\chi_{\mathfrak{p}}^{-1}) = (1 - \alpha_5^{-1})^2 \in \mathbb{Z}_5^\times$ completely independent of $\zeta_5$, proving that the non-zero $\pi^2$-digit `1` arises purely from the fifth-order two-variable $p$-adic $L$-series curvature $\widetilde{P}_5$).

2. **Verdict in $\mathbb{Z}_p$ modulo $p^2$ under Galois Trace, Norm, and Geometric Mean (`[PROVED]` + `[VERIFIED NUMERICALLY]` + `[FALSIFIED]` naive mod-$p^2$ exactness):**
   **Proposition 4.1 (Galois Trace and Norm Folding of $\pi$-adic Subleading Terms) `[PROVED]`.**  
   *For every odd prime $p$, let $\pi = \zeta_p - 1$ and $\delta_\pi = \zeta_p^{(p+1)/2} - \zeta_p^{-(p+1)/2}$. Then (verified in `exp2_cubic_taylor_check.gp`):*
   $$\mathrm{Tr}_{\mathbb{Q}(\zeta_p)/\mathbb{Q}}(\pi^k) = (-1)^k p \quad (1 \le k \le p - 1), \qquad \mathrm{Tr}_{\mathbb{Q}(\zeta_p)/\mathbb{Q}}(\delta_\pi^{2k}) = (-1)^k \binom{2k}{k} p \quad \left(1 \le k \le \frac{p-1}{2}\right).$$
   *In particular, for $p = 5$, $\delta_\pi^2 = \zeta_5 + \zeta_5^{-1} - 2$ satisfies the Eisenstein equation $(\delta_\pi^2)^2 + 5\delta_\pi^2 + 5 = 0$, every $R_{\mathrm{sym}} \in \mathbb{Z}_5[\zeta_5 + \zeta_5^{-1}]$ writes uniquely as $R_{\mathrm{sym}} = \alpha_0 + \alpha_2 \delta_\pi^2$ ($\alpha_0, \alpha_2 \in \mathbb{Z}_5$), and:*
   1. *Because $\delta_\pi^4 = -5 - 5\delta_\pi^2$ has constant term $-5$, higher Taylor terms $c_4 \delta_\pi^4 + \dots$ fold directly into $\alpha_0 = c_{\mathrm{BSD}} - 5c_4 + O(5^2)$ at $O(5)$.*
   2. *The Galois average, Galois norm, and Teichmüller-anchored geometric mean $G(R) := \omega(c_{\mathrm{BSD}})\langle N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(R)\rangle^{1/4} \in \mathbb{Z}_5^\times$ satisfy modulo $25$:*
      $$\frac{1}{4}\mathrm{Tr}_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(R_{\mathrm{sym}}) \equiv \alpha_0 + 10\alpha_2 \pmod{25}, \qquad N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(R_{\mathrm{Wave4}}) = N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(R_{\mathrm{sym}}) \equiv (\alpha_0^2 - 5\alpha_0\alpha_2 + 5\alpha_2^2)^2 \pmod{25}.$$

   *Proof:* Expanding $\sum_{j=1}^{p-1} (\zeta_p^j - 1)^k = (-1)^k(p - 1) + \sum_{m=1}^k \binom{k}{m}(-1)^{k-m}(-1) = (-1)^k p$ and similarly $\sum_{j=1}^{p-1} (\zeta_p^j - \zeta_p^{-j})^{2k} = (-1)^k \binom{2k}{k}(p - 1) + (-1)^k \binom{2k}{k} = (-1)^k \binom{2k}{k} p$ proves both trace laws. For $p = 5$, $\frac{1}{4}\mathrm{Tr}(\delta_\pi^2) = \frac{-10}{4} = -\frac{5}{2} \equiv +10 \pmod{25}$, while $N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(\zeta_5^{m_{\mathrm{hit}}}) = 1$ implies $N(R_{\mathrm{Wave4}}) = N(R_{\mathrm{sym}}) = N_{\mathbb{Q}(\sqrt{5})/\mathbb{Q}}(\alpha_0 + \alpha_2\delta_\pi^2)^2 = (\alpha_0^2 - 5\alpha_0\alpha_2 + 5\alpha_2^2)^2$. $\square$

   Consequently, projecting an order-$p$ ratio from $\mathbb{Z}_p[\zeta_p]$ to $\mathbb{Z}_p$ via Galois trace or Galois norm preserves the leading identity **modulo $p$** (`holds_mod_p = true` on all cases) while converting the $O(\delta_\pi^2)$ and $O(\delta_\pi^4)$ subleading Taylor terms into explicit **$O(p)$ shifts modulo $p^2$** (`[VERIFIED NUMERICALLY]` in `exp2_cubic_results.json`):

| Case | $p^2$ | $c_{\mathrm{BSD}} \bmod p^2$ | $(\alpha_0, \alpha_2) \bmod 25$ | $\frac{1}{p-1}\mathrm{Tr}(R_{\mathrm{Wave4}}) \bmod p^2$ | $\frac{1}{p-1}\mathrm{Tr}(R_{\mathrm{sym}}) \bmod p^2$ | Geom. mean $G(R_{\mathrm{sym}}) \bmod p^2$ | $N(R_{\mathrm{sym}}) \bmod p^2$ vs $c_{\mathrm{BSD}}^{p-1} \bmod p^2$ | Exact $\bmod\,p$? | Exact $\bmod\,p^2$? |
|---|---|---|---|---|---|---|---|---|---|
| `389a1 / Q(i) / p=5` | $25$ | **$8$** ($\equiv 3 \bmod 5$) | $(8,\, 1)$ | $23$ ($+3\cdot 5$) | $18$ ($+2\cdot 5$) | $23$ ($+3\cdot 5$) | $16 \neq 21$ | **YES** (`3==3`) | **NO** ($O(5)$ shift) |
| `389a1 / Q(sqrt(-11)) / p=5` | $25$ | **$11$** ($\equiv 1 \bmod 5$) | $(6,\, 6)$ | $6$ ($-1\cdot 5$) | $16$ ($+1\cdot 5$) | $6$ ($-1\cdot 5$) | $21 \neq 16$ | **YES** (`1==1`) | **NO** ($O(5)$ shift) |
| `389a1 / Q(sqrt(-3)) / p=7` ($N_E$ inert, definite) | $49$ | **$37$** ($\equiv 2 \bmod 7$) | — | $37^*$ | $44$ ($+1\cdot 7$) | $30$ ($-1\cdot 7$) | $1 \neq 22$ | **YES** (`2==2`) | **NO** ($O(7)$ shift) |

*($^*$Note on `389a1 / Q(sqrt(-3)) / p=7`: $\frac{1}{6}\mathrm{Tr}(R_{\mathrm{Wave4}}) \equiv 37 \pmod{49}$ coincides with $1/4 \equiv 37 \pmod{49}$ by an accidental cancellation between the $m_{\mathrm{hit}} = 2$ phase shift and the subleading curvature trace shift, whereas $\frac{1}{6}\mathrm{Tr}(R_{\mathrm{sym}}) \equiv 44 \neq 37 \pmod{49}$ and $N(R_{\mathrm{Wave4}}) = N(R_{\mathrm{sym}}) \equiv 1 \neq 22 \equiv (1/4)^6 \pmod{49}$ confirm that the identity does not hold modulo $49$.)*

**Structural conclusion (`[PROVED]`):** At a single finite layer of characters of order $p$ (conductor $\mathfrak{p}^2$ vs. $p^2\mathcal{O}_F$), the relation $L_p(\chi_{\mathfrak{p}}^{-1})/L_p(\chi_{\mathrm{cyc}}) \equiv (-1/2)^r \det_{V^-}(I_{r_-} - S_a)$ is an exact **modulo-$\pi$** theorem on $R_{\mathrm{Wave4}}$ and an exact **modulo-$\pi^2$** theorem on the functional-equation-symmetrized ratio $R_{\mathrm{sym}} = \zeta_p^{-m_{\mathrm{hit}}} R_{\mathrm{Wave4}}$, whose Galois trace and norm reduce to $(-1/2)^r \det_{V^-}(I_{r_-} - S_a)$ **modulo $p$** in $\mathbb{Z}_p$. Pushing the leading-term extraction to modulo $p^2$ without contamination from the $O(\delta_\pi^2)$ and $O(\delta_\pi^4)$ subleading Taylor curvature forms $\widetilde{P}_{r+2}, \widetilde{P}_{r+4}$ requires multi-layer Mazur–Tate / Bianchi interpolation across characters of order $p^2$ (conductor $\mathfrak{p}^3$), just as extracting the one-variable cyclotomic regulator modulo $p^2$ requires combining layers $\theta_1$ and $\theta_2$.

---

## 5. References (`[CITED]`)

### Published Peer-Reviewed Literature
- M. Bertolini and H. Darmon (1996), *Heegner points on Mumford–Tate curves*, Invent. Math. **126**, 413–456.
- M. Bertolini and H. Darmon (2001), *The $p$-adic $L$-functions of modular elliptic curves*, in *Mathematics Unlimited — 2001 and Beyond*, Springer, 109–170.
- D. Disegni (2017), *On the $p$-adic Birch and Swinnerton-Dyer conjecture for elliptic curves over number fields*, Compositio Math. **153**, 1987–2027.
- H. Hida (1988), *A $p$-adic measure attached to the zeta functions associated with two elliptic modular forms. II*, Ann. Inst. Fourier (Grenoble) **38**, 1–83.
- B. Mazur, J. Tate, and J. Teitelbaum (1986), *On $p$-adic analogues of the conjectures of Birch and Swinnerton-Dyer*, Invent. Math. **84**, 1–48.
- J. Nekovář (2006), *Selmer Complexes*, Astérisque **310**, Soc. Math. France (§11: $p$-adic height pairings and Bockstein spectral sequences).
- B. Perrin-Riou (1988), *Fonctions $L$ $p$-adiques associées à une forme quadratique et points de Heegner*, J. Reine Angew. Math. **389**, 1–51.
- B. Perrin-Riou (1992), *Théorie d'Iwasawa et hauteurs $p$-adiques*, Invent. Math. **109**, 137–185.
- B. Perrin-Riou (1993), *Théorie d'Iwasawa et hauteurs $p$-adiques (cas des variétés abéliennes)*, Séminaire de Théorie des Nombres, Paris, 1990–91, Progr. Math. **108**, 203–220.
- K. Rubin (1992), *$p$-adic $L$-functions and rational points on elliptic curves with complex multiplication*, Invent. Math. **107**, 323–350.
- P. Schneider (1985), *$p$-adic height pairings. II*, Invent. Math. **79**, 329–374.

### Preprints (Strictly Separated)
- M. Calonge Fabregat (2026), `arXiv:2611.09192` *(unrefereed preprint; cited solely as motivation for investigating rank-$(2+1)$ two-variable $p$-adic height determinants; zero proof steps above depend on it)*.

---

## 6. Reproducible Artifact Inventory (`experiments/cubic_law_and_rank_jump/`)

| File | SHA-256 | Precision Type | Role |
|---|---|---|---|
| `exp2_cubic_taylor_check.gp` | `652394b10ea246731e59a525192cca667894bc62b851af6c569824be92ceb004` | Exact symbolic & cyclotomic | Standalone PARI/GP proof certificate for symbolic Schur determinants $(2,0),(2,1),(3,1),(2,2)$, symmetric coordinate $u(T)$ oddness & $(-1/2)$ ratio, Gauss-sum shifts, and $\mathrm{Tr}(\pi^k)/\mathrm{Tr}(\delta_\pi^{2k})$ |
| `exp2_cubic_algebraic_heights_verify.py` | `cbcc0a91e0570e2cbf4ef9b4a0d75995d01f21c23c48319fee12d38017ba309e` | Exact $p$-adic (`O(p^8)+`) | Verifies $\tau$-block decomposition, Schur invariance under $\mathrm{GL}_2 \times \mathrm{GL}_1$, Nekovář kernel-restriction formula, Wave 3/4 agreement, and Proposition 3.3 (= Synthesis Prop. 2.4) $\mathbb{F}_p$-corank law across all 7 Heegner cases + 5 `exp4` hits |
| `exp2_cubic_algebraic_heights.json` | `1a8ae7570f622f8ac4f7eb8423b8475cced5c9be05006f2b269eb6356429d4c9` | Exact $p$-adic (`O(p^7)`–`O(p^9)`) | JSON receipt for `exp2_cubic_algebraic_heights_verify.py` (`5.74 s`) |
| `exp2_cubic_highprec_lval_modp2.py` | `d22282ee04432612cebb89ed2c37531b51c166ea5f7a85b2efae2c86b8018e9f` | 180-bit Bessel-$K_1$ (`~41 digits`) + exact $\mathbb{Z}[\zeta_p]$ | Evaluates all Galois conjugates to 41+ digits on `389a1/Q(i)/5`, `389a1/Q(sqrt(-11))/5`, and `389a1/Q(sqrt(-3))/7`, lifts to $\mathbb{Z}[\zeta_p]$ (`err <= 3.9e-42`), and tests all $\bmod\,\pi^k$ and $\bmod\,p^2$ formulas |
| `exp2_cubic_results.json` | `4540bf202c76c2473a7b512c9855e2fe2ca22254aa290d7b09c39215f302f7db` | 41-digit float + exact $\mathbb{Z}[\zeta_p]$ | Complete JSON receipt for `exp2_cubic_highprec_lval_modp2.py` (`45.22 s`) |
| `exp5_1933a1_h5_ord2_cert.py` | `ff3b07a48733ec4efa70bdef8bcc45747565fe988d2b24e9926fa08c88b0b6ce` | Exact root numbers + 180-bit Bessel $F_0, F_1, F_2$ (`45+` digits) | Certifies `1933a1 / Q(i) / H_{p_5^2}` order-2 central vanishing and $46$-digit $L''(1)$ + PARI `lfun` cross-check |
| `exp5_1933a1_h5_ord2_cert.json` | `28ea545ccd68b6af446cc20afd076eba5cbba897adc5499f6c2de9727654f591` | Exact + $46$-digit float receipt | JSON receipt for `exp5_1933a1_h5_ord2_cert.py` (`258.31 s`) |
| `exp5_corank_and_large_disc_dichotomy.py` | `2b7576ba4a6394469f7111837aa9080fe87ea30e36e065ccad15ff8b1bb9d433` | Exact $p$-adic + 180-bit Bessel (`bound <= 5e-23`) | Verifies Prop. 2.4 corank law, re-inspects 15 skipped triples, and runs 13-triple Large-$|D_F|$ & $p=7$ Branch-A vs. Branch-B stress test |
| `exp5_corank_and_large_disc_dichotomy.json` | `866f51c0a139d3b4d8abfc9f8e1ccda7018a2130823b8cc7adce0cedc34a2ae5` | Exact $p$-adic + 180-bit + $\mathbb{Z}[\zeta_p]$ lifts | Complete JSON receipt for `exp5_corank_and_large_disc_dichotomy.py` (`604.17 s`) |
| `exp5_corank_and_large_disc_dichotomy.log` | `d68a76b77cf6d9969d675341a06ab917c12a89c8f28913a98e87aecce2c8c10c` | Execution log | UTF-8 execution log of `exp5_corank_and_large_disc_dichotomy.py` |
