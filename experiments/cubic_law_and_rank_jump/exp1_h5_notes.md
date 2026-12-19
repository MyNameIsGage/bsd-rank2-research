# Objective 1 Technical Report: Resolution of the `389a1` / $\mathbb{Q}(\sqrt{-19})$ / $p = 5$ Analytic and Algebraic $+4$ Rank Jumps

**Directory:** `experiments/cubic_law_and_rank_jump/`  
**File Prefix:** `exp1_h5_*`  
**Curve:** $E = \mathrm{389a1}$, minimal Weierstrass equation $y^2 + y = x^3 + x^2 - 2x$ ($N_E = 389$, prime split multiplicative reduction $a_{389}(E) = +1$, $\Delta_E = 389$, $\mathrm{rk}_{\mathrm{alg}}(E/\mathbb{Q}) = 2$, $E(\mathbb{Q})_{\mathrm{tors}} = \{\mathcal{O}\}$).  
**Base Quadratic Field:** $F = \mathbb{Q}(\sqrt{-19})$, fundamental discriminant $D_F = -19$, ring of integers $\mathcal{O}_F = \mathbb{Z}[\omega]$ with $\omega = \frac{1 + \sqrt{-19}}{2}$ ($\omega^2 - \omega + 5 = 0$), class number $h_F = 1$, unit group $\mathcal{O}_F^\times = \{\pm 1\}$, $\mathrm{rk}_{\mathrm{alg}}(E^{(-19)}/\mathbb{Q}) = 1$, $\mathrm{rk}_{\mathrm{alg}}(E/F) = 3$.

---

## Epistemic Hygiene & Precision Separation

1. **Explicit Claim Tags:** Every mathematical assertion in this document carries an explicit epistemic tag: `[PROVED]`, `[CITED]`, `[VERIFIED NUMERICALLY]`, `[CONJECTURE / LEAD]`, or `[FALSIFIED]`.
2. **Exact Algebraic vs. Floating-Point Separation:**
   - **Exact algebraic and integer results (`[PROVED]`):** Ray and ring class group structures in PARI/GP; exact cyclotomic Gauss sums in $\mathbb{Z}[\zeta_{p^2}]$; exact local and global root numbers; explicit class-field defining polynomials, discriminants, subfield lattices, and Frobenius prime-splitting audits; exact rational/number-field verification of the Heegner point $P_1 \in E(H_5^+) \setminus E(F)$ on $y^2 + y = x^3 + x^2 - 2x$; exact triviality of torsion $E(H_5^+)_{\mathrm{tors}} = E(H_{\mathfrak{p}_5^2})_{\mathrm{tors}} = \{\mathcal{O}\}$; unconditional Galois-module proof of $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$; and exact $\mathbb{F}_2$-linear Schaefer–Stoll $2$-Selmer group computations over $\mathbb{Q}$ (unconditional) and over the degree-$5$ subfield $K_5$ (with `bnfcertify(K_5) = 1` unconditional on $K_5$ and GRH-conditional on `bnfinit` of the degree-$15$ $2$-division extension $L_{15} = K_5(E[2])$).
   - **High-precision floating-point evaluations (`[VERIFIED NUMERICALLY]`):** All $180$-bit ($54.19$-digit fixed-point) Bessel-$K_1$/$K_0$ central $L$-values $L(E/F, \chi^k, 1)$ and first derivatives $L'(E/F, \chi^k, 1)$ (supported by proved worst-case analytic truncation error bounds $\le 1.35 \times 10^{-38}$ across $t \in \{0.90, 1.00, 1.12\}$ [$5.12 \times 10^{-41}$ at $t = 1.00$] for $\chi_{\mathfrak{p}_5}^k$ and $\le 2.16 \times 10^{-30}$ across $t \in \{0.97, 1.00, 1.03\}$ [$2.13 \times 10^{-32}$ on $L'(1)$ at $t = 1.00$] for $\chi_{\mathrm{anti},5}^k$, plus multi-point functional-equation $t$-invariance to $10^{-40}$–$10^{-48}$), as well as $265$-digit Néron–Tate canonical height determinants and the $38$-digit Gross–Zagier–Zhang height-derivative comparison.
3. **Published Theorems vs. Preprints:** All theoretical arguments rely exclusively on peer-reviewed published theorems: Deligne (1973) `[CITED]`, Tate (1979) `[CITED]`, Rohrlich (1994) `[CITED]`, Gross (1984) `[CITED]`, Gross–Zagier (1986) `[CITED]`, Zhang (2001) `[CITED]`, and Schaefer (1996) `[CITED]`. The preprint of Calonge Fabregat (`arXiv:2611.09192` `[CITED]`) is mentioned solely as historical motivation for Wave 4's $p$-adic cubic form and is never used in any proof.

---

## Executive Summary: Two Distinct Order-5 Extensions at $p = 5$, Both Exhibiting $+4$ Analytic Rank Jumps for Opposite Reasons

Inspection of the Wave 4 codebase (`mission1b_analytic_cubic_engine.py`, line 739; `mission1c_audit_and_multiprime.py`, lines 173–175; `mission1d_d19_conjugates_and_p11_p13.py`, lines 259–281) reveals a critical structural distinction between the character evaluated in Wave 4 and the anticyclotomic dihedral character of the ring-class tower $H_5^+ / F$:

1. **The Wave 4 Character $\chi_{\mathfrak{p}_5}$ (Single-Prime Ray-Class Extension $H_{\mathfrak{p}_5^2} / F$) (`[PROVED]` + `[VERIFIED NUMERICALLY]`):**
   - In $F = \mathbb{Q}(\sqrt{-19})$, $(5)\mathcal{O}_F = \mathfrak{p}_5 \bar{\mathfrak{p}}_5$ splits into $\mathfrak{p}_5 = (\omega)$ and $\bar{\mathfrak{p}}_5 = (1 - \omega)$. Wave 4 evaluated the single-prime ray-class character $\chi_{\mathfrak{p}_5}$ of Hecke conductor $\mathfrak{f}(\chi_{\mathfrak{p}_5}) = \mathfrak{p}_5^2$ ($N_{F/\mathbb{Q}}(\mathfrak{p}_5^2) = 25$, Rankin–Selberg conductor $N_L = 184{,}775^2$).
   - Complex conjugation $\tau \in \mathrm{Gal}(F/\mathbb{Q})$ maps $\tau \cdot \chi_{\mathfrak{p}_5}^k = \chi_{\bar{\mathfrak{p}}_5}^k \neq \chi_{\mathfrak{p}_5}^{\pm k}$ `[PROVED]`. Thus $H_{\mathfrak{p}_5^2}$ is non-Galois over $\mathbb{Q}$, contains **no** degree-$5$ subfield over $\mathbb{Q}$ `[PROVED]`, and its global root numbers are primitive **50th roots of unity** $w(E/F, \chi_{\mathfrak{p}_5}^k) = \exp(2\pi i \cdot \{9, 13, 37, 41\}/50) \neq \pm 1$ `[PROVED]`.
   - Consequently, central vanishing $L(E/F, \chi_{\mathfrak{p}_5}^k, 1) = 0$ is **genuinely unforced by root-number parity** `[PROVED]`.
   - Increasing precision to $180$ fractional bits with $B = 15{,}000{,}000$ Dirichlet terms **falsifies** any nonzero plateau above $5.13 \times 10^{-41}$ `[FALSIFIED]` and confirms $|L(E/F, \chi_{\mathfrak{p}_5}^k, 1)| \le 9.72 \times 10^{-49}$ at $t = 1.00$ (with rigorous analytic truncation error $5.12 \times 10^{-41}$ at $t = 1.00$ [$\le 1.35 \times 10^{-38}$ across $t \in \{0.90, 1.00, 1.12\}$] and $3$-point $t$-invariance $\le 5.59 \times 10^{-47}$) alongside nonzero simple-zero derivatives $|L'(\chi_{\mathfrak{p}_5}^{\pm 1}, 1)| = 3.08935269115801492353023708444736083564978\dots$ and $|L'(\chi_{\mathfrak{p}_5}^{\pm 2}, 1)| = 43.7621953337628839734416435196905528699486\dots$ `[VERIFIED NUMERICALLY]`. Thus $\mathrm{rk}_{\mathrm{an}}(E/H_{\mathfrak{p}_5^2}) = 3 + 4 = 7$ `[VERIFIED NUMERICALLY]`, while $\mathrm{rk}_{\mathrm{alg}}(E(H_{\mathfrak{p}_5^2})) = 7$ remains `[CONJECTURE / LEAD]` under BSD.

2. **The Anticyclotomic Dihedral Ring-Class Character $\chi_{\mathrm{anti},5} = \chi_{\mathfrak{p}_5}\chi_{\bar{\mathfrak{p}}_5}^{-1}$ ($H_5^+ / F$ and Subfield $K_5 / \mathbb{Q}$) (`[PROVED]` + `[VERIFIED NUMERICALLY]`):**
   - For the order $\mathcal{O}_{F,c} = \mathbb{Z} + c\mathcal{O}_F$, $\mathrm{Pic}(\mathcal{O}_{F,5}) \cong C_4$ has order $4$ (no order-$5$ quotient), whereas $\mathrm{Pic}(\mathcal{O}_{F,25}) \cong C_{20} \cong C_4 \times C_5$ cuts out the unique first anticyclotomic $5$-layer $H_5^+ / F$ via $\chi_{\mathrm{anti},5} = \chi_{\mathfrak{p}_5}\chi_{\bar{\mathfrak{p}}_5}^{-1}$ of conductor $\mathfrak{f}(\chi_{\mathrm{anti},5}) = 25\mathcal{O}_F = \mathfrak{p}_5^2 \bar{\mathfrak{p}}_5^2$ ($N_{F/\mathbb{Q}}(25\mathcal{O}_F) = 625$, $\sqrt{N_L} = 4{,}619{,}375$) `[PROVED]`.
   - Here $\tau \cdot \chi_{\mathrm{anti},5}^k = \chi_{\mathrm{anti},5}^{-k} = \overline{\chi_{\mathrm{anti},5}^k}$, $H_5^+ / \mathbb{Q}$ is dihedral ($D_5$) with degree-$5$ subfield $K_5: x^5 + 35x^3 - 40x^2 + 160x - 232 = 0$, every Dirichlet coefficient $a_n(E/F, \chi_{\mathrm{anti},5}^k) \in \mathbb{Z}[\frac{\sqrt{5}-1}{2}] \subset \mathbb{R}$ is real, and because $389$ splits in $F$ ($\left(\frac{-19}{389}\right) = +1$, the Heegner hypothesis), $w(E/F, \chi_{\mathrm{anti},5}^k) = -1$ for all $k = 1, 2, 3, 4$ `[PROVED]`. Thus $L(E/F, \chi_{\mathrm{anti},5}^k, 1) = 0$ **is unconditionally forced by root-number parity** `[PROVED]`.
   - Evaluating $B = 250{,}000{,}000$ terms at $180$-bit precision yields $40$-digit non-trivial functional-equation cancellation $|S_+(t) - S_-(t)| \le 3.61 \times 10^{-40}$ at $t \in \{0.97, 1.03\}$ (rigorous bounds $2.16 \times 10^{-30}$ at $t = 0.97$ and $2.08 \times 10^{-30}$ at $t = 1.03$) and positive derivatives $L'(\chi_{\mathrm{anti},5}^{\pm 1}, 1) = 60.358191682902555922\dots > 0$, $L'(\chi_{\mathrm{anti},5}^{\pm 2}, 1) = 8.740400893983830140\dots > 0$ (rigorous bounds $2.13 \times 10^{-32}$ at $t = 1.00$ and $4.50 \times 10^{-32}$ at $t = 1.03$) `[VERIFIED NUMERICALLY]`, establishing $\mathrm{rk}_{\mathrm{an}}(E/H_5^+) = 7$ `[VERIFIED NUMERICALLY]`.
   - **Unconditional Algebraic Proof of $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$ (`[PROVED]`) and GRH-Certified Equality $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) = 7$:** By $265$-digit modular parametrization of the $20$ CM Heegner points of discriminant $D_{25} = -11{,}875$ on $X_0(389)$, we construct an explicit algebraic point $P_1 \in E(H_5^+) \setminus E(F)$ ($64$-digit rational denominator in $K_5$) and verify $y(P_1)^2 + y(P_1) = x(P_1)^3 + x(P_1)^2 - 2x(P_1)$ in **exact polynomial arithmetic**, along with $E(H_5^+)_{\mathrm{tors}} = \{\mathcal{O}\}$ and $\sum_{g \in C_5} g(P_1) = \mathcal{O}$ `[PROVED]`. By $\mathbb{Q}$-irreducibility of $\Phi_5$, this unconditionally proves $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$ `[PROVED]`. Matching Schaefer–Stoll $2$-Selmer computations over $K_5$ give $\dim_{\mathbb{F}_2}\mathrm{Sel}^{(2)}(E/K_5) = 4$ and $\dim_{\mathbb{F}_2}\mathrm{Sel}^{(2)}(E^{(-19)}/K_5) = 3$, proving $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) = 7$ and $\Sha(E/K_5)[2] = \Sha(E^{(-19)}/K_5)[2] = 0$ conditional only on GRH for `bnfinit` of the degree-$15$ field $K_5(E[2])$.

---

## 1. Deliverable 1: Exact Character Classification, Conductors, $\tau$-Action, and Root Numbers

### 1.1 Structure of $\mathrm{Cl}_{25\mathcal{O}_F}(F)$ and the Six Order-5 Extensions

Let $F = \mathbb{Q}(\sqrt{-19})$ with $\mathcal{O}_F = \mathbb{Z}[\omega]$, $\omega = \frac{1 + \sqrt{-19}}{2}$, $\omega^2 - \omega + 5 = 0$. Since $N_{F/\mathbb{Q}}(\omega) = 5$ and $\omega + \bar{\omega} = 1$, the prime $5$ splits in $\mathcal{O}_F$ into two principal prime ideals `[PROVED]`:
$$(5)\mathcal{O}_F = \mathfrak{p}_5 \bar{\mathfrak{p}}_5, \qquad \mathfrak{p}_5 = (\omega), \qquad \bar{\mathfrak{p}}_5 = (1 - \omega) = (\bar{\omega}).$$
The isomorphisms $\iota_{\mathfrak{p}_5}, \iota_{\bar{\mathfrak{p}}_5}: \mathcal{O}_F \to \mathbb{Z}/25\mathbb{Z}$ reducing modulo $\mathfrak{p}_5^2$ and $\bar{\mathfrak{p}}_5^2$ are given explicitly by $\iota_{\mathfrak{p}_5}(x + y\omega) \equiv x + 5y \pmod{25}$ (since $5^2 - 5 + 5 = 25 \equiv 0 \pmod{25}$ and $\omega \mapsto 5 \in 5\mathbb{Z}/25\mathbb{Z}$) and $\iota_{\bar{\mathfrak{p}}_5}(x + y\omega) \equiv x + 21y \pmod{25}$ (since $1 - \omega \mapsto -20 \equiv 5 \pmod{25}$) `[PROVED]`.

Because $h_F = 1$ and $\mathcal{O}_F^\times = \{\pm 1\}$, for any nonzero ideal $\mathfrak{m} \subset \mathcal{O}_F$ we have $\mathrm{Cl}_{\mathfrak{m}}(F) \cong (\mathcal{O}_F/\mathfrak{m})^\times / \{\pm 1\}$ `[PROVED]`. In particular (`exp1_h5_root_numbers.py`):
- $\mathrm{Cl}_{5\mathcal{O}_F}(F) \cong (\mathbb{F}_5^\times \times \mathbb{F}_5^\times)/\{\pm 1\} \cong C_4 \times C_2$ (order $8$, trivial $5$-primary part) `[PROVED]`.
- $\mathrm{Cl}_{\mathfrak{p}_5^2}(F) \cong (\mathbb{Z}/25\mathbb{Z})^\times / \{\pm 1\} \cong C_{10}$, and $\mathrm{Cl}_{\bar{\mathfrak{p}}_5^2}(F) \cong C_{10}$ `[PROVED]`.
- $\mathrm{Cl}_{25\mathcal{O}_F}(F) \cong \bigl((\mathbb{Z}/25\mathbb{Z})^\times \times (\mathbb{Z}/25\mathbb{Z})^\times\bigr)/\{\pm 1\} \cong C_{20} \times C_{10}$ (order $200$), whose maximal elementary abelian $5$-quotient is $\mathrm{Cl}_{25\mathcal{O}_F}(F) / 5\,\mathrm{Cl}_{25\mathcal{O}_F}(F) \cong \mathbb{F}_5 \times \mathbb{F}_5$, containing $\frac{5^2 - 1}{5 - 1} = 6$ cyclic degree-$5$ extensions of $F$ `[PROVED]`.
- For the quadratic orders $\mathcal{O}_{F,c} = \mathbb{Z} + c\mathcal{O}_F$, the ring class group orders are $h(\mathcal{O}_{F,5}) = 5(1 - \frac{1}{5}) = 4$ (`Pic(O_{F,5}) = C_4`, no degree-$5$ quotient) and $h(\mathcal{O}_{F,25}) = 25(1 - \frac{1}{5}) = 20$ (`Pic(O_{F,25}) = C_{20} = C_4 x C_5`) `[PROVED]`.

Let $\psi_5: (\mathbb{Z}/25\mathbb{Z})^\times \to \mu_5$ be the order-$5$ Dirichlet character of conductor $25$ defined by
$$u^4 \equiv 1 + 5\,e(u) \pmod{25}, \qquad \psi_5(u) := \zeta_5^{e(u)}, \qquad \zeta_5 = e^{2\pi i / 5}.$$
Since $(-1)^4 = 1$, $\psi_5(-1) = 1$. Thus $\chi_{\mathfrak{p}_5}((\alpha)) := \psi_5(\iota_{\mathfrak{p}_5}(\alpha))$ (for $\mathfrak{p}_5 \nmid (\alpha)$) and $\chi_{\bar{\mathfrak{p}}_5}((\alpha)) := \psi_5(\iota_{\bar{\mathfrak{p}}_5}(\alpha))$ (for $\bar{\mathfrak{p}}_5 \nmid (\alpha)$) are well-defined finite-order Hecke characters of $F$ of exact conductors $\mathfrak{f}(\chi_{\mathfrak{p}_5}) = \mathfrak{p}_5^2$ and $\mathfrak{f}(\chi_{\bar{\mathfrak{p}}_5}) = \bar{\mathfrak{p}}_5^2$, spanning $\mathrm{Hom}(\mathrm{Cl}_{25\mathcal{O}_F}(F), \mu_5) \cong \mathbb{F}_5 \chi_{\mathfrak{p}_5} \oplus \mathbb{F}_5 \chi_{\bar{\mathfrak{p}}_5}$ `[PROVED]`.

### 1.2 Action of $\tau \in \mathrm{Gal}(F/\mathbb{Q})$ and Conductors of Twisted $L$-Functions

For $\alpha = x + y\omega \in \mathcal{O}_F$, complex conjugation gives $\tau(\alpha) = x + y(1 - \omega) = (x + y) - y\omega$, so
$$\iota_{\mathfrak{p}_5}(\tau(\alpha)) \equiv (x + y) - 5y = x - 4y \equiv x + 21y = \iota_{\bar{\mathfrak{p}}_5}(\alpha) \pmod{25}.$$
Hence $(\tau \cdot \chi_{\mathfrak{p}_5})(\mathfrak{a}) := \chi_{\mathfrak{p}_5}(\tau(\mathfrak{a})) = \chi_{\bar{\mathfrak{p}}_5}(\mathfrak{a})$ `[PROVED]`. Decomposing $\mathbb{F}_5 \chi_{\mathfrak{p}_5} \oplus \mathbb{F}_5 \chi_{\bar{\mathfrak{p}}_5}$ under $\tau$ yields:

| Character Family ($k \in \{1,2,3,4\}$) | Basis Expression | Hecke Conductor $\mathfrak{f}(\chi^k)$ | Norm $N_{F/\mathbb{Q}}(\mathfrak{f})$ | $\sqrt{N_L(E/F, \chi^k)}$ | $\tau$-Action $\tau \cdot \chi^k$ | Extension over $\mathbb{Q}$ |
|---|---|---|---:|---:|---|---|
| Wave-4 single-prime $\chi_{\mathfrak{p}_5}^k$ | $\chi_{\mathfrak{p}_5}^k$ | $\mathfrak{p}_5^2 = (\omega^2)$ | $25$ | $389 \cdot 19 \cdot 25 = 184{,}775$ | $\chi_{\bar{\mathfrak{p}}_5}^k \neq \chi_{\mathfrak{p}_5}^{\pm k}$ | Non-Galois deg $10$ (closure deg $50$, $(C_5 \times C_5) \rtimes C_2$) |
| Conjugate single-prime $\chi_{\bar{\mathfrak{p}}_5}^k$ | $\chi_{\bar{\mathfrak{p}}_5}^k$ | $\bar{\mathfrak{p}}_5^2 = ((1-\omega)^2)$ | $25$ | $184{,}775$ | $\chi_{\mathfrak{p}_5}^k \neq \chi_{\bar{\mathfrak{p}}_5}^{\pm k}$ | Non-Galois deg $10$ ($\tau(H_{\mathfrak{p}_5^2})$, closure deg $50$) |
| Anticyclotomic dihedral $\chi_{\mathrm{anti},5}^k$ | $\chi_{\mathfrak{p}_5}^k \chi_{\bar{\mathfrak{p}}_5}^{-k}$ | $25\mathcal{O}_F = \mathfrak{p}_5^2 \bar{\mathfrak{p}}_5^2$ | $625$ | $389 \cdot 19 \cdot 625 = 4{,}619{,}375$ | $\chi_{\mathrm{anti},5}^{-k} = \overline{\chi_{\mathrm{anti},5}^k}$ | Dihedral $D_5$ ($H_5^+$, subfield $K_5$) |
| Cyclotomic $\chi_{\mathrm{cyc},5}^k$ | $\chi_{\mathfrak{p}_5}^k \chi_{\bar{\mathfrak{p}}_5}^k = \psi_5^k \circ N_{F/\mathbb{Q}}$ | $25\mathcal{O}_F = \mathfrak{p}_5^2 \bar{\mathfrak{p}}_5^2$ | $625$ | $4{,}619{,}375$ | $+\chi_{\mathrm{cyc},5}^k$ | Abelian $C_{10}$ ($F \cdot \mathbb{Q}(\zeta_{25})^{\mu_4}$, where $\mathbb{Q}(\zeta_{25})^{\mu_4} \subset \mathbb{Q}(\zeta_{25})^+$ is the unique degree-$5$ subfield) |

*(Note: For $\chi_{\mathrm{cyc},5}^k$, $L(E/F, \chi_{\mathrm{cyc},5}^k, 1) = L(E/\mathbb{Q}, \psi_5^k, 1) L(E^{(-19)}/\mathbb{Q}, \psi_5^k, 1) \neq 0$ with $v_\pi = 3$ as already verified in Wave 4. The remaining two lines $\chi_{\mathfrak{p}_5}\chi_{\bar{\mathfrak{p}}_5}^2$ and $\chi_{\mathfrak{p}_5}^2\chi_{\bar{\mathfrak{p}}_5}$ form a $\tau$-conjugate non-Galois pair of conductor $25\mathcal{O}_F$.)*

### 1.3 Theorem on Local and Global Root Numbers and Parity Forcing

**Proposition 1.1 (Exact Cyclotomic Gauss Sum) `[PROVED]`.** *For every odd prime $p$ and $k \in \{1, \dots, p-1\}$, let $a_k \equiv k^p \pmod{p^2}$ be the unique Teichmüller lift in $\{1, \dots, p^2 - 1\}$ satisfying $a_k^{p-1} \equiv 1 \pmod{p^2}$ and $a_k \equiv k \pmod p$. For $\psi_p(u) = e^{2\pi i e(u)/p}$ with $u^{p-1} \equiv 1 + p e(u) \pmod{p^2}$,*
$$\tau_{\mathrm{Gauss}}(\psi_p^k) := \sum_{u \in (\mathbb{Z}/p^2\mathbb{Z})^\times} \psi_p^k(u)\, e^{2\pi i u / p^2} = p\, e^{2\pi i a_k / p^2}.$$

*Proof.* Write $u \equiv a(1 + pb) \pmod{p^2}$ with $a^{p-1} \equiv 1 \pmod{p^2}$ ($a \in \{a_1, \dots, a_{p-1}\}$) and $b \in \{0, \dots, p-1\}$. Then $u^{p-1} \equiv (1 + pb)^{p-1} \equiv 1 - pb \equiv 1 + p(p - b) \pmod{p^2}$, so $\psi_p^k(u) = e^{-2\pi i k b / p}$. Summing over $b$ gives $\sum_{b=0}^{p-1} e^{2\pi i b(a - k)/p} e^{2\pi i a / p^2}$, which vanishes unless $a \equiv k \pmod p$ (i.e., $a = a_k$), where it equals $p\, e^{2\pi i a_k / p^2}$. For $p = 5$, $(a_1, a_2, a_3, a_4) = (1, 7, 18, 24)$. Verified identically in $\mathbb{Z}[\zeta_{p^2}]$ for $p \in \{5, 7, 13\}$ (`exp1_h5_root_numbers.py`). $\square$

**Theorem 1.2 (Exact Local/Global Root Numbers and Forcing Dichotomy) `[PROVED]`.** *Let $E = \mathrm{389a1}$ over $F = \mathbb{Q}(\sqrt{-19})$ and $k \in \{1, 2, 3, 4\}$.*

1. **Single-Prime Ray-Class Character $\chi_{\mathfrak{p}_5}^k$:** *In the functional equation $\Lambda(E/F, \chi_{\mathfrak{p}_5}^k, s) = w(E/F, \chi_{\mathfrak{p}_5}^k)\,\Lambda(E/F, \chi_{\mathfrak{p}_5}^{-k}, 2 - s)$ with $\Lambda(s) = (184{,}775)^s (2\pi)^{-2s} \Gamma(s)^2 L(s)$, the local root numbers of $\pi_E \times \mathrm{Ind}_F^{\mathbb{Q}}(\chi_{\mathfrak{p}_5, \mathrm{id}}^k)$ over $\mathbb{Q}$ are:*
   - $w_\infty = (-1)^2 = +1$;
   - $w_{389} = \left(\frac{-19}{389}\right) \chi_{\mathfrak{p}_5}^k(389\mathcal{O}_F) = (+1)\,\zeta_5^{3k}$ *(since $389 \equiv 14 \pmod{25}$ and $14^4 \equiv 16 = 1 + 5\cdot 3 \pmod{25}$; Rohrlich 1994, Prop. 2 `[CITED]`)*;
   - $w_{19} = \lambda_{F_{19}/\mathbb{Q}_{19}}^2\, \chi_{\mathfrak{p}_5}^k((\sqrt{-19}))^2 = (-1)\, \chi_{\mathfrak{p}_5}^k(19\mathcal{O}_F) = -\zeta_5^{4k}$ *(since $19^4 \equiv 21 = 1 + 5\cdot 4 \pmod{25}$; Deligne 1973 / Tate 1979 `[CITED]`)*;
   - $w_5 = w_{\mathfrak{p}_5} \cdot w_{\bar{\mathfrak{p}}_5} = \Bigl(\chi_{\mathfrak{p}_5}^k(\bar{\mathfrak{p}}_5)^{-4} \bigl(\tau_{\mathrm{Gauss}}(\psi_5^k)/5\bigr)^2\Bigr) \cdot (+1) = \zeta_5^{-4k}\, e^{2\pi i (2a_k/25)}$ *(since $5 = \omega(1-\omega)$ in $F_{\mathfrak{p}_5} = \mathbb{Q}_5$ gives $\mu_{\mathfrak{p}_5}(5) = \chi_{\mathfrak{p}_5}^k(\bar{\mathfrak{p}}_5)^{-1}$ and $\iota_{\mathfrak{p}_5}(1-\omega) \equiv 21 \pmod{25}$, $21^4 \equiv 6 = 1 + 5\cdot 1 \pmod{25}$)*;
   - $w_\ell = +1$ *for all $\ell \notin \{\infty, 5, 19, 389\}$.*

   *Multiplying all local factors yields primitive $50$th roots of unity $w(E/F, \chi_{\mathfrak{p}_5}^k) = \exp\!\bigl(2\pi i (\frac{1}{2} + \frac{2a_k - 10k}{25})\bigr) \neq \pm 1$:*
   $$w(E/F, \chi_{\mathfrak{p}_5}^1) = e^{2\pi i \cdot 9/50}, \quad w(E/F, \chi_{\mathfrak{p}_5}^2) = e^{2\pi i \cdot 13/50}, \quad w(E/F, \chi_{\mathfrak{p}_5}^3) = e^{2\pi i \cdot 37/50}, \quad w(E/F, \chi_{\mathfrak{p}_5}^4) = e^{2\pi i \cdot 41/50}.$$
   *Because $\overline{\Lambda(E/F, \chi_{\mathfrak{p}_5}^k, s)} = \Lambda(E/F, \chi_{\mathfrak{p}_5}^{-k}, s)$ for $s \in \mathbb{R}$ while $\Lambda(E/F, \chi_{\mathfrak{p}_5}^k, s)$ is not real-valued on $\mathbb{R}$, differentiating $r$ times at $s = 1$ imposes only $\Lambda^{(r)}(1) = (-1)^r w\, \overline{\Lambda^{(r)}(1)}$, whose solution space $i^r e^{i\arg(w)/2}\mathbb{R} \subset \mathbb{C}$ is $1$-dimensional over $\mathbb{R}$ for **every** integer $r \ge 0$ (both $r = 0$ and $r = 1$). Consequently, $L(E/F, \chi_{\mathfrak{p}_5}^k, 1) = 0$ is **genuinely unforced** by root-number parity, while a simple zero ($r = 1$, $L(1) = 0$, $L'(1) \neq 0$) is equally compatible with the functional equation.*

2. **Anticyclotomic Dihedral Character $\chi_{\mathrm{anti},5}^k = \chi_{\mathfrak{p}_5}^k \chi_{\bar{\mathfrak{p}}_5}^{-k}$:** *Because $\tau \cdot \chi_{\mathrm{anti},5}^k = \overline{\chi_{\mathrm{anti},5}^k}$, every local Euler factor of $L(E/F, \chi_{\mathrm{anti},5}^k, s)$ over $\mathbb{Q}$ has real coefficients in $\mathbb{Z}[\frac{\sqrt{5}-1}{2}] \subset \mathbb{R}$, so $\overline{\Lambda(E/F, \chi_{\mathrm{anti},5}^k, s)} = \Lambda(E/F, \chi_{\mathrm{anti},5}^k, s)$ for $s \in \mathbb{R}$. Its local root numbers are:*
   - $w_\infty = +1$;
   - $w_{389} = \left(\frac{-19}{389}\right) \chi_{\mathrm{anti},5}^k(389\mathcal{O}_F) = (+1)(+1) = +1$;
   - $w_{19} = -\chi_{\mathrm{anti},5}^k(19\mathcal{O}_F) = -1$;
   - $w_5 = w_{\mathfrak{p}_5} \cdot w_{\bar{\mathfrak{p}}_5} = e^{2\pi i (2a_k + 10k)/25} \cdot e^{-2\pi i (2a_k + 10k)/25} = +1$.

   *Hence $w(E/F, \chi_{\mathrm{anti},5}^k) = (+1)(+1)(-1)(+1) = \mathbf{-1}$ for all $k \in \{1, 2, 3, 4\}$, and $\Lambda(E/F, \chi_{\mathrm{anti},5}^k, 1) = -\Lambda(E/F, \chi_{\mathrm{anti},5}^k, 1)$ **unconditionally forces** $L(E/F, \chi_{\mathrm{anti},5}^k, 1) = 0$ (and odd analytic rank).*

*(Cross-check: Theorem 1.2(1) reproduces the empirical root numbers across all $6/6$ Wave 4 test cases over $p \in \{5, 7, 13\}$, $D_F \in \{-3, -4, -11, -19\}$, and $N_E \in \{389, 433\}$ to $\le 4.75 \times 10^{-12}$; see `exp1_h5_root_numbers.json`.)*

---

## 2. Deliverable 2: High-Precision ($30+$ to $48$ Digit) Central $L$-Values and First Derivatives

### 2.1 180-Bit Fixed-Point Bessel-$K_1$/$K_0$ Architecture & Rigorous Analytic Truncation Bounds

In `exp1_h5_highprec_lval.py`, we evaluate $L(E/F, \chi^k, 1)$ and (when $L(1) = 0$) $L'(E/F, \chi^k, 1)$ using the exact functional-equation sums for arbitrary split parameter $t > 0$ (`[PROVED]` via Mellin inversion of $\Lambda(1 \pm u) t^u u^{-1}$ and $\Lambda(1 \pm u) t^u u^{-2}$):
$$L(1) = \sum_{n=1}^\infty \frac{a_n}{n}\, W\!\left(\frac{4\pi^2 n t}{\sqrt{N_L}}\right) + w \sum_{n=1}^\infty \frac{\overline{a_n}}{n}\, W\!\left(\frac{4\pi^2 n}{t\sqrt{N_L}}\right), \qquad W(x) = 2\sqrt{x}\,K_1(2\sqrt{x}),$$
$$L'(1) \;\;(\text{when } L(1)=0) = \sum_{n=1}^\infty \frac{a_n}{n}\, G_1\!\left(\frac{4\pi^2 n}{t\sqrt{N_L}}\right) - w \sum_{n=1}^\infty \frac{\overline{a_n}}{n}\, G_1\!\left(\frac{4\pi^2 n t}{\sqrt{N_L}}\right), \qquad G_1(x) = 2 K_0(2\sqrt{x}),$$
inserting the **exact proved theoretical root numbers $w$** from Theorem 1.2 (zero empirical root-number fitting):
1. **Exact integer $a_n$ sieving (`[PROVED]`):** All Dirichlet coefficients are computed as exact `int32` vectors in $\mathbb{Z}[\zeta_5]$ (for $\chi_{\mathfrak{p}_5}^k$) and $\mathbb{Z}[\frac{\sqrt{5}-1}{2}]$ (for $\chi_{\mathrm{anti},5}^k$), eliminating all floating-point error in Euler factors and multiplicative sieving.
2. **180-bit ($54.19$-digit) summation (`[VERIFIED NUMERICALLY]`):** Terms $n \le 25{,}000$ are summed via compiled $72$-digit PARI/GP `besselk` and $240$-bit exact integer dot products; terms $25{,}001 \le n \le B$ ($u_n \ge 0.88 > 0.75$) are summed in $32$-thread Numba using $7$-limb base-$2^{30}$ signed fixed-point arithmetic ($180$ fractional bits), two-step $180$-bit Newton–Raphson for $\sqrt{n}$ and $1/n$, and a $75$-digit PARI/GP degree-$20$ Taylor table of $u K_1(u)$ and $2 K_0(u)$ on $[0.75, 118.0]$ with step $h = 0.01$. Self-testing against $75$-digit PARI/GP across $60$ geometric grid points in $[25{,}001, 2.5 \times 10^8]$ yields maximum absolute error $4.43 \times 10^{-55}$ on $u K_1(u)/n$ and $1.21 \times 10^{-54}$ on $2 K_0(u)/n$.
3. **Calibration (`[VERIFIED NUMERICALLY]`):** On `389a1` / $\mathbb{Q}(i)$ / $p = 5$ ($\sqrt{N_L} = 38{,}900$, $B = 4{,}500{,}000$, $w = e^{2\pi i \cdot 39/50}$), $3$-point $t$-invariance across $t \in \{0.90, 1.00, 1.12\}$ holds to $2.75 \times 10^{-49}$, and PARI $55$-digit `lindep` recognizes $A_{\chi_{\mathfrak{p}}} = 8 - 4\zeta_5 + 4\zeta_5^2 + 2\zeta_5^3 \in \mathbb{Z}[\zeta_5]$ (`den = 1`) with residual $9.76 \times 10^{-45}$.
4. **Proved Worst-Case Analytic Truncation Bound (`[PROVED]`):** By Hasse's bound $|a_p(E)| \le 2\sqrt{p}$, $|a_n(E/F, \chi)| \le d_4(n)\sqrt{n}$, where universally $\sup_{n \ge 1} d_4(n)/\sqrt{n} = \prod_{p \le 13} \max_{e \ge 0} \binom{e+3}{3} p^{-e/2} = (120/\sqrt{128})(35/9)(2)(4/\sqrt{7})(4/\sqrt{11})(4/\sqrt{13}) = 166.876325\dots < 167$ (with odd-prime product $\prod_{3 \le p \le 13} = \frac{4480}{9\sqrt{1001}} = 15.7332508\dots < 15.733251$). Moreover, on both evaluated fields $F \in \{\mathbb{Q}(i), \mathbb{Q}(\sqrt{-19})\}$, $\ell = 2$ is either ramified ($\mathbb{Q}(i)$: $|a_{2^e}|/2^e \le (e+1)/2^{e/2} \le 3/2$) or inert ($\mathbb{Q}(\sqrt{-19})$: $a_{2^e} = 0$ for odd $e$, $|a_{2^{2m}}|/2^{2m} \le (m+1)/2^m \le 1$), proving unconditionally that $|a_n|/n \le \frac{3}{2} \cdot \frac{4480}{9\sqrt{1001}} = 23.599876\dots < 23.60 < 106$ on $\mathbb{Q}(i)$ and $|a_n|/n \le \frac{4480}{9\sqrt{1001}} < 15.74 < 106$ on $\mathbb{Q}(\sqrt{-19})$ for every $n \ge 1$. Using the conservative valid constant $C_0 = 106$ together with Watson's Hankel bounds $K_0(u) < \sqrt{\pi/(2u)}\,e^{-u}$ and $K_1(u) < \sqrt{\pi/(2u)}\,e^{-u}(1 + \frac{3}{8u})$ (`[CITED]`), integral comparison yields unconditional upper bounds on the $n > B$ tails in terms of $\Gamma(\frac{5}{2}, u_B)$ and $\Gamma(\frac{3}{2}, u_B)$.

### 2.2 Numerical Results (`exp1_h5_highprec_lval.json`)

#### Part A: Single-Prime Character $\chi_{\mathfrak{p}_5}^k$ ($\sqrt{N_L} = 184{,}775$, $B = 15{,}000{,}000$) `[VERIFIED NUMERICALLY]`
- Rigorous worst-case analytic truncation bounds on $L(1)$: **$5.12 \times 10^{-41}$** (at $t = 1.00$, $u_B = 113.2228$), **$8.79 \times 10^{-39}$** (at $t = 0.90$, $u_{B,+} = 107.4126, u_{B,-} = 119.3473$), and **$1.35 \times 10^{-38}$** (at $t = 1.12$, $u_{B,+} = 119.8237, u_{B,-} = 106.9855$).
- Rigorous worst-case analytic truncation bounds on $L'(1)$: **$8.94 \times 10^{-43}$** (at $t = 1.00$, $u_B = 113.2228$) and **$9.33 \times 10^{-41}$** (at $t = 1.10$, $u_{B,+} = 107.9537, u_{B,-} = 118.7491$).

| $k$ | Exact $w(\chi_{\mathfrak{p}_5}^k)$ | $|L(1; t=0.90)|$ | $|L(1; t=1.00)|$ | $|L(1; t=1.12)|$ | $L'(E/F, \chi_{\mathfrak{p}_5}^k, 1)$ ($40$ significant digits) | $|L'(1.10) - L'(1.00)|$ |
|---:|---|---:|---:|---:|---|---:|
| $1$ | $e^{2\pi i \cdot 9/50}$ | $9.921 \times 10^{-48}$ | **$6.738 \times 10^{-49}$** | $1.661 \times 10^{-47}$ | $+1.655357951062937121170425684895626076997 - 2.608426748869514221419208855602583954918\,i$ | $2.56 \times 10^{-48}$ |
| $2$ | $e^{2\pi i \cdot 13/50}$ | $3.850 \times 10^{-47}$ | **$9.718 \times 10^{-49}$** | $5.591 \times 10^{-47}$ | $+31.90126746540082966552581048117420379937 - 29.95728416481334612459574610767776715634\,i$ | $3.97 \times 10^{-48}$ |
| $3$ | $e^{2\pi i \cdot 37/50}$ | $3.850 \times 10^{-47}$ | **$9.718 \times 10^{-49}$** | $5.591 \times 10^{-47}$ | $+31.90126746540082966552581048117420379937 + 29.95728416481334612459574610767776715634\,i$ | $3.97 \times 10^{-48}$ |
| $4$ | $e^{2\pi i \cdot 41/50}$ | $9.921 \times 10^{-48}$ | **$6.738 \times 10^{-49}$** | $1.661 \times 10^{-47}$ | $+1.655357951062937121170425684895626076997 + 2.608426748869514221419208855602583954918\,i$ | $2.56 \times 10^{-48}$ |

*(Note: At $t = 1.00$, the individual half-sums are $O(1)$: $S_+(1.00; k=1) = +0.2174643874875446488680488114703420147944 - 0.3426690432028919849196469804492696325636\,i$, cancelling $w\,\overline{S_+(1.00; k=1)}$ across $48$ decimal digits. Furthermore, $\arg L'(1; k=1)/(2\pi) = -0.16 = -\frac{16}{100} = \frac{1}{4} + \frac{9}{100} - \frac{1}{2}$, matching the functional-equation line $i e^{i\arg(w)/2}\mathbb{R}$ of Theorem 1.2(1) to $48$ digits.)*

#### Part B: Anticyclotomic Dihedral Character $\chi_{\mathrm{anti},5}^k$ ($\sqrt{N_L} = 4{,}619{,}375$, $B = 250{,}000{,}000$) `[VERIFIED NUMERICALLY]`
- Rigorous worst-case analytic truncation bounds: **$2.16 \times 10^{-30}$** (at $t = 0.97$, $u_{B,+} = 91.0488, u_{B,-} = 93.8647$), **$1.00 \times 10^{-30}$** (at $t = 1.00$, $u_B = 92.446$), and **$2.08 \times 10^{-30}$** (at $t = 1.03$, $u_{B,+} = 93.8225, u_{B,-} = 91.0898$) on $L(1)$; **$2.13 \times 10^{-32}$** (at $t = 1.00$, $u_B = 92.446$) and **$4.50 \times 10^{-32}$** (at $t = 1.03$) on $L'(1)$.

| $k$ | Exact $w$ | $|S_+(0.97) - S_-(0.97)|$ | $|S_+(1.03) - S_-(1.03)|$ | $L'(E/F, \chi_{\mathrm{anti},5}^k, 1)$ ($38$ significant digits) | $|L'(1.03) - L'(1.00)|$ |
|---:|---:|---:|---:|---|---:|
| $1, 4$ | $-1$ | **$3.608 \times 10^{-40}$** | **$3.444 \times 10^{-40}$** | $+60.358191682902555922055773150697580394$ | $4.45 \times 10^{-42}$ |
| $2, 3$ | $-1$ | **$2.537 \times 10^{-40}$** | **$2.422 \times 10^{-40}$** | $+8.7404008939838301404409378725665951226$ | $3.13 \times 10^{-42}$ |

*(Across $t \in \{0.97, 1.00, 1.03\}$, $S_+(t; k=1)$ takes values $3.826975634314343618\dots$ ($t = 0.97$), $3.827013865218255969\dots$ ($t = 1.00$), and $3.826977861048953763\dots$ ($t = 1.03$), yet $S_+(t) - S_-(t)$ vanishes to $40$ digits at $t = 0.97$ and $t = 1.03$, numerically confirming $w = -1$ and $L(1) = 0$.)*

---

## 3. Deliverable 3: Explicit Class-Field Defining Polynomials, Subfields, and Frobenius Audits

Using PARI/GP 2.19.1 class field theory (`bnfinit`, `bnrinit`, `bnrclassfield`, `rnfequation`, `polredabs`; see `exp1_h5_classfields_and_heegner.py` and `exp1_h5_classfields_and_heegner.json`), we obtain the following exact defining polynomials over $F = \mathbb{Q}[y]/(y^2 - y + 5)$ ($y = \omega$) and over $\mathbb{Q}$ `[PROVED]`:

1. **Single-Prime Ray-Class Field $H_{\mathfrak{p}_5^2} / F$ (Conductor $\mathfrak{p}_5^2 = (y^2)$) `[PROVED]`:**
   - **Relative degree-$5$ polynomial over $F$:**
     $$f_{H_{\mathfrak{p}_5^2}/F}(x) = x^5 - 10x^3 + (600y + 505)x^2 + (-53400y + 64510)x + (811920y - 2841199).$$
   - **Canonical `polredabs` degree-$10$ polynomial over $\mathbb{Q}$:**
     $$f_{H_{\mathfrak{p}_5^2}/\mathbb{Q}}(x) = x^{10} - x^9 + 5x^8 - 11x^7 + 19x^6 - 36x^5 + 52x^4 - 60x^3 + 77x^2 - 68x + 23.$$
   - **Invariants & Ramification:** Signature $(0, 5)$, $\mathrm{disc}(H_{\mathfrak{p}_5^2}/\mathbb{Q}) = -5^8 \cdot 19^5$. Above $5$, $(5)\mathcal{O}_{H_{\mathfrak{p}_5^2}} = \mathfrak{P}_5^5 \cdot \widetilde{\mathfrak{P}}_5$ where $\mathfrak{p}_5$ is totally ramified ($e = 5, f = 1$) and $\bar{\mathfrak{p}}_5$ is unramified and inert ($e = 1, f = 5$, matching $\chi_{\mathfrak{p}_5}(\bar{\mathfrak{p}}_5) = \zeta_5 \neq 1$). Above $19$, $(19)\mathcal{O}_{H_{\mathfrak{p}_5^2}} = \mathfrak{P}_{19}^2$ ($e = 2, f = 5$, matching $\chi_{\mathfrak{p}_5}((\sqrt{-19})) = \zeta_5^2 \neq 1$).
   - **Proof of Non-Existence of Any Degree-5 Subfield over $\mathbb{Q}$ (`[PROVED]`):** Suppose $H_{\mathfrak{p}_5^2}$ contained a subfield $L_5 / \mathbb{Q}$ of degree $5$. Since $[F:\mathbb{Q}] = 2$ and $\gcd(2, 5) = 1$, $H_{\mathfrak{p}_5^2} = L_5 \cdot F$. Because $5 = \mathfrak{p}_5 \bar{\mathfrak{p}}_5$ splits completely in $F/\mathbb{Q}$, $F_{\mathfrak{p}_5} \cong \mathbb{Q}_5 \cong F_{\bar{\mathfrak{p}}_5}$, so $H_{\mathfrak{p}_5^2} \otimes_F F_{\mathfrak{p}_5} \cong L_5 \otimes_{\mathbb{Q}} \mathbb{Q}_5 \cong H_{\mathfrak{p}_5^2} \otimes_F F_{\bar{\mathfrak{p}}_5}$. This forces $\mathfrak{p}_5$ and $\bar{\mathfrak{p}}_5$ to have identical ramification indices in $H_{\mathfrak{p}_5^2}/F$, contradicting $e(\mathfrak{p}_5) = 5 \neq 1 = e(\bar{\mathfrak{p}}_5)$. Confirmed by `nfsubfields(H_{p_5^2}, 5) = []`.
   - **Frobenius Splitting Audit:** Verified across **all $93/93$ rational primes $\ell \le 500$** ($\ell \notin \{5, 19\}$) that the inertia degrees of $\ell\mathcal{O}_{H_{\mathfrak{p}_5^2}}$ match $\ker(\chi_{\mathfrak{p}_5})$ identically.

2. **Anticyclotomic Dihedral Ring-Class Extension $H_5^+ / F$ (Conductor $25\mathcal{O}_F$) and Subfield $K_5 / \mathbb{Q}$ `[PROVED]`:**
   - **Relative degree-$5$ polynomial over $F$:**
     $$f_{H_5^+/F}(x) = x^5 - 10x^3 + 380x^2 + 122385x + 3009676.$$
   - **Canonical `polredabs` degree-$10$ polynomial over $\mathbb{Q}$:**
     $$f_{H_5^+/\mathbb{Q}}(x) = x^{10} - 30x^8 + 295x^6 + 850x^4 + 465x^2 + 76,$$
     with signature $(0, 5)$, $\mathrm{disc}(H_5^+/\mathbb{Q}) = -5^{16} \cdot 19^5$, and $|\mathrm{Aut}(H_5^+/\mathbb{Q})| = 10$ ($\mathrm{Gal}(H_5^+/\mathbb{Q}) \cong D_5$).
   - **Canonical `polredabs` degree-$5$ dihedral subfield $K_5 = (H_5^+)^{\tau = +1}$:**
     $$f_{K_5/\mathbb{Q}}(t) = t^5 + 35t^3 - 40t^2 + 160t - 232,$$
     with signature $(1, 2)$, $\mathrm{disc}(K_5/\mathbb{Q}) = 5^8 \cdot 19^2$, Galois closure $D_5$, and ideal class group $\mathrm{Cl}(K_5) \cong C_5$ certified unconditionally (`bnfcertify(K_5) = 1`). Above $5$, $(5)\mathcal{O}_{K_5} = \mathfrak{q}_5^5$ ($e = 5, f = 1$); above $19$, $(19)\mathcal{O}_{K_5} = \mathfrak{q}_{19,1} \mathfrak{q}_{19,2}^2 \mathfrak{q}_{19,3}^2$ ($e, f = [1,1], [2,1], [2,1]$).
   - **Frobenius Splitting Audit:** Verified across **all $93/93$ rational primes $\ell \le 500$** ($\ell \notin \{5, 19\}$): primes with $\left(\frac{-19}{\ell}\right) = -1$ split as $[1, 2, 2]$ in $K_5$ and $[2, 2, 2, 2, 2]$ in $H_5^+$; primes with $\left(\frac{-19}{\ell}\right) = +1$ ($\ell = \mathfrak{l}\bar{\mathfrak{l}}$) split as $[1,1,1,1,1]$ in $K_5$ (and $[1^{10}]$ in $H_5^+$) when $\chi_{\mathrm{anti},5}(\mathfrak{l}) = 1$, and remain inert $[5]$ in $K_5$ (and $[5, 5]$ in $H_5^+$) when $\chi_{\mathrm{anti},5}(\mathfrak{l}) \neq 1$.

---

## 4. Deliverable 4: Exact 2-Selmer Bounds and Unconditional Algebraic Proof of $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$

### 4.1 Correction on $E[2](\mathbb{Q})$ and Exact Schaefer–Stoll 2-Selmer Descent over $K_5$

**Lemma 4.1 (Triviality of $2$-Torsion on `389a1`) `[PROVED]`.** *On $E = \mathrm{389a1}$ ($y^2 + y = x^3 + x^2 - 2x$, $\Delta_E = 389$), good-prime reduction $\gcd(\#E(\mathbb{F}_3), \#E(\mathbb{F}_7)) = \gcd(6, 13) = 1$ proves unconditionally $E(\mathbb{Q})_{\mathrm{tors}} = \{\mathcal{O}\}$. Completing the square via $u = 4x$, $v = 8y + 4$ gives the monic cubic model*
$$E_{\mathrm{monic}}:\quad v^2 = f(u) := u^3 + 4u^2 - 32u + 16, \qquad \mathrm{disc}(f) = 2^8 \cdot 389,$$
*and for the quadratic twist $E^{(-19)}$ ($\tilde{u} = -19u = -76x$, $\tilde{v} = 1444 w$ where $(-19)w^2 = 4x^3 + 4x^2 - 8x + 1$),*
$$E^{(-19)}_{\mathrm{monic}}:\quad \tilde{v}^2 = \tilde{f}(\tilde{u}) := \tilde{u}^3 - 76\tilde{u}^2 - 11552\tilde{u} - 109744, \qquad \mathrm{disc}(\tilde{f}) = 2^8 \cdot 19^6 \cdot 389.$$
*The cubic $f(u)$ is irreducible over $\mathbb{Q}$, $F$, $K_5$, $H_5^+$, and $H_{\mathfrak{p}_5^2}$; in fact `elltors` certifies $E(K_5)_{\mathrm{tors}} = E(H_5^+)_{\mathrm{tors}} = E(H_{\mathfrak{p}_5^2})_{\mathrm{tors}} = \{\mathcal{O}\}$.*

Because $E[2](K_5) = \{\mathcal{O}\}$, no rational $2$-isogeny exists; instead, full $2$-descent over $K \in \{\mathbb{Q}, K_5\}$ proceeds via the cubic $2$-division field $L = K[u]/(f(u))$ of degree $3[K:\mathbb{Q}]$ (Schaefer 1996, Theorem 2.1 & Prop. 2.6 `[CITED]`). Over $K = K_5$, `polredbest(rnfequation(K_5, f))` defines a degree-$15$ field $L_{15}$ of signature $(3, 6)$, discriminant $2^{10} \cdot 5^{24} \cdot 19^6 \cdot 389^5$, and **odd** class number $h(L_{15}) = 5$ (`L15.cyc = [5]`, computed via `bnfinit` in $1.06\text{ s}$).

Since $h(L)$ is odd ($h(L_3) = 1$ for $K = \mathbb{Q}$, $h(L_{15}) = 5$ for $K = K_5$), $L(S_L, 2) \subset L^\times / (L^\times)^2$ is spanned explicitly by $-1$, the fundamental units of $\mathcal{O}_L^\times$, and principal generators $\pi_{\mathfrak{P}}$ of $\mathfrak{P}^{h(L)}$ for $\mathfrak{P} \in S_L$. In `exp1_h5_classfield_selmer.gp`, we:
1. Compute $H_K = \ker\bigl(N_{L/K}: L(S_L, 2) \to K(S_K, 2)\bigr)$ using exact polynomial-resultant relative norms and certify algebraically via `nffactor(K, x^2 - N_{L/K}(\alpha_j))` that every basis element of $H_K$ has an exact square norm in $K^\times$;
2. At the unique real place of $K_5$ (above which $L_{15}$ has $3$ real roots $\theta_1 < \theta_2 < \theta_3$), enforce $\operatorname{sgn}_{\theta_1}(\alpha) = +1$;
3. At every finite bad prime $\mathfrak{p} \in S_K$ ($\mathfrak{p} \mid 2 \cdot 389$ for $E$; $\mathfrak{p} \mid 2 \cdot 19 \cdot 389$ for $E^{(-19)}$), isolate the primes $\mathfrak{P} \mid \mathfrak{p}$ via `idealappr(K, \mathfrak{p})` (verifying $\sum_{\mathfrak{P}\mid\mathfrak{p}} [L_{\mathfrak{P}} : K_{\mathfrak{p}}] = 3$), compute exact local Hilbert square-class maps via `idealstar(L, \mathfrak{P}^{m_{\mathfrak{P}}}, 1)` ($m_{\mathfrak{P}} = 2e(\mathfrak{P}/2) + 1$ for $\mathfrak{P} \mid 2$, $m_{\mathfrak{P}} = 1$ for odd $\mathfrak{P}$), and sample local points $(u, v) \in E(K_{\mathfrak{p}})$ until their $\mathbb{F}_2$-span reaches the **exact theoretical dimension** $\dim_{\mathbb{F}_2}(E(K_{\mathfrak{p}})/2E(K_{\mathfrak{p}})) = \dim_{\mathbb{F}_2} E[2](K_{\mathfrak{p}}) + \mathbf{1}_{\mathfrak{p}\mid 2}[K_{\mathfrak{p}}:\mathbb{Q}_2]$ at every single bad prime.

Executing `exp1_h5_classfield_selmer.gp` (`27\text{ s}` total wall-time) yields:

| Curve / Field | $[K:\mathbb{Q}]$ | $[L:\mathbb{Q}]$ | $h(L)$ | `#S_K` / `#S_L` | $\dim_{\mathbb{F}_2} L(S_L, 2)$ | $\dim_{\mathbb{F}_2} H_K$ | $\dim_{\mathbb{F}_2} \mathrm{Sel}^{(2)}$ | Certification Status |
|---|---:|---:|---:|---|---:|---:|---:|---|
| $E / \mathbb{Q}$ | $1$ | $3$ | $1$ | $2$ / $3$ | $6$ | $3$ | **$2$** | `[PROVED]` (`bnfcertify = 1` on $K, L$) |
| $E^{(-19)} / \mathbb{Q}$ | $1$ | $3$ | $1$ | $3$ / $4$ | $7$ | $3$ | **$1$** | `[PROVED]` (`bnfcertify = 1` on $K, L$) |
| $E / K_5$ | $5$ | $15$ | $5$ | $8$ / $13$ | $22$ | $11$ | **$4$** | `[PROVED]` conditional on GRH for `bnfinit(L_15)` (`certK = 1`) |
| $E^{(-19)} / K_5$ | $5$ | $15$ | $5$ | $11$ / $16$ | $25$ | $11$ | **$3$** | `[PROVED]` conditional on GRH for `bnfinit(L_15)` (`certK = 1`) |

Since $H_5^+ = K_5(\sqrt{-19})$ is quadratic over $K_5$, $E(H_5^+) \otimes_{\mathbb{Z}} \mathbb{Q} \cong \bigl(E(K_5) \otimes \mathbb{Q}\bigr) \oplus \bigl(E^{(-19)}(K_5) \otimes \mathbb{Q}\bigr)$ `[PROVED]`, giving the upper bound (conditional on GRH for `bnfinit(L_15)`):
$$\mathrm{rk}_{\mathrm{alg}}\!\bigl(E(H_5^+)\bigr) = \mathrm{rk}_{\mathrm{alg}}\!\bigl(E(K_5)\bigr) + \mathrm{rk}_{\mathrm{alg}}\!\bigl(E^{(-19)}(K_5)\bigr) \le 4 + 3 = \mathbf{7}.$$

### 4.2 Explicit Algebraic Heegner Point $P_1 \in E(H_5^+) \setminus E(F)$ and Unconditional Proof of $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$

Because $\left(\frac{-19}{389}\right) = +1$ and $\gcd(25, 389) = 1$, the order $\mathcal{O}_{F,25}$ of discriminant $D_{25} = -19 \cdot 25^2 = -11{,}875$ satisfies the Heegner hypothesis of level $N = 389$ ($\beta = 133$ solves $\beta^2 \equiv -11{,}875 \pmod{4 \cdot 389}$; Gross 1984 `[CITED]`). Evaluating the modular parametrization $\sum_{n=1}^{85000} \frac{a_n(E)}{n} e^{2\pi i n \tau_k}$ at $265$-digit precision across the $20$ CM points of $\mathrm{Pic}(\mathcal{O}_{F,25}) = \langle \mathrm{Qfb}(7, 5, 425) \rangle \cong C_{20}$ and summing over the order-$4$ subgroup $5\,C_{20} \cong C_4$ (`exp1_h5_classfields_and_heegner.py`) yields $5$ conjugate points on $E(H_5^+)$ (rational recognition residual $6.90 \times 10^{-265}$).

The $\tau$-anti-invariant representative $P_1 = \bigl(x(P_1), y(P_1)\bigr) \in E(H_5^+)$ takes the form
$$x(P_1) \in K_5, \qquad y(P_1) = \frac{-1 + \sqrt{-19}\,w(P_1)}{2}, \qquad w(P_1) \in K_5,$$
where, in $K_5 = \mathbb{Q}[t]/(t^5 + 35t^3 - 40t^2 + 160t - 232)$, $x(P_1)$ and $w(P_1)$ are given explicitly by the exact rational polynomials:
```gp
pK5 = t^5 + 35*t^3 - 40*t^2 + 160*t - 232;
x_P1 = Mod(
  -4265448509050420354503331543459537589436858624905586545991587/472021000994656642787079964846895083145361484414659654976339968*t^4
  - 54669741006640175995448645179602417387224769040945405701494609/1180052502486641606967699912117237707863403711036649137440849920*t^3
  - 762916621314068293522376024256176841033305331896757488942279977/2360105004973283213935399824234475415726807422073298274881699840*t^2
  - 1110797465091273077094213425721833036322207253715894228388404651/1180052502486641606967699912117237707863403711036649137440849920*t
  - 418591070545497818976367954825907869934612377361100428746118927/196675417081106934494616652019539617977233951839441522906808320,
  pK5);
w_P1 = Mod(
  10792956096885831663997856025708555903022709093910772901909150372431620032664652820592531073/867065713572155346462146617633795956434201595663704541036761863515960623398626008662907289600*t^4
  - 4578649639157920006736192723183509375034693452496361253036401704232423117660124280976741377/433532856786077673231073308816897978217100797831852270518380931757980311699313004331453644800*t^3
  + 405314933354865876828526500052662314312808314234619095656662888194873837960499020537535617447/867065713572155346462146617633795956434201595663704541036761863515960623398626008662907289600*t^2
  - 218647595633376658471469200009164068856917587314589899356219287227266843410990461293634599483/433532856786077673231073308816897978217100797831852270518380931757980311699313004331453644800*t
  + 623438156162353744804493907629737051124375525445430229598483110122576578865186558799136320227/216766428393038836615536654408448989108550398915926135259190465878990155849656502165726822400,
  pK5);
print((-19) * w_P1^2 == 4*x_P1^3 + 4*x_P1^2 - 8*x_P1 + 1); /* prints 1 */
```

**Theorem 4.2 (Unconditional Algebraic Rank Lower Bound and GRH-Certified Equality on $H_5^+$) `[PROVED]`.**
1. *Unconditionally (without GRH, BSD, or floating-point approximations), $\mathrm{rk}_{\mathrm{alg}}\bigl(E(H_5^+)\bigr) \ge 7$, $\mathrm{rk}_{\mathrm{alg}}\bigl(E(K_5)\bigr) \ge 4$, and $\mathrm{rk}_{\mathrm{alg}}\bigl(E^{(-19)}(K_5)\bigr) \ge 3$.*
2. *Conditional solely on GRH for `bnfinit` of the degree-$15$ field $L_{15} = K_5(E[2])$, $\mathrm{rk}_{\mathrm{alg}}\bigl(E(H_5^+)\bigr) = 7$, $\mathrm{rk}_{\mathrm{alg}}\bigl(E(K_5)\bigr) = 4$, $\mathrm{rk}_{\mathrm{alg}}\bigl(E^{(-19)}(K_5)\bigr) = 3$, and $\Sha(E/K_5)[2] = \Sha(E^{(-19)}/K_5)[2] = 0$.*

*Proof.*
1. Exact polynomial arithmetic in $K_5$ and $H_5^+$ certifies $(-19) w(P_1)^2 = 4 x(P_1)^3 + 4 x(P_1)^2 - 8 x(P_1) + 1$ and $y(P_1)^2 + y(P_1) = x(P_1)^3 + x(P_1)^2 - 2x(P_1)$, so $P_1 \in E(H_5^+)$ (and $(x(P_1), w(P_1))$ defines a point in $E^{(-19)}(K_5)$). Since `minpoly(x(P_1))` has degree $5$ over $\mathbb{Q}$ while $[F:\mathbb{Q}] = 2$, $P_1 \notin E(F)$. Moreover, `elltors` certifies $E(H_5^+)_{\mathrm{tors}} = \{\mathcal{O}\}$, so $P_1$ has infinite order, and exact elliptic-curve addition over $H_5^+$ confirms $\sum_{j=0}^4 g^j(P_1) = \mathcal{O}$ for a generator $g \in G = \mathrm{Gal}(H_5^+/F) \cong C_5$. Over $\mathbb{Q}$, `BASE_KUMMER_CERT` certifies unconditionally that $(-2, 0), (0, 0)$ are $\mathbb{F}_2$-linearly independent in $E(\mathbb{Q})/2E(\mathbb{Q})$ (via $L_3$-Kummer images $-8 - t, -t$) and that $P_{F,3} = (-\frac{21781}{1900}, \frac{-1 + \sqrt{-19}\cdot(3045129/180500)}{2})$ is non-torsion on $E^{(-19)}(\mathbb{Q})$ (`elltors(Ed_min)[1] = 1`), giving $\dim_{\mathbb{Q}} V^G = \mathrm{rk}_{\mathrm{alg}}(E/F) \ge 2 + 1 = 3$. Meanwhile, $W_4 := \mathbb{Q}[G]\cdot(P_1 \otimes 1) \subset V^{\Phi_5(g)=0}$ has dimension $[\mathbb{Q}(\zeta_5):\mathbb{Q}] = 4$. Since $x(P_1), w(P_1) \in K_5$ and $\tau(\sqrt{-19}) = -\sqrt{-19}$, $\tau(P_1) = (x(P_1), -y(P_1) - 1) = -P_1$, and $\tau g^j \tau^{-1} = g^{-j}$ in $\mathrm{Gal}(H_5^+/\mathbb{Q}) \cong D_5$ (`DIHEDRAL_SPLIT_CERT`). Hence $W_4$ splits unconditionally into the $2$-dimensional $(\tau = +1)$-subspace $\operatorname{span}_{\mathbb{Q}}\{g(P_1) - g^4(P_1), g^2(P_1) - g^3(P_1)\} \le E(K_5)\otimes\mathbb{Q}$ and the $2$-dimensional $(\tau = -1)$-subspace $\operatorname{span}_{\mathbb{Q}}\{P_1, g(P_1) + g^4(P_1)\} \le E^{(-19)}(K_5)\otimes\mathbb{Q}$, proving unconditionally $\mathrm{rk}_{\mathrm{alg}}(E(K_5)) \ge 4$, $\mathrm{rk}_{\mathrm{alg}}(E^{(-19)}(K_5)) \ge 3$, and $\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$ (strictly for the parity-forced anticyclotomic field $H_5^+$, providing zero algebraic evidence for $H_{\mathfrak{p}_5^2}$).
2. Combine the unconditional lower bounds of (1) with the GRH-certified $2$-Selmer upper bounds $\dim_{\mathbb{F}_2}\mathrm{Sel}^{(2)}(E/K_5) = 4$ and $\dim_{\mathbb{F}_2}\mathrm{Sel}^{(2)}(E^{(-19)}/K_5) = 3$ from §4.1. $\square$

### 4.3 265-Digit Canonical Height Matrix, 38-Digit Gross–Zagier–Zhang Cross-Check, and $H_{\mathfrak{p}_5^2}$ Search Note

1. **Canonical Height Independence (`[VERIFIED NUMERICALLY]`):** Evaluating PARI's `ellheightmatrix` over $H_5^+$ on the $7$ explicit algebraic points $\bigl\{(-2,0),\; (0,0),\; P_{F,3},\; P_1,\; g(P_1),\; g^2(P_1),\; g^3(P_1)\bigr\}$ gives
   $$\hat{h}_{H_5^+}(P_1) = 306.711772892291011164283317234926\dots,$$
   $$\det M_{4\times 4}\bigl(P_1, g(P_1), g^2(P_1), g^3(P_1)\bigr) = 8.440538492332930492355789629249 \times 10^8 > 0,$$
   $$\det M_{7\times 7} = 1.290924709530363563427948996104 \times 10^{12} > 0.$$
2. **38-Digit Gross–Zagier–Zhang Identity (`[VERIFIED NUMERICALLY]` + `[CITED]`):** Diagonalizing the $5 \times 5$ circulant height pairing matrix $\bigl(\langle g^i(P_1), g^j(P_1)\rangle_{H_5^+}\bigr)$ onto the $\chi_{\mathrm{anti},5}^{\pm 1}$ and $\chi_{\mathrm{anti},5}^{\pm 2}$ eigenspaces yields
   $$\hat{h}_{H_5^+, \chi_{\mathrm{anti},5}^{\pm 1}}(P_1) = 669.78817112073376013464523720630317671\dots,$$
   $$\hat{h}_{H_5^+, \chi_{\mathrm{anti},5}^{\pm 2}}(P_1) = 96.991261109993767776063055881011937898\dots.$$
   Comparing against our $38$-digit $L'(E/F, \chi_{\mathrm{anti},5}^k, 1)$ values from §2.2 (with period lattice covolume $\mathrm{Vol}(\mathbb{C}/\Lambda_E) = \Omega_1 |\operatorname{Im}\Omega_2| = 4.91004599111539017626833264124320683547\dots$ and modular degree $\deg\Phi_E = 40$) confirms the generalized Gross–Zagier formula (Zhang 2001; Yuan–Zhang–Zhang, *The Gross–Zagier Formula on Shimura Curves*, Ann. of Math. Stud. **184**, Princeton Univ. Press, 2013, Thm. 1.2 `[CITED]`) across all **$38$ decimal digits**:
   $$\frac{\hat{h}_{H_5^+, \chi_{\mathrm{anti},5}^1}(P_1)}{\hat{h}_{H_5^+, \chi_{\mathrm{anti},5}^2}(P_1)} = 6.9056548338015191492750426502385339058 = \frac{L'(E/F, \chi_{\mathrm{anti},5}^1, 1)}{L'(E/F, \chi_{\mathrm{anti},5}^2, 1)},$$
   $$\frac{\hat{h}_{H_5^+, \chi_{\mathrm{anti},5}^k}(P_1)}{L'(E/F, \chi_{\mathrm{anti},5}^k, 1)} = \frac{25\sqrt{19}}{2\,\mathrm{Vol}(\mathbb{C}/\Lambda_E)} \quad (\text{residual } 3.13 \times 10^{-38} \text{ for } k \in \{1, 2, 3, 4\}).$$
3. **Status of Algebraic Points over the Non-Anticyclotomic Field $H_{\mathfrak{p}_5^2}$ (`[VERIFIED NUMERICALLY]` + `[CONJECTURE / LEAD]`):** Over $H_{\mathfrak{p}_5^2}$, `elltors` confirms $E(H_{\mathfrak{p}_5^2})_{\mathrm{tors}} = \{\mathcal{O}\}$ `[PROVED]`, and a direct coordinate box search (`SP_SMALL_BOX_HITS = 0`) finds no small-height points outside $E(F)$. Because $H_{\mathfrak{p}_5^2}/F$ is neither anticyclotomic nor dihedral over $\mathbb{Q}$, classical CM Heegner points on $X_0(389)$ do not land in $E(H_{\mathfrak{p}_5^2})$, and $|L'(E/F, \chi_{\mathfrak{p}_5}^{\pm 2}, 1)| = 43.762\dots$ indicates large canonical height comparable to $P_1 \in E(H_5^+)$ ($64$-digit denominator). Accordingly, $\mathrm{rk}_{\mathrm{an}}(E/H_{\mathfrak{p}_5^2}) = 7$ is `[VERIFIED NUMERICALLY]` to $>40$ guaranteed digits, while $\mathrm{rk}_{\mathrm{alg}}(E(H_{\mathfrak{p}_5^2})) = 7$ is strictly recorded as `[CONJECTURE / LEAD]` under BSD.

---

## 5. File Inventory, SHA-256 Digests, and Reproduction Commands

All Objective 1 artifacts reside in `C:\Users\BanyAI\Documents\BSD_Gemini\experiments\cubic_law_and_rank_jump\`:

| File | SHA-256 Digest | Role & Precision Type |
|---|---|---|
| `exp1_h5_root_numbers.py` | `a6dd4f325e2619fda9e9c4a44bfe3154c588b1a0621c0253158914fcbf4cce43` | Deliverable 1 exact character, Gauss-sum & root-number verifier (`0.03s`) |
| `exp1_h5_root_numbers.json` | `72daad22cd0899c82f812e5fb5ce0eed9ceacfba43f1b05d3769bda3217eeb71` | Exact class-group, Gauss-sum, and local/global root-number receipt |
| `exp1_h5_highprec_lval.py` | `df69d506fdc1423f60ae773feea6d9de4a064a5cdb25bb4ddfbf5e01f99888fb` | Deliverable 2 180-bit ($54$-digit) Bessel-$K_1$/$K_0$ $L(1)$ & $L'(1)$ engine (`81.9s`) |
| `exp1_h5_highprec_lval.json` | `482116007cd6a4f0025c072e464ec6934e9b30c1b0e56491b6c15993dfa559f3` | $40$–$48$ digit $L(1), L'(1)$ receipts + proved truncation bounds ($B=15\text{M}, 250\text{M}$) |
| `exp1_h5_classfield_selmer.gp` | `525b5e6535b1eb6618fb1cfdc311026b663ba57706f4014f4e797102f4dd9c5b` | Deliverable 4(a) PARI/GP Schaefer–Stoll $2$-Selmer computation over $\mathbb{Q}$ and $K_5$ (`27s`) |
| `exp1_h5_classfields_and_heegner.py` | `ab610411647433d73064645c5266b623ee7b08e829f16982a7c8d4b1f661c897` | Deliverables 3 & 4(b) class fields, $93/93$ Frobenius splits, exact Heegner point & $7\times 7$ heights (`4.4s`) |
| `exp1_h5_classfields_and_heegner.json` | `ae9baf8d9bec70fe2a5943506394ff0110f92c5172667292a39be26c95f81b7d` | Exact polynomials, `X_IN_K5`, `W_IN_K5`, torsion, trace-zero & height matrix receipt |
| `exp1_h5_results.json` | `8808ca529b87291e14d5d740093687610ccba52eea9b35e6ec9237240ba992ec` | Consolidated Objective 1 master receipt + $38$-digit Gross–Zagier–Zhang check |
| `exp1_h5_notes.md` | *(this document)* | Technical report for Objective 1 |

### Reproduction Commands
```powershell
& "C:\Program Files\Python313\python.exe" "C:\Users\BanyAI\Documents\BSD_Gemini\experiments\cubic_law_and_rank_jump\exp1_h5_root_numbers.py"
& "C:\Program Files\Python313\python.exe" -u "C:\Users\BanyAI\Documents\BSD_Gemini\experiments\cubic_law_and_rank_jump\exp1_h5_highprec_lval.py" --b-sp 15000000 --b-ac 250000000 --workers 16
Get-Content -Raw "C:\Users\BanyAI\Documents\BSD_Gemini\experiments\cubic_law_and_rank_jump\exp1_h5_classfield_selmer.gp" | & "C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe" -q -s 512M
& "C:\Program Files\Python313\python.exe" "C:\Users\BanyAI\Documents\BSD_Gemini\experiments\cubic_law_and_rank_jump\exp1_h5_classfields_and_heegner.py"
```

---

## References (`[CITED]`)
- **Published Peer-Reviewed Literature:**
  1. P. Deligne, *Les constantes des équations fonctionnelles des fonctions $L$*, Modular Functions of One Variable II (Antwerp 1972), Lecture Notes in Math. **349**, Springer (1973), 501–597.
  2. B. H. Gross, *Heegner points on $X_0(N)$*, Modular Forms (Durham 1983), Ellis Horwood (1984), 87–105.
  3. B. H. Gross and D. B. Zagier, *Heegner points and derivatives of $L$-series*, Invent. Math. **84** (1986), 225–320.
  4. D. E. Rohrlich, *Elliptic curves and the Weil–Deligne group*, CRM Proc. Lecture Notes **4** (1994), 125–157.
  5. E. F. Schaefer, *Computing a Selmer group of a Jacobian using functions on the curve*, Math. Ann. **310** (1998), 447–471; see also *2-descent on the Jacobians of hyperelliptic curves*, J. Number Theory **51** (1995), 219–232, and *Class groups and Selmer groups*, J. Number Theory **56** (1996), 79–114.
  6. J. Tate, *Number theoretic background*, Automorphic Forms, Representations and $L$-Functions (Corvallis 1977), Proc. Sympos. Pure Math. **33**, Part 2, AMS (1979), 3–26.
  7. G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge Univ. Press (1944).
  8. S.-W. Zhang, *Gross–Zagier formula for $\mathrm{GL}_2$*, Asian J. Math. **5** (2001), 183–290; *Heights of Heegner points on Shimura curves*, Ann. of Math. (2) **153** (2001), 27–147.
- **Preprint (Contextual Reference Only — Not Relied Upon in Any Proof):**
  9. G. Calonge Fabregat, `arXiv:2611.09192` (preprint motivating Wave 4's non-CM $p$-adic cubic form).
