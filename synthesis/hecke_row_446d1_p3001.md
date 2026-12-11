# Generalized Squarefree-Level Hecke-Row $c_2 \pmod{p^2}$ Engine & Certificate $\Sha(446\mathrm{d}1/\mathbb{Q})[3001^\infty] = 0$

Date: 2026-12-11 · Agent: Gemini · Working directory: [`experiments/hecke_row_general/`](../experiments/hecke_row_general/)

## 1. Squarefree-Level $\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})$ Generalization

The prime-level Section 3.4/3.5 Hecke-row depth-2 engine (`verified_data/prime16231/`) has been generalized to arbitrary squarefree level $N = \prod_{\ell \mid N} \ell$ with $\psi(N) = \prod_{\ell \mid N}(\ell + 1)$ cosets:

- **Canonical coset representatives (`manin_export.py`):** For each divisor $g \mid N$ and $r \in \{0, \dots, N/g - 1\}$:
  - $g = 1$: $v_y = \begin{pmatrix} 0 & -1 \\ 1 & r \end{pmatrix}$; $g = N$: $v_y = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$;
  - $1 < g < N$: unique $d_y \in [0, N-1]$ with $d_y \equiv 1 \pmod g$, $d_y \equiv r \pmod{N/g}$, setting $k = (d_y - 1)/g$ and $v_y = \begin{pmatrix} 1 & k \\ g & 1+kg \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$.
- **$O(1)$ coset lookup (`hecke_general.c`):** Precomputed arrays `base_off[c_m]`, `inv_u[c_m]`, `mod_tab[c_m]` of length $N$ give $y = \mathrm{base\_off}[c_m] + (d_m \cdot \mathrm{inv\_u}[c_m]) \bmod \mathrm{mod\_tab}[c_m]$ with zero runtime GCDs, and $h = g v_y^{-1} \in \Gamma_0(N)$ preserves the exact Möbius/Cauchy weighted Hecke formula modulo $p$.
- **64-bit / `uint32` layout (`BSDROWS2`):** Row entries use `uint32` and all $p^2$/log accumulators use `int64`, supporting arbitrary primes up to $p > 10^6$ (including future targets `78467` and `91513`).
- **`446d1` Manin table (`tables/manin_table_446d1.json`):** $N = 446 = 2 \cdot 223$, $\psi(446) = 3 \cdot 224 = 672$, `common_denominator = 1`, integer symbol range $[-2, 2]$, even symmetry $s(\{\infty,-r\}) = s(\{\infty,r\})$, $c_\infty = 2$ ($\Omega_E = 2 \Omega_0$), $\mathrm{Tam} = 2$. Exhaustively verified all $\phi(446)\psi(446) = 149{,}184$ primitive pairs $(c_m, d_m) \in (\mathbb{Z}/446\mathbb{Z})^2$ satisfy $g v_y^{-1} \in \Gamma_0(446)$, plus 22/22 PARI `mseval` cusp spot-checks.

## 2. Small-Prime Audit on `446d1` ($p \in \{7, 11, 13\}$)

Receipt: [`audit_446d1_small_primes.json`](../experiments/hecke_row_general/results/audit/audit_446d1_small_primes.json). All five independent evaluations agree **100% modulo $p^2$**:

| $p$ | $a_p$ | Hecke Rows | GP Path Checks | Sec 3.4 Paired | Sec 3.5 Raw Mom. | Direct Depth-3 | PARI `mspadicseries` | $\mathrm{Tam}\cdot\epsilon\cdot R_\gamma \bmod p^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **7** | $-4$ | 672/672 | 50/50 | **7** ($v=1$) | **7** ($M_1=0$) | **7** | **7** | **7** |
| **11** | $-5$ | 672/672 | 50/50 | **16** ($v=0$) | **16** ($M_1=0$) | **16** | **16** | **16** |
| **13** | $-6$ | 672/672 | 50/50 | **7** ($v=0$) | **7** ($M_1=0$) | **7** | **7** | **7** |

## 3. Complete Certificate: $\Sha(446\mathrm{d}1/\mathbb{Q})[3001^\infty] = 0$

Receipt: [`certificate_446d1_p3001.json`](../experiments/hecke_row_general/results/446d1_p3001/certificate_446d1_p3001.json).

1. **Hecke-row table & Cauchy convolutions (`4.312 s`):** Built $672 \times 3001 = 2{,}016{,}672$ entries (`rows_446d1_3001.bin`, 16,141,464 bytes, SHA-256 `9bdc3754d7c844ed1ad432ba12efcc504188fbd2760e0f7192660432601cd19b`); verified exact integer Hecke relation $\sum_u B_u(y) + B_\infty(y) = 38 \cdot s(v_y\{\infty, 0\})$ on all **672/672** rows, Cauchy sums on 1,344 spots, and **50/50** individual paths against PARI `mseval`.
2. **Section 3.4 paired depth-2 integration (`0.420 s` kernel, `0.608 s` total):** Integrated $4{,}501{,}500$ paired unit discs (13/13 weighted packets validated against direct child sums; 130+ Fermat-quotient log checks):
   $$c_{2,\mathrm{full}} \equiv 796 \cdot 3001 = 2{,}388{,}796 \pmod{3001^2}, \qquad v_{3001}(c_{2,\mathrm{full}}) = 1.$$
3. **Section 3.5 independent full-range raw-moment integration (`0.919 s` kernel, `0.932 s` total):** Integrated all $9{,}003{,}000$ unit discs via independent `BaseLog(a) + LogStep(k/a)` decomposition: linear moment $M_1 \equiv 0 \pmod{3001^2}$, quadratic moment $M_2 \equiv 549{,}183 \pmod{3001^2}$, yielding $c_{2,\mathrm{conn}} \equiv 4{,}777{,}592 \pmod{3001^2}$ and **$c_{2,\mathrm{full}} \equiv 2{,}388{,}796 \pmod{3001^2}$** — exact match.
4. **Proposition 2.1 / Lemma 2.2 verification:**
   - **Surjectivity of $\bar{\rho}_{E, 3001}$:** Multiplicative reduction at $\ell = 223$ ($\operatorname{ord}_{223}(\Delta) = 1 \not\equiv 0 \pmod{3001}$, also $\ell = 2$ with $\operatorname{ord}_2(\Delta) = 2$) supplies a transvection in inertia; good prime $\ell' = 11$ ($a_{11} = -5$, $a_{11}^2 - 44 = -19$, $\left(\frac{-19}{3001}\right) = -1$) rules out Borel subgroups. By Serre Prop. 15 / Dickson, $\bar{\rho}_{E,3001}$ is surjective.
   - **Regulator & $p$-adic BSD:** PARI `ellpadicregulator` gives $v_{3001}(R_\gamma) = 1$ with $R_\gamma \equiv 4{,}964{,}737{,}361 \pmod{3001^3}$ ($R_\gamma/3001 \equiv 1{,}654{,}361 \pmod{3001^2}$), $\alpha \equiv 8{,}768{,}960 \pmod{3001^2}$, $(1 - \alpha^{-1})^2 \equiv 3{,}412{,}219 \pmod{3001^2}$, and with $c_2^{\mathrm{Tam}} = 2$:
     $$2 \cdot (1 - \alpha^{-1})^2 \cdot R_\gamma \equiv 796 \cdot 3001 = 2{,}388{,}796 \pmod{3001^2} \implies \frac{c_{2,\mathrm{full}}}{2 \cdot (1 - \alpha^{-1})^2 \cdot R_\gamma} \equiv 1 \pmod{3001}.$$
   - **Zero-slack conclusion:** Good ordinary non-anomalous ($a_{3001} = 38$, $3001 \nmid 2964$), $3001 \nmid \mathrm{Tam} \cdot \#E(\mathbb{Q})_{\mathrm{tors}} \cdot c_E$, surjective $\bar{\rho}_{E,3001}$, and $v_{3001}(c_{2,\mathrm{full}}) = v_{3001}(R_\gamma) = 1$ unconditionally give **$\Sha(446\mathrm{d}1/\mathbb{Q})[3001^\infty] = 0$** by Kato's divisibility (`Kato 2004, Thm. 17.4`) and Stein–Wuthrich (`SW 2013, Thm. 6.1`).

## 4. Runtime & Scaling Estimates for Next Targets

Total end-to-end wall time for `(446d1, 3001)` was **`6.67 s`** (`4.31 s` Hecke rows + `0.42 s` paired + `0.92 s` raw-moment + `0.81 s` PARI).
- **`(571b1, 4211)`** (prime level, $\psi(571) = 572$, $c_\infty = 1$, $\mathrm{Tam} = 1$): estimated **~10–12 s** total (`~0.8 s` paired, `~1.8 s` raw-moment).
- **`(563a1, 4723)`** (prime level, $\psi(563) = 564$, $c_\infty = 1$, $\mathrm{Tam} = 1$): estimated **~12–15 s** total (`~1.0 s` paired, `~2.3 s` raw-moment).
