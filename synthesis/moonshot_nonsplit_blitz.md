# Moonshot Wave 2 — Non-Split Depth-One Bullach–Honnor Blitz

**Agent:** Gemini (`gemini-track`, sandbox-only) · **Date:** 2026-12-16  
**Receipts Directory:** [experiments/moonshot_nonsplit_blitz/](../experiments/moonshot_nonsplit_blitz/)  
**Scope & Epistemic Guardrails:** Zero modifications to `paper/` or previously verified receipts. Every theoretical deduction from Bullach–Honnor (`arXiv:2511.07203v1`, Nov. 2025 preprint) is explicitly tagged `[CITED]` as a **preprint dependency** (which itself invokes the Bullach–Burns preprint `[BB, Cor. 9.6(i)]`). No claim is made toward unconditional finiteness of $\Sha(E/\mathbb{Q})$ or bypassing Obligation #1's varying-prime uniformity wall.

---

## Executive Summary of Hits

1. **Verbatim Bullach–Honnor Hyp. 1.2 / Thm. 1.4(b) Audit (`[CITED]` + `[PROVED]`):** Audited directly from the arXiv LaTeX source (`arXiv:2511.07203v1/arxiv.tex`). For the unique real degree-$q$ subfield $F_r \subset \mathbb{Q}(\mu_r)$ of conductor $r \nmid q N_E$ ($q \mid r - 1$), **Hyp. 1.2(ii)(a)** ($\mu_q \not\subset F_r$) and **Hyp. 1.2(iii)** ($q$ unramified in $F_r$) hold **automatically**, with **no $E[q]$-splitting, no ordinary reduction, no non-anomalous, and no $q \nmid \mathrm{Tam}_E$ restriction**. Two exact caveats were isolated: (i) the algebraic Fitting step in $\mathbb{F}_q[Y]/(Y^q)$ requires **$q > r_{\mathrm{alg}}$** (so $q \ge 5$ covers all ranks $r_{\mathrm{alg}} \le 4$, while $r_{\mathrm{alg}} \ge 5$ requires $q > r_{\mathrm{alg}}$ or deeper conductor $q^d \mid r - 1$); (ii) the proof of Thm. 1.4(b) (`arxiv.tex` L1275–1284, L1922) relies on the **nested preprint** Bullach–Burns `[BB, Cor. 9.6(i)]`.
2. **Supersingular Frontier Blitz on `389a1` (`[VERIFIED NUMERICALLY]`):** Using a PARI/GP-verified 390-entry $\mathbb{P}^1(\mathbb{F}_{389})$ Numba Manin-symbol kernel (`210/210` holdout cusps matched, `5/5` end-to-end PARI `mseval` cross-checks passed), we found non-split depth-one witnesses ($c_0 = c_1 = 0$, $h_r(q) \not\equiv 0 \pmod q$) for **ALL 72/72 supersingular primes of `389a1` up to $1{,}000{,}000$** in **1.62 seconds of compute** (`6.83s` wall time):
   - **28/28** supersingular primes $\le 100{,}000$ (`107` .. `94,343`),
   - **12/12** supersingular primes in $(100{,}000, 200{,}000]$ (`100,333` .. `198,859`),
   - **32/32** supersingular primes in $(200{,}000, 1{,}000{,}000]$ (`206,039` .. `949,903`, including `q = 495,199` at `r = 10,894,379` in `0.048s` and **`q = 949,903` at `r = 20,897,867` in `0.097s`**!).
   - Every single one (`72/72 = 100%`) succeeded on the **very first candidate prime** `r == 1 (mod q)` (`try = 1`, all `qrank = 0`)!
3. **Higher-Rank Extension — Rank 3 (`5077a1`) & Rank 4 (`234446a1`) (`[VERIFIED NUMERICALLY]`):**
   - **Rank 3 (`5077a1`):** Certified non-split depth-one witnesses ($c_0 = c_1 = c_2 = 0$, $c_3 \not\equiv 0 \pmod q$) for all $q \in \{5, 7, 11, 13, 661\}$, including **Stein–Wuthrich's excluded prime `q = 661`** at `r = 3967` ($c_3 = 114 \not\equiv 0 \pmod{661}$, `qrank = 0`, 3/3 nonzero).
   - **Rank 4 (`234446a1`):** Certified non-split depth-one witnesses ($c_0 = c_1 = c_2 = c_3 = 0$, $c_4 \not\equiv 0 \pmod q$) for all $q \in \{5, 7, 11, 13, 157\}$, including **Exp 3B's regulator-zero prime `q = 157`** ($v_{157}(R_\gamma) = 1$) at **`r = 1571`** ($c_4^{\mathrm{full}} = 104 \not\equiv 0 \pmod{157}$, `resid = 1.9e-9`, **6 milliseconds** vs. 3.845M depth-3 units in Exp 3B!).
   - **Universal-Sign Higher-Rank Mazur–Tate Determinant Identity (`[VERIFIED NUMERICALLY]`):** Verified **11/11** exact $3 \times 3$ matches on `5077a1` and **13/13** exact $4 \times 4$ matches on `234446a1` (including `qrank = 1` and $\Phi_2$ component group kernel!), obeying the universal full-period law $[Y^{r_{\mathrm{alg}}}]\theta_{F_r}^{\mathrm{MT}} \equiv -\#\Sha \cdot J_{\mathrm{tot}} \cdot \det(H_{P_i, B_j}) \pmod q$ with universal sign **`-1`** across ranks 2, 3, and 4 (`39/39` total matches combined with Wave 1).
4. **Smooth-Conductor Master Witness Hunt & Independence Audit on `389a1` (`[VERIFIED NUMERICALLY]`):**
   - **8-Prime Primorial Clean Sweep:** A single prime **`r = 2,156,564,411 = 1 + 2·5·7·11·13·17·19·23·29`** (`g = 2`, 1.078 billion paired cusps in **9.31 s**) simultaneously certifies **8/8 primes** $\{5, 7, 11, 13, 17, 19, 23, 29\}$ (`h_r = 3, 4, 7, 2, 7, 14, 17, 9`, all $c_0 = c_1 = 0$).
   - **7-Prime Clean Sweep:** **`r = 818,007,191 = 1 + 2·5·7·11^2·13·17·19·23`** (`g = 14`, **3.47 s**) simultaneously certifies **7/7 primes** $\{5, 7, 11, 13, 17, 19, 23\}$.
   - **Cross-Prime Independence (`N = 40` smooth primes $r \equiv 1 \pmod{10010}$, 172 evaluations):** `150/172` (87.2%) nonzero vs. `151.21` (87.9%) independent expectation; simultaneous 4/4 hits on $\{5,7,11,13\}$: **`23/40` vs. `23.02/40` expected**; all pairwise $|\phi| \le 0.25$ (zero evidence of cross-prime correlation).

---

## Objective 1: Ironclad Hypothesis Audit of Bullach–Honnor (`arXiv:2511.07203v1`)

**Primary Source Audited Verbatim (`[CITED]`):** `arXiv:2511.07203v1` LaTeX source (`arxiv.tex`), specifically Hypothesis 1.2 (L75–86), Remark 1.3 (`big image hyp rk`, L90–98), Theorem 1.4(b) (L102–109), Remark 1.5 (L111–136), Definition 2.2 & Remark 2.3 (L320–340), Remark `anomalous primes rk` (L568–574), Theorem `etnc result 2` (L1275–1284), Proof of Thm. 1.4(b) (L1911–1962), and Appendix A (L2927–2963).

### 1.1 Verbatim Statement of Hypotheses & Specialization to Non-Split Depth-One $F_r$

In Bullach–Honnor (`arXiv:2511.07203v1`), for an elliptic curve $E/\mathbb{Q}$ of conductor $N$, an abelian number field $K/\mathbb{Q}$ of conductor $m$, and a prime $q$ (denoted $p$ in BH):

- **Hyp. 1.2 (`\label{hyp}`):** $q > 3$ such that:
  1. **(i)** $\mathrm{im}(\rho_{E,q} : G_{\mathbb{Q}} \to \mathrm{Aut}(T_q E) \cong \mathrm{GL}_2(\mathbb{Z}_q)) \supseteq \mathrm{SL}_2(\mathbb{Z}_q)$.
  2. **(ii)** Either **(a)** $\mu_q \not\subset K$, **or** **(b)** $E$ has potentially good reduction at $q$ and $\widetilde{E}(\mathbb{F}_q)[q] = 0$.
  3. **(iii)** If $E$ has additive reduction at $q$, then $q$ is unramified in $K$.
- **Thm. 1.4(b) (`\label{mazur--tate main result 1}`):** Under Hyp. 1.2, $\theta_K^{\mathrm{MT}, \#} \in \mathrm{Fitt}^0_{\mathbb{Z}_q[G_K]}(\mathrm{Sel}_{q, E/K}^\vee)$.
- **Def. 2.2 & Rem. 2.3:** $\theta_K^{\mathrm{MT}} = \pi_{F_m/K}\big(\sum_{a \in (\mathbb{Z}/m\mathbb{Z})^\times} ([a/m]_E^+ + [a/m]_E^-)\sigma_a\big)$ normalized by the **full Néron period** $\Omega^+ = \int_{E(\mathbb{R})} |\omega_E| = c_\infty \int_{\gamma^+} \omega_E$. When $K$ is real, the odd symbol $[a/m]_E^-$ cancels identically (`Rem. 2.3(b)`).

**Specialization to Non-Split Depth-One $F_r$ (`[PROVED]` conditional on `[CITED]` BH Thm. 1.4(b)):**  
Take any prime $r \nmid q N$ with $q \mid r - 1$ (no condition on $a_r \bmod q$ or $E(\mathbb{F}_r)[q]$). Let $F_r \subset \mathbb{Q}(\mu_r)$ be the unique cyclic subfield of degree $q$. Since $q$ is odd, $F_r \subset \mathbb{R}$ is real, has conductor $r$, satisfies $\mu_q \not\subset F_r$ (**Hyp. 1.2(ii)(a) ALWAYS holds**), and is unramified outside $r$ (**Hyp. 1.2(iii) ALWAYS holds**).

For the algebraic deduction from $\theta_{F_r}^{\mathrm{MT}, \#} \in \mathrm{Fitt}^0_{\mathbb{Z}_q[G_{F_r}]}(X_{F_r})$ ($X_{F_r} = \mathrm{Sel}_{q^\infty}(E/F_r)^\vee$):
1. Since $q > 3$, $\mathrm{SL}_2(\mathbb{F}_q)$ is perfect, so $\rho_{E,q}(G_{F_r}) \supseteq \mathrm{SL}_2(\mathbb{F}_q)$ and $E(F_r)[q^\infty] = 0$.
2. Inflation–restriction injects $\mathrm{Sel}_q(E/\mathbb{Q}) \hookrightarrow \mathrm{Sel}_q(E/F_r)^{G_{F_r}} = \mathrm{Sel}_{q^\infty}(E/F_r)[q]^{G_{F_r}}$; dualizing gives $d := \dim_{\mathbb{F}_q} \mathrm{Sel}_q(E/\mathbb{Q}) \le n := \dim_{\mathbb{F}_q} X_{F_r}/(q, Y) X_{F_r}$, where $\mathbb{F}_q[G_{F_r}] \cong \mathbb{F}_q[Y]/(Y^q)$ ($Y = \sigma^{-1} - 1$).
3. Reduction of $\mathrm{Fitt}^0$ gives $\bar\theta_{F_r}^\# \in (Y^n) \subset \mathbb{F}_q[Y]/(Y^q)$, and the involution $\#$ preserves $(Y^k)$ for all $k$.
4. **Higher-Rank Degree Constraint (`[PROVED]`):** If $[Y^{r_{\mathrm{alg}}}] \bar\theta_{F_r} \not\equiv 0 \pmod q$ **AND** **$q > r_{\mathrm{alg}}$** (so $Y^{r_{\mathrm{alg}}} \neq 0$ in $\mathbb{F}_q[Y]/(Y^q)$), then $n \le r_{\mathrm{alg}}$, forcing $\dim_{\mathbb{F}_q}\mathrm{Sel}_q(E/\mathbb{Q}) \le r_{\mathrm{alg}}$. Combining with $r_{\mathrm{alg}}$ linearly independent Kummer images in $\mathrm{Sel}_q(E/\mathbb{Q})$ (i.e., $\mathrm{rk}\,E(\mathbb{Q}) \ge r_{\mathrm{alg}}$) forces $\Sha(E/\mathbb{Q})[q^\infty] = 0$.

### 1.2 Applicability Matrix Across All Five Regimes

| Regime | Hyp. 1.2(i) $\mathrm{im} \supseteq \mathrm{SL}_2(\mathbb{Z}_q)$ | Hyp. 1.2(ii) ($\mu_q \not\subset F_r$) | Hyp. 1.2(iii) (additive at $q$) | Exact Applicability of Non-Split Depth-One BH | Caveats / Restrictions Caught |
|---|---|---|---|---|---|
| **(a) Good ordinary non-anomalous** | Verify per $(E,q)$ (`Serre`/`Mazur`/`Zywina`; automatic for semistable $q \ge 11$) | Automatic ($F_r \subset \mathbb{R}$) | Vacuous | **APPLIES (`[CITED]`+`[PROVED]`)** | Needs verified Néron period scaling up to $\mathbb{Z}_q^\times$ (`App. A` Remark: $q \mid c_1 \implies q^2 \mid N$). |
| **(b) Good ordinary anomalous** (`433a1/5`, `794a1/5`) | Verify per $(E,q)$ (both `iso=1`, transvection $\implies$ surjective) | Automatic ($F_r \subset \mathbb{R}$; explicitly confirmed at `arxiv.tex` L88!) | Vacuous | **APPLIES (`[CITED]`+`[PROVED]`)** | **Zero restriction** even for locally-split $E(\mathbb{Q}_q)[q] \neq 0$ (`794a1/5`). |
| **(c) Good supersingular** (`389a1` at $q=107..949903$) | Automatic for `389a1` at all $q \ge 5$ (prime $N=389$, `iso=1`, $v_{389}(\Delta)=1$) | Automatic ($F_r \subset \mathbb{R}$) | Vacuous | **APPLIES (`[CITED]`+`[PROVED]`)** | `ordinary` is **never** assumed in BH Thm. 1.4(b) or `[BB, Cor. 9.6(i)]` (L1275–1284). |
| **(d) Tamagawa-divisible** (`1141a1/5`, `2406c1/7`, ...) | Verify per $(E,q)$ (`1141a1`: $v_{163}(\Delta)=1$, `iso=1` $\implies$ surjective!) | Automatic ($F_r \subset \mathbb{R}$) | Vacuous | **APPLIES (`[CITED]`+`[PROVED]`)** | **No $q \nmid \mathrm{Tam}_E$ condition in Hyp. 1.2!** (Explicitly contrasted with Kurihara at L144.) Note: if $q \mid c_\ell$ at ALL bad $\ell$, one must still verify Hyp. 1.2(i) without relying solely on a transvection at $\ell$; also $h_r(q)$ only avoids vanishing when $E(\mathbb{Q}) \to \Phi_\ell[q]$ is nontrivial. |
| **(e) Higher ranks $r_{\mathrm{alg}} = 3, 4$** (`5077a1`, `234446a1`) | `5077a1`: prime $N=5077$, `iso=1`, $v_{5077}(\Delta)=1 \implies$ all $q \ge 5$. `234446a1`: squarefree $N=2\cdot 117223$, $v_{117223}(\Delta)=1$, irred. verified for $q \in \{5,7,11,13,157\}$ (`arithmetic.txt` L6–8 + Mazur $q \ge 11$). | Automatic ($F_r \subset \mathbb{R}$) | Vacuous | **APPLIES for all $q > r_{\mathrm{alg}}$** (hence all $q \ge 5$ for $r_{\mathrm{alg}} \in \{3, 4\}$!) | **Rank-degree wall:** for $r_{\mathrm{alg}} \ge 5$, depth-one requires $q > r_{\mathrm{alg}}$ (for $q \le r_{\mathrm{alg}}$, lift to $q^d \mid r - 1$ with $q^d > r_{\mathrm{alg}}$). Also requires $r_{\mathrm{alg}}$ verified $\mathbb{Q}$-independent rational points (saturation mod $q$ is not even needed—any $r_{\mathrm{alg}}$ independent Kummer classes mod $q$ suffice, or $\mathrm{rk}\,E(\mathbb{Q}) \ge r_{\mathrm{alg}}$ since $E(\mathbb{Q})_{\mathrm{tors}}[q] = 0$). |

**Nested Preprint Flag (`[CITED]`):** Theorem 1.4(b) of `arXiv:2511.07203v1` depends on `Theorem \ref{etnc result 2}` (L1275–1284), which cites **Bullach–Burns `[BB, Cor. 9.6(i)]`** (preprint). Both preprints should remain explicitly tracked in our external dependency table until peer-reviewed publication. (Minor draft typo noted at `arxiv.tex` L1922: *"assuming condition (ii) of Theorem 1.4"* means Hypothesis 1.2.)

---

## Objective 2: Supersingular Frontier Blitz on `389a1` (ALL 72/72 Primes $\le 10^6$)

**Scripts & Receipts:**
- [ss_blitz_389a1.py](../experiments/moonshot_nonsplit_blitz/ss_blitz_389a1.py) · [ss_blitz_389a1.log](../experiments/moonshot_nonsplit_blitz/ss_blitz_389a1.log) · [ss_blitz_389a1_results.json](../experiments/moonshot_nonsplit_blitz/ss_blitz_389a1_results.json)
- **Manin Table SHA-256:** `cf38fbdf472c559c59f2c35765759c9ec3b9edb19545b254bff83f8f50a09fca` (verified `210/210` holdout cusps up to `r = 97387` against PARI/GP `mseval`, `0` mismatches)
- **Receipt JSON SHA-256:** `32cf15560076ffb444854519d87da12ee160b1416a6ec038372b58afaee37a8f`
- **End-to-End PARI/GP `mseval` Cross-Check:** `5/5` passed (`q = 107, 599, 1049, 2957, 6661`)

### Summary by Frontier Tier (`[VERIFIED NUMERICALLY]`)

| Tier | Supersingular primes of `389a1` | Certified | First-try hits | All `c0 = c1 = 0` | Max $r$ in tier | Compute time |
|---|---:|---:|---:|---|---:|---:|
| **`<= 100,000`** (`107` .. `94,343`) | **28** | **28 / 28** | 28/28 (`100%`) | Yes | `1,738,127` (`q=66851`) | `0.13s` |
| **`(100k, 200k]`** (`100,333` .. `198,859`) | **12** | **12 / 12** | 12/12 (`100%`) | Yes | `8,828,609` (`q=137947`) | `0.27s` |
| **`(200k, 1,000,000]`** (`206,039` .. `949,903`) | **32** | **32 / 32** | 32/32 (`100%`) | Yes | `45,068,461` (`q=751141`) | `1.22s` |
| **TOTAL $\le 1{,}000{,}000$** | **72** | **72 / 72** | **72 / 72** | **Yes** | **`45,068,461`** | **`1.62s`** |

### Selected Frontier Witness Table (Full 72-row table in `ss_blitz_389a1_results.json`)

| Tier | $q$ | Witness prime $r$ | $(r-1)/q$ | `qrank` | $g$ | $c_0, c_1 \bmod q$ | $h_r(q) \bmod q$ | Time |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `<=100k` | `107` | `643` | 6 | 0 | 11 | `0, 0` | **`85`** | `0.000s` |
| `<=100k` | `599` | `4793` | 8 | 0 | 3 | `0, 0` | **`392`** | `0.000s` |
| `<=100k` | `1049` | `2099` | 2 | 0 | 2 | `0, 0` | **`813`** | `0.000s` |
| `<=100k` | `94343` | `188687` | 2 | 0 | 2 | `0, 0` | **`50911`** | `0.002s` |
| `100k-200k` | `100333` | `3009991` | 30 | 0 | 14 | `0, 0` | **`43019`** | `0.035s` |
| `100k-200k` | `132439` | `1324391` | 10 | 0 | 14 | `0, 0` | **`94226`** | `0.015s` |
| `100k-200k` | `136709` | `2734181` | 20 | 0 | 2 | `0, 0` | **`84824`** | `0.026s` |
| `100k-200k` | `137453` | `1924343` | 14 | 0 | 3 | `0, 0` | **`110917`** | `0.019s` |
| `100k-200k` | `137947` | `8828609` | 64 | 0 | 3 | `0, 0` | **`80337`** | `0.072s` |
| `100k-200k` | `139487` | `3347689` | 24 | 0 | 13 | `0, 0` | **`24471`** | `0.018s` |
| `100k-200k` | `150193` | `4505791` | 30 | 0 | 22 | `0, 0` | **`86268`** | `0.024s` |
| `100k-200k` | `161807` | `2912527` | 18 | 0 | 5 | `0, 0` | **`103465`** | `0.018s` |
| `100k-200k` | `164599` | `4937971` | 30 | 0 | 6 | `0, 0` | **`106405`** | `0.022s` |
| `100k-200k` | `179849` | `1438793` | 8 | 0 | 3 | `0, 0` | **`159997`** | `0.006s` |
| `100k-200k` | `194683` | `778733` | 4 | 0 | 2 | `0, 0` | **`174725`** | `0.003s` |
| `100k-200k` | `198859` | `2386309` | 12 | 0 | 2 | `0, 0` | **`122816`** | `0.011s` |
| `200k-1M` | `495199` | `10894379` | 22 | 0 | 2 | `0, 0` | **`232946`** | `0.048s` |
| `200k-1M` | `751141` | `45068461` | 60 | 0 | 2 | `0, 0` | **`542306`** | `0.208s` |
| `200k-1M` | **`949903`** | **`20897867`** | 22 | 0 | 2 | `0, 0` | **`126725`** | **`0.097s`** |

**Comparison to Prior Art:** Our previous supersingular $\theta_1$ / `ellpadicregulator` pipeline (`verified_data/ss_theta1_reconciliation/`) required $O(q^2)$ modular symbols (only completing 17 primes $\le 49{,}000$ analytically and 33/72 regulator probes in 80s). Non-split depth-one Bullach–Honnor certifies **all 72/72 supersingular primes $\le 10^6$** in **1.62 seconds** (conditional on BH Thm. 1.4(b)).

---

## Objective 3: Higher-Rank Extension (Rank 3 `5077a1` & Rank 4 `234446a1`)

**Scripts & Receipts:**
- [rank3_rank4_blitz.py](../experiments/moonshot_nonsplit_blitz/rank3_rank4_blitz.py) · [rank3_rank4_blitz.log](../experiments/moonshot_nonsplit_blitz/rank3_rank4_blitz.log) · [rank3_rank4_blitz_results.json](../experiments/moonshot_nonsplit_blitz/rank3_rank4_blitz_results.json)
- **Receipt JSON SHA-256:** `6a8a14f80a620b94c7abff450ede012079d6500f5dcf2ce258f3695f7b1d2d61`

### 3.1 Rank 3: `5077a1` ($N = 5077$, $y^2 + y = x^3 - 7x + 6$, `gens = [0,2], [1,0], [2,0]`, $c_\infty = 2$, $\mathrm{Tam} = 1$, $w = -1$) (`[VERIFIED NUMERICALLY]`)

Using exact `msfromell(5077a1, 1)` (`Dden = 1`), **all 23/23** tested $(q, r)$ rows had exact vanishing $c_0 = c_1 = c_2 = 0 \pmod q$, and **every target prime $q \in \{5, 7, 11, 13, 661\}$** yielded non-split depth-one witnesses:

| $q$ | Notable Status | First witness $r$ | $(r-1)/q$ | `qrank` | $c_0, c_1, c_2 \bmod q$ | $c_3(r) \bmod q$ | Hit rate in scan |
|---:|---|---:|---:|---:|---|---:|---:|
| `5` | Good ordinary | `31` | 6 | 0 | `0, 0, 0` | **`4`** | `4/5` (incl. `qrank=1` at `r=71`) |
| `7` | Good ordinary | `43` | 6 | 0 | `0, 0, 0` | **`5`** | `3/5` (incl. `qrank=1` at `r=113`) |
| `11` | Good ordinary | `23` | 2 | 0 | `0, 0, 0` | **`7`** | `5/5` |
| `13` | Good ordinary | `53` | 4 | 0 | `0, 0, 0` | **`11`** | `5/5` |
| **`661`** | **Stein–Wuthrich excluded prime** ($a_{661} = 10$) | **`3967`** | **6** | **0** | **`0, 0, 0`** | **`114`** | **`3/3`** (`r=3967, 7933, 14543`) |

### 3.2 Rank 4: `234446a1` ($N = 2 \cdot 117223$, $y^2 + xy = x^3 - x^2 - 79x + 289$, `gens = [6,-1],[4,3],[5,-2],[8,7]`, $c_\infty = 2$, $\mathrm{Tam} = 2$, $w = +1$) (`[VERIFIED NUMERICALLY]`)

Using Atkin–Lehner $W_{234446}$ Fourier folding (`ellan` to `2.4M` terms) + real FFT (`32/32` holdout cusps matched against `experiments/arbitrary_rank_reduction/symbols.csv` with `0` mismatches; rounding residuals $\le 1.9 \times 10^{-9}$), **all 17/17** tested rows had exact vanishing $c_0 = c_1 = c_2 = c_3 = 0 \pmod q$, and **every target prime $q \in \{5, 7, 11, 13, 157\}$** yielded non-split depth-one witnesses:

| $q$ | Notable Status | First witness $r$ | $(r-1)/q$ | `qrank` | $c_0..c_3 \bmod q$ | $c_4^{\mathrm{full}}(r) \bmod q$ | Max rounding residual | Time |
|---:|---|---:|---:|---:|---|---:|---:|---:|
| `5` | Good ordinary | `41` | 8 | 0 | `0, 0, 0, 0` | **`2`** (`c4_conn=4`) | `4.6e-13` | `0.000s` |
| `7` | Good ordinary | `29` | 4 | 0 | `0, 0, 0, 0` | **`5`** (`c4_conn=3`) | `4.8e-14` | `0.000s` |
| `11` | Good ordinary | `23` | 2 | 0 | `0, 0, 0, 0` | **`9`** (`c4_conn=7`) | `7.6e-14` | `0.000s` |
| `13` | Good ordinary | `53` | 4 | 0 | `0, 0, 0, 0` | **`4`** (`c4_conn=8`) | `3.7e-14` | `0.000s` |
| **`157`** | **Exp 3B regulator zero** ($v_{157}(R_\gamma) = 1$) | **`1571`** | **10** | **0** | **`0, 0, 0, 0`** | **`104`** (`c4_conn=51`) | **`1.9e-09`** | **`0.006s`** |

*(Also certified `qrank = 1` in rank 4 at `q = 11, r = 199`: $c_4^{\mathrm{full}} = 2 \not\equiv 0 \pmod{11}$.)*

### 3.3 Universal-Sign Higher-Rank Mazur–Tate Determinant Identity (`[VERIFIED NUMERICALLY]`)

Let $B = \ker\!\big(E(\mathbb{Q}) \to E(\mathbb{F}_r) \oplus \bigoplus_{\ell \mid N} \Phi_\ell\big)$ with positively oriented ($\det U > 0$) LLL-reduced basis $U$, and let $J_{\mathrm{tot}} = \big[E(\mathbb{F}_r) \oplus \bigoplus_{\ell \mid N} \Phi_\ell : \bar{E}(\mathbb{Q})\big]$. Across **11/11** cyclic primes on rank-3 `5077a1` (9 nonzero + 2 zero, incl. `qrank = 1` at `(7, 113)`) and **13/13** cyclic primes on rank-4 `234446a1` (9 nonzero + 4 zero, incl. `qrank = 1` at `(11, 199)` and incorporating $\Phi_2 \cong \mathbb{Z}/2\mathbb{Z}$ where $P_1, P_2, P_4 \notin E_0(\mathbb{Q}_2)$), **every single row** matches the unified Mazur–Tate determinant law with **universal sign `-1`** (0 sign flips, 0 mismatches):
$$[Y^{r_{\mathrm{alg}}}]\,\theta_{F_r}^{\mathrm{MT}} \equiv -\#\Sha \cdot J_{\mathrm{tot}} \cdot \det\!\big(H_{P_i, B_j}\big)_{1 \le i,j \le r_{\mathrm{alg}}} \pmod q$$
(in full Néron period $\Omega^+ = c_\infty \Omega^+_{\mathrm{conn}}$ units; multiplying by $c_\infty = 2$ recovers the connected-period moments on both `5077a1` and `234446a1`). Combined with Wave 1's `15/15` rank-2 rows, this gives **`39/39` exact universal-sign matches across ranks 2, 3, and 4**.

---

## Objective 4: Smooth-Conductor "Master Witness" Hunt & Independence Audit on `389a1`

**Scripts & Receipts:**
- [master_witness_389a1.py](../experiments/moonshot_nonsplit_blitz/master_witness_389a1.py) · [master_witness_389a1.log](../experiments/moonshot_nonsplit_blitz/master_witness_389a1.log) · [master_witness_389a1_results.json](../experiments/moonshot_nonsplit_blitz/master_witness_389a1_results.json)
- **Receipt JSON SHA-256:** `69e0ddb785dbe64c694c778bf9224f17329fb9ff91746a47284f4cceff00b82c`

### 4.1 Ultra-Smooth Master Witnesses (Single-Pass $\theta_r$ Evaluation) (`[VERIFIED NUMERICALLY]`)

Note that $2 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 \cdot 23 \cdot 29 + 1 = 2{,}156{,}564{,}411$ is itself **prime**—the smallest possible integer $> 1$ divisible by all 8 odd primes $5 \le q \le 29$ after subtracting 1! Evaluating **one** Mazur–Tate element $\theta_r$ on `389a1` in a single parallel pass:

| Master Prime $r$ | Factorization of $r - 1$ | $g$ | Certified / Total ($q \ge 5$) | Expected $\sum(1-1/q)$ | Exact $h_r(q) \bmod q$ values (all $c_0 = c_1 = 0$) | Runtime |
|---:|---|---:|---:|---:|---|---:|
| **`2,156,564,411`** | $2 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 \cdot 23 \cdot 29$ | `2` | **8 / 8 (100% sweep!)** | `7.30` | `5:3, 7:4, 11:7, 13:2, 17:7, 19:14, 23:17, 29:9` | **`9.31s`** |
| **`818,007,191`** | $2 \cdot 5 \cdot 7 \cdot 11^2 \cdot 13 \cdot 17 \cdot 19 \cdot 23$ | `14` | **7 / 7 (100% sweep!)** | `6.33` | `5:2, 7:3, 11:3, 13:12, 17:13, 19:14, 23:18` | **`3.47s`** |
| `892,371,481` | $2^3 \cdot 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \cdot 17 \cdot 19 \cdot 23$ | `58` | `6 / 7` | `6.33` | `5:3, 7:0, 11:6, 13:4, 17:1, 19:9, 23:20` | `3.68s` |

### 4.2 Cross-Prime Independence & Correlation Audit (`N = 40` Smooth Primes $r \equiv 1 \pmod{10010}$) (`[VERIFIED NUMERICALLY]`)

Evaluating 40 consecutive smooth primes $r \equiv 1 \pmod{2 \cdot 5 \cdot 7 \cdot 11 \cdot 13}$ (`172` total $(r, q)$ pairs including all cofactor primes $q \ge 17$, runtime `0.14s`):

- **Global rate (`172` pairs):** **`150 / 172` (`87.2%`)** nonzero vs. **`151.21` (`87.9%`)** independent expectation.
- **Core marginals ($N = 40$):**
  - `q = 5`: `32/40` (`80.0%`) vs. `32.00` (`80.0%`)
  - `q = 7`: `33/40` (`82.5%`) vs. `34.29` (`85.7%`)
  - `q = 11`: `36/40` (`90.0%`) vs. `36.36` (`90.9%`)
  - `q = 13`: `37/40` (`92.5%`) vs. `36.92` (`92.3%`)
- **Simultaneous 4/4 hits on $\{5, 7, 11, 13\}$:** **`23 / 40`** observed vs. **`23.02 / 40`** independent product expectation!
- **Pairwise $\phi$-correlations:** `(5,7): -0.066`, `(5,11): +0.250`, `(5,13): +0.095`, `(7,11): +0.066`, `(7,13): -0.131`, `(11,13): -0.095` — all within sampling noise ($1/\sqrt{40} \approx 0.16$), showing **no detectable cross-prime correlation** in $h_r(q) \bmod q$ across distinct primes dividing the same $r - 1$.

---

## Key Caveats & Promotion Candidates

1. **Hyp. 1.2 / Preprint Caveats to Preserve Explicitly:**
   - All $\Sha[q^\infty] = 0$ certifications from non-split depth-one witnesses are conditional on **two preprints**: Bullach–Honnor (`arXiv:2511.07203v1`, Thm. 1.4(b)) and its upstream dependency Bullach–Burns (`[BB, Cor. 9.6(i)]`).
   - For higher ranks $r_{\mathrm{alg}} \ge 5$, depth-one witnesses additionally require **$q > r_{\mathrm{alg}}$** so $Y^{r_{\mathrm{alg}}} \neq 0$ in $\mathbb{F}_q[Y]/(Y^q)$.
   - This does **not** prove finiteness of $\Sha(E/\mathbb{Q})$ or resolve Obligation #1's uniformity wall.
2. **Immediate Promotion Targets (for Phase 2 / v3 / `RankTwoBSD`):**
   - **Lean 4 `RankTwoBSD`:** Generalize `DepthOneSplitPrime` to drop the unused `E[q]`-splitting field and accept non-split witnesses (including higher-rank $Y^{r_{\mathrm{alg}}}$ moments with $q > r_{\mathrm{alg}}$).
   - **v3 Manuscript:** Promote the `72/72` supersingular blitz $\le 10^6$ on `389a1`, the `5077a1/661` (rank 3) and `234446a1/157` (rank 4) millisecond certificates, and the `r = 2,156,564,411` 8-prime Master Witness into a dedicated clean-room-auditable computational section (explicitly tagged conditional on BH25/BB).
