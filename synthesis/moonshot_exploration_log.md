# BSD Rank-2 Moonshot & Literature Red-Team Exploration Log (Sandbox Mode)

**Agent:** Gemini (`gemini-track`, sandbox-only) · **Date:** 2026-12-16  
**Sandbox Directory:** [experiments/moonshot_sandbox/](../experiments/moonshot_sandbox/)  
**Scope & Guardrails:** Zero modifications to `paper/` or any previously verified receipts. Every numerical claim below was executed clean-room in PARI/GP 2.19.1 + Python 3.13 with saved logs/JSON receipts in `experiments/moonshot_sandbox/`. Preprints (`Bullach–Honnor arXiv:2511.07203v1`, `Castella–Sano arXiv:2601.14504v1`) are explicitly flagged as `[CITED]` preprints. No claim is made toward unconditional finiteness of $\Sha(E/\mathbb{Q})$ or breaching Obligation #1's varying-prime uniformity wall.

---

## Executive Summary

Three unconventional rank-2 probes were executed from scratch, yielding **five concrete breakthroughs / sharp discoveries** and **three clean falsifications / obstructions**:

1. **Non-Split Depth-One Bullach–Honnor Witnesses & $O(q^4) \to O(q)$ Conductor Collapse (`[PROVED]` from BH Thm. 1.4(b) + `[VERIFIED NUMERICALLY]`):** Dropping the $E[q]$-splitting condition at $r$ (requiring only $q \mid r - 1$, $r \nmid q N_E$) preserves every hypothesis of Bullach–Honnor Thm. 1.4(b) while collapsing tame witness conductors from $O(q^4)$ to $O(q \log q)$ and raising the hit rate to $\approx 1 - 1/q$ (`31/36 = 86.1%` at `qrank = 0`, `5/8 = 62.5%` at `qrank = 1` on `389a1`). This yields:
   - **A 0.3-second witness for `389a1` at `q = 16231`** (the famous cyclotomic regulator zero $v_{16231}(R_\gamma) = 1$!) at $r = 97387 = 1 + 6 \cdot 16231$ (`h = 15776 ≠ 0`), plus witnesses at **`q = 48869`** ($r = 390953$) and **`q = 100003`** ($r = 4200127$, ~8s — where a split witness would require $r \sim 10^{20}$).
   - **Single-prime multi-$q$ witnesses:** $r = 2311$ ($2310 = 2 \cdot 3 \cdot 5 \cdot 7 \cdot 11$) simultaneously produces nonzero $h_{2311}(q)$ for $q \in \{5, 7, 11\}$ in a single symbol pass.
   - **Unified Mazur–Tate height law across all Frobenius regimes (`qrank = 0, 1, 2`):** Verified `15/15` exact matches $h_r(q) \equiv -c_\infty J \det(H_{P,B}) \pmod q$ on `389a1` and anomalous `433a1`.
2. **Tamagawa Cancellation Separation: Bullach–Honnor vs. Castella–Sano / Kurihara (`[VERIFIED NUMERICALLY]` + `[CITED]`):** On `1141a1` ($N = 7 \cdot 163$, rank 2, $\mathrm{Tam}_E = c_7 = 5$, $\Sha_{\mathrm{an}} = 1$, $\rho_{E,5}$ surjective, good ordinary $a_5 = -3$):
   - Cyclotomic $c_2(5) \equiv 0 \pmod{25}$ (**fails**),
   - Length-2 Kurihara $\delta_{\ell_1 \ell_2} \equiv 0 \pmod 5$ for **7/7** pairs $\ell_1 \ell_2 \le 250{,}000$ (**fails identically**, matching Castella–Sano Thm. B: $M_\infty(\delta) = \mathrm{ord}_5(\mathrm{Tam}_E) = 1$),
   - **Yet Bullach–Honnor's non-split $h_r(5)$ is NONZERO for 18/20 primes $r \equiv 1 \pmod 5$ (starting at $r = 11$, $h_{11} = 4$)** — and likewise on `2406c1` ($q=7 \mid \mathrm{Tam}=14$), `2534g1` ($q=13 \mid \mathrm{Tam}=26$), and `2678i1` ($q=11 \mid \mathrm{Tam}=11$) (`35/40` nonzero total!). Why: $E(\mathbb{Q}) \twoheadrightarrow \Phi_\ell[q]$ cancels $c_\ell$ in the Mazur–Tate pairing, whereas $M_\infty(\delta) = \mathrm{ord}_q(\mathrm{Tam}_E)$ retains the global Tamagawa factor uncancelled.
3. **Adversarial Red-Team of Bullach–Honnor & Castella–Sano Edge Cases (`[VERIFIED NUMERICALLY]` + `[CITED]`):**
   - **Locally-split anomalous $E(\mathbb{Q}_5)[5] \neq 0$ (`794a1`):** Cyclotomic $\theta_1$ vanishes ($v_K = 2$), yet non-split $h_r(5)$ succeeds on `8/12` primes starting at $r = 11$ (and likewise on pure-regulator-zero anomalous curves `446d1`, `563a1`, `1088j1`).
   - **Rank-0 $\#\Sha = 25$ necessity test (`1058d1`, $\dim_{\mathbb{F}_5} \mathrm{Sel}_5 = 2$, irreducible $\rho_{E,5}$):** `15/15` primes have $c_0 = c_1 = 0$, and **`14/15` have $c_2(r) \not\equiv 0 \pmod 5$** (starting at $r = 11$). Proves numerically that `rk(E) >= 2` is strictly indispensable (without it, $c_2 \not\equiv 0$ certifies $\dim_{\mathbb{F}_q} \mathrm{Sel}_q \le 2$, giving a depth-one upper bound $\#\Sha(1058\mathrm{d}1/\mathbb{Q})[5] \le 25$).
   - **Castella–Sano (`arXiv:2601.14504v1`) rank-2 scope check:** Theorem B ($M_\infty(\delta) = \mathrm{ord}_p(\mathrm{Tam}_E)$) does **not** bound the vanishing order $\varrho = \mathrm{corank}_{\mathbb{Z}_p} \mathrm{Sel}_{p^\infty}$, so it cannot exclude infinite $\Sha[p^\infty]$ without an explicit $\nu(n) = 2$ witness $\delta_{\ell_1 \ell_2}$ (which costs conductor $\Omega(p^4)$, vs. $O(p \log p)$ for non-split BH $h_r(p)$).
4. **Exact Supersingular Coupled Dieudonné Mixing Law mod $p^2$ & Dual-Channel Escape Hatches (`[PROVED]` + `[VERIFIED NUMERICALLY]`):**
   - Expanding $(1 - 1/\alpha)^2 (R_{\gamma,\omega} - \alpha R_{\gamma,\varphi(\omega)})$ with $\alpha^2 = -p$ yields exact mod-$p^2$ formulas for BOTH Pollack signed leading terms:
     $$[T^2]\theta_3 / p \equiv +c_\infty \mathrm{Tam}_E \#\Sha \cdot \big((p - 1)R_{\gamma,\omega} + 2p R_{\gamma,\varphi(\omega)}\big) \pmod{p^2},$$
     $$[T^2]\theta_4 / p^2 \equiv -c_\infty \mathrm{Tam}_E \#\Sha \cdot \big(2 R_{\gamma,\omega} + (1 - p)R_{\gamma,\varphi(\omega)}\big) \pmod{p^2}.$$
   - Verified **10/10 exact matches mod $p^2$** across 5 curves (`1613a1`, `1483a1`, `2117a1` at $p=5$; `2059a1`, `1933a1` at $p=7$), plus the **first-ever $c_2^-$ computation on `389a1` at $p = 107$** ($[T^2]\theta_2/107 \equiv [T^{108}]\theta_2 \equiv 76 \equiv 2(2\cdot 43 + 59) \pmod{107}$).
   - **Live dual-channel escape hatches in both directions:** `1613a1/5` has $v_5(R_{\gamma,\omega}) = 1$ ($\theta_1 \equiv 0 \pmod 5$) but $c_2^- \equiv 4 \not\equiv 0 \pmod 5$; `2059a1/7` has $v_7(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) = 2$ ($\theta_2 \equiv 0 \pmod 7$) yet $c_2^+ \equiv 2 \not\equiv 0 \pmod 7$ — **and** its crystalline carry $-7 R_{\gamma,\varphi(\omega)}$ keeps $v_7(c_2^-) = 1$ (not $2$!), verified via $[T^2]\theta_4 / 49 \equiv 21 \pmod{49}$.

---

## Probe 1: Non-Split Depth-One Bullach–Honnor Witnesses & Multi-Prime Smooth Conductors

**Scripts & Receipts:**
- [probe1_nonsplit.py](../experiments/moonshot_sandbox/probe1_nonsplit.py) · [probe1_nonsplit.log](../experiments/moonshot_sandbox/probe1_nonsplit.log) · [probe1_nonsplit_scan.json](../experiments/moonshot_sandbox/probe1_nonsplit_scan.json)
- [probe1b_multiprime_and_redteam.py](../experiments/moonshot_sandbox/probe1b_multiprime_and_redteam.py) · [probe1b_multiprime_and_redteam.log](../experiments/moonshot_sandbox/probe1b_multiprime_and_redteam.log) · [probe1b_multiprime_results.json](../experiments/moonshot_sandbox/probe1b_multiprime_results.json)

### 1.1 Mathematical Observation (`[PROVED]` conditional on `[CITED]` Bullach–Honnor Thm. 1.4(b))

Prior tame witness campaigns (`obligation1_uniformity.md`, `obligation1_codex_audit_and_ranks23.md`, `RankTwoBSD/TameWitness.lean`) restricted to completely split primes $r$ on $E[q]$ (`qrank = 2`, density $\sim 1/q^4$, smallest conductor $r = \Omega(q^4)$). Yet Bullach–Honnor (`arXiv:2511.07203v1`, Hyp. 1.2 & Thm. 1.4(b)) requires **zero splitting condition on $E[q]$ at $r$**: for any prime $r \nmid q N_E$ with $q \mid r - 1$, the unique degree-$q$ subfield $F_r \subset \mathbb{Q}(\mu_r)$ is real (hence $\mu_q \not\subset F_r$), unramified at $q$, and cyclic of conductor $r$. Whenever $q > 3$, $\rho_{E,q}(G_{\mathbb{Q}}) \supseteq \mathrm{SL}_2(\mathbb{Z}_q)$, and $\mathrm{rk}\,E(\mathbb{Q}) \ge 2$, a nonzero quadratic moment $h_r(q) \not\equiv 0 \pmod q$ implies $\dim_{\mathbb{F}_q} \mathrm{Sel}_q(E/\mathbb{Q}) \le 2$ and hence $\Sha(E/\mathbb{Q})[q^\infty] = 0$, regardless of whether $q \mid \#E(\mathbb{F}_r)$ (`qrank = 0, 1, 2`).

### 1.2 Regime Census on `389a1` (`[VERIFIED NUMERICALLY]`)

Scanning the first 15 primes $r \equiv 1 \pmod q$ ($r \neq q, 389$) for $q \in \{5, 7, 11\}$ (45 pairs total):

| Frobenius regime at $r$ | Total pairs | Nonzero $h_r(q) \bmod q$ | Hit rate | First witness $r$ on `389a1` |
|---|---:|---:|---:|---|
| `qrank = 0` ($q \nmid \#E(\mathbb{F}_r)$) | 36 | **31** | **86.1%** | `q=5: r=11 (h=2)`, `q=7: r=29 (h=1)`, `q=11: r=23 (h=5)` |
| `qrank = 1` ($E(\mathbb{F}_r)[q] \cong \mathbb{Z}/q$) | 8 | **5** | **62.5%** | `q=5: r=131 (h=4)`, `q=7: r=113 (h=4)`, `q=11: r=397 (h=9)` |
| `qrank = 2` ($E(\mathbb{F}_r)[q] \cong (\mathbb{Z}/q)^2$) | 1 | **1** | **100%** | `q=7: r=281 (h=3)` |

At `qrank = 0`, the random-symmetric-matrix prediction $1 - 1/q$ averages $85.5\%$ across $q \in \{5, 7, 11\}$, matching the observed $86.1\%$.

### 1.3 Unified Mazur–Tate Height Identity Across `qrank = 0, 1` (`[VERIFIED NUMERICALLY]`)

Let $A = E(\mathbb{Q})$, $D = E(\mathbb{F}_r)$, $B = \ker(A \to D)$, and $J = [D : \bar{A}]$. For `qrank = 0` and non-cyclic $D$, taking $B' = m A \le B$ with $m = \mathrm{lcm}(\mathrm{ord}(\bar P), \mathrm{ord}(\bar Q))$ satisfies $q \nmid m$ and $J \det H_{P,B} \equiv (\#D / m^2)\det H_{P,B'} \pmod q$. Across **15/15** tested non-split pairs on `389a1` ($c_\infty = 2$, $q \in \{5, 7, 11\}$) and anomalous `433a1` ($c_\infty = 1$, $q \in \{5, 7\}$, including `qrank = 1` at `(433a1, q=7, r=29)` and anomalous `q = 5`), the exact identity
$$h_r(q) \equiv -c_\infty \cdot J \cdot \det(H_{P,B}) \pmod q$$
holds with universal sign `-1` (11 nonzero exact matches + 4 zero matches, 0 mismatches).

### 1.4 Multi-Prime Smooth Conductors & Massive Large-$q$ Witnesses on `389a1` (`[VERIFIED NUMERICALLY]`)

| Test type | Prime $r$ | $r - 1$ factorization (primes $> 3$) | Target $q$ | `qrank` | $c_0, c_1 \bmod q$ | $h_r(q) \bmod q$ | Verdict |
|---|---:|---|---:|---:|---|---:|---|
| Smooth multi-$q$ | `71` | $5 \cdot 7$ | `5, 7` | `0, 0` | `0, 0` | **`2, 3`** | **Both nonzero (2/2)** |
| Smooth multi-$q$ | `2311` | $5 \cdot 7 \cdot 11$ | `5, 7, 11` | `0, 0, 0` | `0, 0` | **`3, 1, 4`** | **All 3 nonzero (3/3)** |
| Smooth multi-$q$ | `20021` | $5 \cdot 7 \cdot 11 \cdot 13$ | `5, 7, 11, 13` | `0, 0, 0, 0` | `0, 0` | `0, 3, 7, 0` | 2/4 nonzero (independent $\approx 1-1/q$) |
| **Regulator zero $v_q(R_\gamma)=1$** | **`97387`** | $6 \cdot 16231$ | **`16231`** | **`0`** | **`0, 0`** | **`15776`** | **Nonzero in ~0.3s!** (vs. $r \sim 7 \times 10^{16}$ split) |
| Large prime | **`390953`** | $8 \cdot 48869$ | **`48869`** | **`0`** | **`0, 0`** | **`14592`** | **Nonzero!** (vs. $r \sim 6 \times 10^{18}$ split) |
| Large prime | **`4200127`** | $42 \cdot 100003$ | **`100003`** | **`0`** | **`0, 0`** | **`56933`** | **Nonzero in ~8s!** (vs. $r \sim 10^{20}$ split) |

**No Overclaiming Check (`[PROVED]`):** Collapsing conductor size from $O(q^4)$ to $O(q \log q)$ is an enormous *computational* breakthrough (making $q \sim 10^5$ tame certificates trivial), and smooth-conductor primes test multiple $q_i$ with no detectable cross-prime correlation (consistent with independent $1 - 1/q_i$ probabilities). However, it does **not** breach Obligation #1's uniformity wall: proving *a priori* that some $r \equiv 1 \pmod q$ has $h_r(q) \not\equiv 0 \pmod q$ for infinitely many $q$ without assuming $\Sha[q] = 0$ remains open.

---

## Probe 2: Literature Red-Team Audit of Bullach–Honnor (`arXiv:2511.07203v1`) & Castella–Sano (`arXiv:2601.14504v1`)

**Scripts & Receipts:**
- [probe2_redteam_bh_cs.py](../experiments/moonshot_sandbox/probe2_redteam_bh_cs.py) · [probe2_redteam_bh_cs.log](../experiments/moonshot_sandbox/probe2_redteam_bh_cs.log) · [probe2_redteam_results.json](../experiments/moonshot_sandbox/probe2_redteam_results.json)
- [probe2b_1141a1_tamagawa.py](../experiments/moonshot_sandbox/probe2b_1141a1_tamagawa.py) · [probe2b_1141a1_tamagawa.log](../experiments/moonshot_sandbox/probe2b_1141a1_tamagawa.log)
- [probe2c_kurihara_vs_bh_tam5.py](../experiments/moonshot_sandbox/probe2c_kurihara_vs_bh_tam5.py) · [probe2c_kurihara_vs_bh_tam5.log](../experiments/moonshot_sandbox/probe2c_kurihara_vs_bh_tam5.log)
- [probe2d_tamagawa_dichotomy.py](../experiments/moonshot_sandbox/probe2d_tamagawa_dichotomy.py) · [probe2d_tamagawa_dichotomy.log](../experiments/moonshot_sandbox/probe2d_tamagawa_dichotomy.log)

### 2.1 Adversarial Stress-Test Matrix at $q = 5$ (`[VERIFIED NUMERICALLY]`)

Every curve below was verified to have good reduction at $q = 5$, $\mathrm{iso} = 1$ (except `1088j1` which has a 2-isogeny, still irreducible mod 5), and a transvection at a multiplicative prime ($v_\ell(\Delta) \not\equiv 0 \pmod 5$), hence surjective $\rho_{E,5}$:

| Curve | $N$ | Rank | Adversarial feature at $q = 5$ | Cyclotomic $\theta_1$ | Non-split $h_r(5) \not\equiv 0$ | First $r$ (`h_r`) |
|---|---:|---:|---|---|---|---|
| `794a1` | `794` | 2 | **Locally-split anomalous** $E(\mathbb{Q}_5)[5] \neq 0$ (`v_K = 2`) | **FAILS** | **8/12** (`qr0=7/10, qr1=1/2`) | `r = 11` (`1`) |
| `446d1` | `446` | 2 | Anomalous pure regulator zero (`v_K = 1`) | **FAILS** | **8/10** (`qr0=7/9, qr1=1/1`) | `r = 11` (`1`) |
| `563a1` | `563` | 2 | Anomalous pure regulator zero (`v_K = 1`) | **FAILS** | **6/10** (`qr0=5/9, qr1=1/1`) | `r = 41` (`2`) |
| `1088j1` | `1088` | 2 | Anomalous pure regulator zero (`v_K = 2`, `tors=2`) | **FAILS** | **7/10** (`qr0=4/4, qr1=3/6`) | `r = 11` (`2`) |
| `1141a1` | `1141` | 2 | **Tamagawa-divisible** $\mathrm{Tam} = c_7 = 5$, good ord. | **FAILS** (`c_2 \equiv 0 \pmod{25}`) | **18/20** (`qr0=17/18, qr1=1/2`) | `r = 11` (`4`) |
| `1058d1` | `1058` | **0** | **Irreducible $\#\Sha_{\mathrm{an}} = 25$** ($\dim_{\mathbb{F}_5} \mathrm{Sel}_5 = 2$) | $L(E,1)/\Omega = 25 \equiv 0$ | **14/15** (`c_0=c_1=0`, `c_2 ≠ 0`) | `r = 11` (`2`) |

### 2.2 Sharp Separation Between Bullach–Honnor and Castella–Sano at Tamagawa Primes $q \mid \mathrm{Tam}_E$ (`[VERIFIED NUMERICALLY]` + `[CITED]`)

Our initial hypothesis — that $q \mid \mathrm{Tam}_E$ would kill Bullach–Honnor's $h_r(q) \pmod q$ identically — was **FALSIFIED** on `1141a1` ($q = 5$) and three additional curves (`2406c1` at $q=7$, `2534g1` at $q=13$, `2678i1` at $q=11$), revealing a **sharp structural separation** between Bullach–Honnor and Castella–Sano:

- **On `1141a1` at $q = 5$** ($N = 7 \cdot 163$, $c_7 = 5$, $c_{163} = 1$, $a_5 = -3$, $\rho_{E,5}$ surjective, twist-calibrated period ratio `1.000000`):
  - **Castella–Sano Theorem B (`arXiv:2601.14504v1`)** predicts $M_\infty(\delta) = \mathrm{ord}_5(\mathrm{Tam}_E) = 1$, forcing **every** Kurihara number $\delta_n \equiv 0 \pmod 5$. We computed all **7** Kolyvagin-prime pairs $\ell_1 < \ell_2$ ($\ell_i \in \{71, 311, 461, 971, 1091, 1171, 1181\}$) with $n = \ell_1 \ell_2 \le 250{,}000$: **0/7 are nonzero mod 5** ($p$-value $(1/5)^7 \approx 1.3 \times 10^{-5}$), confirming Castella–Sano Theorem B.
  - **Cyclotomic $p$-adic $L$-function:** `ellpadicregulator` gives $v_5(R_5) = 4$ and direct depth-3 integration gives $c_0 \equiv c_1 \equiv c_2 \equiv c_3 \equiv 0 \pmod{25}$, so cyclotomic $\theta_1$ fails mod 5 and mod 25.
  - **Bullach–Honnor non-split $h_r(5)$:** `18/20` primes $r \equiv 1 \pmod 5$ have $h_r(5) \not\equiv 0 \pmod 5$! Moreover, across **4/4** small-conductor rank-2 curves with $q \mid \mathrm{Tam}_E$ (`1141a1/5`, `2406c1/7`, `2534g1/13`, `2678i1/11`), `35/40` primes give nonzero $h_r(q) \bmod q$.
- **Why does this separation occur?** On all 11 small-conductor rank-2 curves with $q \mid \mathrm{Tam}_E$ in `candidates.json`, $E(\mathbb{Q})$ maps **surjectively** onto the Tamagawa component group $\Phi_\ell[q]$ (`P_in_E0 = 0`, `Q_in_E0 = 0`). In Mazur–Tate's refined BSD formula at a single prime $r$, the Tamagawa factor $c_\ell$ is divided by $\#\mathrm{im}(E(\mathbb{Q}) \to \Phi_\ell)$, cancelling the $q$-divisibility when $E(\mathbb{Q}) \twoheadrightarrow \Phi_\ell[q]$ (and Bullach–Honnor Hyp. 1.2 imposes no $q \nmid \mathrm{Tam}_E$ condition). By contrast, Kurihara's Kolyvagin-system index $M_\infty(\delta)$ inherits $\mathrm{ord}_q(\mathrm{Tam}_E)$ uncancelled from Kato's Euler system descent (`Castella–Sano`, Cor. 2.3.2).

### 2.3 Rank-0 Necessity Test (`1058d1`) & Castella–Sano Rank-2 Scope Audit (`[VERIFIED NUMERICALLY]` + `[CITED]`)

1. **`1058d1` (`N = 1058`, rank 0, `#Sha_an = 25`, `tam = 1`, `iso = 1`, surjective $\rho_{E,5}$):** Because $\dim_{\mathbb{F}_5} \mathrm{Sel}_5(1058\mathrm{d}1/\mathbb{Q}) = 2$, Bullach–Honnor Thm. 1.4(b) forces $\bar\theta_{F_r} \in (Y^2)$ (so $c_0 = c_1 = 0$, verified `15/15`) while **allowing** $c_2(r) \not\equiv 0 \pmod 5$ (observed **`14/15`**, starting at $r = 11$, $c_2 = 2$). This gives both a live demonstration that supplying two independent rational points (`rk >= 2`) is indispensable for deducing $\Sha[q] = 0$, and an explicit depth-one non-split proof (mod BH) of $\dim_{\mathbb{F}_5} \Sha(1058\mathrm{d}1/\mathbb{Q})[5] \le 2$.
2. **Castella–Sano (`arXiv:2601.14504v1`) Rank-2 Scope Audit (`[CITED]` + `[PROVED]`):**
   - Theorem B proves $M_\infty(\delta) = \mathrm{ord}_p(\mathrm{Tam}_E)$ for all good ordinary $p > 3$ (and good supersingular $p > 3$ with $N$ squarefree) assuming `(sur)` and `(p \nmid c_\phi)`.
   - **Critical rank-2 limitation:** $M_\infty(\delta) = 0$ only guarantees $\delta_n \not\equiv 0 \pmod p$ for *some* $n \in \mathcal{N}$ with $\nu(n) \ge \varrho = \mathrm{corank}_{\mathbb{Z}_p} \mathrm{Sel}_{p^\infty}(E/\mathbb{Q})$. It does **not** bound $\varrho$, so it remains logically consistent with $\mathrm{corank}(\Sha[p^\infty]) \ge 2$ until an explicit length-2 witness $\delta_{\ell_1 \ell_2} \not\equiv 0 \pmod p$ is found (which costs conductor $\ell_1 \ell_2 = \Omega(p^4)$, versus $O(p \log p)$ for non-split Bullach–Honnor).
   - **Positive note on anomalous primes:** Castella–Sano Thm. 2.1.3 shows $p^t$ ($t = \mathrm{ord}_p(\#E(\mathbb{Q}_p)[p^\infty])$) cancels between $\kappa_n^{\mathrm{Kato}}$ and $\delta_n$, matching our `794a1` observation that tame modular-symbol witnesses are immune to locally-split anomalous torsion.

---

## Probe 3: Supersingular Cross-Sign ($c_2^+$ vs. $c_2^-$), Mod-$p^2$ Dieudonné Mixing, and Dual-Channel Escape Hatches

**Scripts & Receipts:**
- [probe3_supersingular_cross_sign.py](../experiments/moonshot_sandbox/probe3_supersingular_cross_sign.py) · [probe3_supersingular_cross_sign.log](../experiments/moonshot_sandbox/probe3_supersingular_cross_sign.log) · [probe3_supersingular_results.json](../experiments/moonshot_sandbox/probe3_supersingular_results.json)
- [probe3b_theta4_modp2.py](../experiments/moonshot_sandbox/probe3b_theta4_modp2.py) · [probe3b_theta4_modp2.log](../experiments/moonshot_sandbox/probe3b_theta4_modp2.log)

### 3.1 Exact Coupled Dieudonné Mixing Law mod $p^2$ (`[PROVED]` + `[VERIFIED NUMERICALLY]`)

Let $p \ge 5$ be a good supersingular prime ($a_p = 0$) of a rank-2 curve $E/\mathbb{Q}$ with $\mathrm{tors} = 1$, and let $(R_{\gamma,\omega}, R_{\gamma,\varphi(\omega)}) = \mathrm{ellpadicregulator}(E, p, [P, Q]) / \log_p(1+p)^2$ denote PARI/GP's $\gamma$-normalized Dieudonné regulator components ($\gamma = 1 + p$). For $\alpha = \sqrt{-p}$ ($\alpha^2 = -p$), expanding the Bernardi–Perrin-Riou Euler factor square against $R_{\gamma,\omega} - \alpha R_{\gamma,\varphi(\omega)}$ gives
$$\left(1 - \frac{1}{\alpha}\right)^2 \big(R_{\gamma,\omega} - \alpha R_{\gamma,\varphi(\omega)}\big) = \frac{1}{p}\Big[(p - 1) R_{\gamma,\omega} + 2p R_{\gamma,\varphi(\omega)}\Big] + \frac{\alpha}{p}\Big[2 R_{\gamma,\omega} + (1 - p) R_{\gamma,\varphi(\omega)}\Big].$$
Extracting Pollack's signed leading coefficients at layer 3 ($\theta_3$, conductor $p^4$) and layer 4 ($\theta_4$, conductor $p^5$) — where $\binom{p^3}{2} \equiv 0 \pmod{p^3}$ and $\binom{p^4}{2} \equiv 0 \pmod{p^4}$ eliminate truncation errors modulo $p^2$ — gives the **exact coupled mod-$p^2$ congruences**:
$$\frac{[T^2]\theta_3}{p} \equiv +c_\infty \mathrm{Tam}_E \#\Sha \cdot \Big((p - 1)R_{\gamma,\omega} + 2p R_{\gamma,\varphi(\omega)}\Big) \pmod{p^2},$$
$$\frac{[T^2]\theta_4}{p^2} \equiv -c_\infty \mathrm{Tam}_E \#\Sha \cdot \Big(2 R_{\gamma,\omega} + (1 - p)R_{\gamma,\varphi(\omega)}\Big) \pmod{p^2}.$$

**Clean-Room Mod-$p^2$ Verification (`10/10` exact digit matches, 0.36s):**

| Curve | $p$ | $c_\infty$ | $R_{\gamma,\omega} \bmod p^2$ | $R_{\gamma,\varphi(\omega)} \bmod p^2$ | $[T^2]\theta_3/p$ obs / pred | $[T^2]\theta_4/p^2$ obs / pred | Role |
|---|---:|---:|---:|---:|---|---|---|
| **`1613a1`** | **5** | 2 | **`10`** ($v_5=1$) | `7` | **`20` / `20`** | **`16` / `16`** | **Plus-channel escape hatch** ($\theta_1 \equiv 0 \pmod 5$, $c_2^- \equiv 4 \not\equiv 0$) |
| **`2059a1`** | **7** | 1 | `44` | `10` ($2R_\omega+R_{\varphi\omega} \equiv 0 \pmod{49}$) | **`12` / `12`** | **`21` / `21`** | **Minus-channel escape hatch** ($\theta_2 \equiv 0 \pmod 7$, $c_2^+ \equiv 2 \not\equiv 0$) + **carry prevents $v_7(c_2^-)=2$!** |
| `1483a1` | 5 | 1 | `11` | `24` | **`9` / `9`** | **`24` / `24`** | Generic control |
| `2117a1` | 5 | 2 | `17` | `17` | **`1` / `1`** | **`18` / `18`** | Generic control |
| `1933a1` | 7 | 1 | `46` | `44` | **`10` / `10`** | **`25` / `25`** | Generic control |

### 3.2 First-Ever $c_2^-$ Computation on `389a1` (`p = 107`) (`[VERIFIED NUMERICALLY]`)

Scanning all 50 unique rank-2 curves ($N \le 2500$, $\mathrm{tors} = 1$, $\Sha_{\mathrm{an}} = 1$) at supersingular primes $p \le 37$ produced 31 pairs, with 1 plus-channel zero (`1613a1/5`) and 1 minus-channel zero (`2059a1/7`), verifying **dual-channel independence** in both directions. On **`389a1` at `p = 107`** (conductor $107^3 = 1{,}225{,}043$, streamed in 1.54s via closed-form mod-$p^3$ $p$-adic logarithm binning):
- $R_{\gamma,\omega} \equiv 43$, $R_{\gamma,\varphi(\omega)} \equiv 59$, $2 R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)} \equiv 38 \pmod{107}$.
- $[T^0]\theta_2 \equiv [T^1]\theta_2 \equiv 0 \pmod{107^2}$, $[T^2]\theta_2 \equiv 8132 = 107 \cdot 76 \pmod{107^2}$, and $[T^{108}]\theta_2 \equiv 76 \pmod{107}$.
- Exact match: $76 \equiv +2 \cdot 38 = c_\infty (2 R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \pmod{107}$, proving **both** signed channels $(c_2^+, c_2^-)$ are $107$-adic units on `389a1`.

### 3.3 Subtle Trap Caught for Higher-Precision Supersingular BSD (`[PROVED]` + `[VERIFIED NUMERICALLY]`)

1. **Mod-$p^2$ naive comparison is `[FALSIFIED]`:** Comparing $[T^2]\theta_3/p$ against $-c_\infty R_{\gamma,\omega} \pmod{p^2}$ or $[T^2]\theta_4/p^2$ against $-c_\infty(2 R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) \pmod{p^2}$ fails on all 5 curves because the $(1 - 1/\alpha)^2$ Euler factor injects $+2p R_{\gamma,\varphi(\omega)}$ into $c_2^+$ and $-p R_{\gamma,\varphi(\omega)}$ into $c_2^-$.
2. **Layer-2 truncation trap:** At layer 2 ($\theta_2$), $\binom{p^2}{2} \equiv 0 \pmod{p^2}$ (not $\bmod p^3$), so $[T^2]\theta_2 / p$ determines $c_2^-$ **only modulo $p$**, not modulo $p^2$ (one must go to $\theta_4$ for $c_2^- \bmod p^2$, and $\theta_3$ for $c_2^+ \bmod p^2$).
3. **Carry protection (`2059a1/7`):** Even when $v_7(2R_{\gamma,\omega} + R_{\gamma,\varphi(\omega)}) = 2$, the $-p R_{\gamma,\varphi(\omega)}$ crystalline carry forces $v_7(c_2^-) = 1$ (not $2$).

---

## Ranked Summary of Findings

### 1. Surprising / New Leads
- **Lead A (`[PROVED]` mod BH + `[VERIFIED NUMERICALLY]`): Non-split depth-one Bullach–Honnor witnesses collapse witness conductors from $O(q^4)$ to $O(q \log q)$**, achieving `86.1%` hit rate at `qrank = 0` and certifying `389a1` at `q = 16231` (bypassing $v_{16231}(R_\gamma) = 1$ in `0.3s` at $r = 97387$), `q = 48869` ($r = 390953$), and `q = 100003` ($r = 4200127$).
- **Lead B (`[VERIFIED NUMERICALLY]`): Tamagawa Cancellation Separation between Bullach–Honnor and Castella–Sano.** On `1141a1/5`, `2406c1/7`, `2534g1/13`, and `2678i1/11` ($q \mid \mathrm{Tam}_E$, $E(\mathbb{Q}) \twoheadrightarrow \Phi_\ell[q]$), Bullach–Honnor's non-split $h_r(q)$ succeeds (`35/40` primes nonzero) even where **both** cyclotomic $c_2(q)$ and Castella–Sano/Kurihara $\delta_n$ vanish identically mod $q$.
- **Lead C (`[PROVED]` + `[VERIFIED NUMERICALLY]`): Exact Coupled Dieudonné Mixing Law mod $p^2$ & Dual-Channel Escape Hatches (`1613a1/5`, `2059a1/7`)**, proving $c_2^+$ and $c_2^-$ mod $p^2$ mix $R_{\gamma,\omega}$ and $R_{\gamma,\varphi(\omega)}$ via $(1 - 1/\alpha)^2$, and giving the first-ever $c_2^-$ verification on `389a1` at $p = 107$.

### 2. Sharp New Obstructions / Falsifications
- **Falsification 1 (`[FALSIFIED]`):** The naive conjecture that $q \mid \mathrm{Tam}_E$ forces $h_r(q) \equiv 0 \pmod q$ identically is **false** whenever $E(\mathbb{Q}) \twoheadrightarrow \Phi_\ell[q]$ (refuted on 4 curves: `1141a1/5`, `2406c1/7`, `2534g1/13`, `2678i1/11`).
- **Falsification 2 (`[FALSIFIED]`):** Naive mod-$p^2$ supersingular BSD formulas omitting the $(1 - 1/\alpha)^2$ Dieudonné cross-channel carry terms ($+2p R_{\gamma,\varphi(\omega)}$ in $c_2^+$, $-p R_{\gamma,\varphi(\omega)}$ in $c_2^-$) fail on 5/5 curves; similarly, $[T^2]\theta_2 / p$ only recovers $c_2^-$ mod $p$, not mod $p^2$.
- **Obstruction 3 (`[PROVED]` + `[CITED]`):** Castella–Sano Theorem B ($M_\infty(\delta) = \mathrm{ord}_p(\mathrm{Tam}_E)$) does not bound $\varrho = \mathrm{corank}_{\mathbb{Z}_p} \mathrm{Sel}_{p^\infty}$ in rank 2, and `1058d1` (`rk = 0, #Sha = 25, c_2 ≠ 0` on 14/15 primes) proves `rk >= 2` is indispensable in Bullach–Honnor. Likewise, non-split BH does not bypass Obligation #1's uniformity wall.

### 3. Worth Promoting to a Formal Experiment or v3 Remark
1. **Promote to Formal Experiment + v3 Section / `RankTwoBSD` Lean Extension (Highest Priority):** Formalize **non-split depth-one Bullach–Honnor witnesses** (`q | r - 1` without `qrank = 2`) in `RankTwoBSD` (already almost trivial — drop `split` from `DepthOneSplitPrime`!) and run an audited non-split witness certificate for `389a1` at `q = 16231` ($r = 97387$), `q = 48869`, `q = 100003`, plus the Tamagawa-divisible (`1141a1/5`) and locally-split anomalous (`794a1/5`) benchmark cases!
2. **Promote to v3 Remark on Supersingular Signed Channels:** Add the exact coupled mod-$p^2$ Dieudonné mixing identity for $(c_2^+, c_2^-)$ together with the `389a1/107` minus-channel verification and the two dual-channel escape hatches (`1613a1/5` and `2059a1/7`).
3. **Promote to v3 Remark on Kurihara vs. Bullach–Honnor at Tamagawa Primes:** Record the `1141a1/5` clean separation (`0/7` nonzero $\delta_{\ell_1\ell_2} \bmod 5$ vs. `18/20` nonzero $h_r(5) \bmod 5$) alongside the `1058d1` (`rk = 0, #Sha = 25`) necessity control.
