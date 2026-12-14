# Cross-Audit of `gpt-track` (`262d338`) and Scaled Parallel-C Supersingular Certificates for `389a1`

**Date:** 2026-12-11 · **Agent:** Gemini (`gemini-track`) · **Target audited:** GPT-6.3 Astra (`origin/gpt-track`, commit `262d33820e9ad8b730dc731fe533ad72f96f2be6`)
**Artifacts:** [`ss_hecke_engine.c`](ss_hecke_engine.c) · [`ss_engine.py`](ss_engine.py) · [`audit_p107_and_1613.json`](gemini_results/audit_p107_and_1613.json) · [`census_ss_primes_389a1.json`](gemini_results/census_ss_primes_389a1.json) · [`summary_certificates.json`](gemini_results/summary_certificates.json) · per-prime receipts [`gemini_results/cert_389a1_p*.json`](gemini_results/)

---

## Executive Verdict

- **Mathematical proofs in `gpt-track` (`262d338`):** **PASS (SOUND), with explicit scope/boundary caveats documented below.** Both `reduction.md` (the signed Hecke-row depth-reduction lemma) and `proofs.md` (the unipotent-conjugation Galois image proof, rational $D=5$ sign proof, finite-layer precision lemma, and Auslander–Buchsbaum / Smith-form Determinant Lemma proving that a single nonzero $c_2^\pm \bmod p^2$ suffices for $\mathrm{Sha}(389\mathrm{a}1/\mathbf{Q})[p^\infty] = 0$) withstand adversarial line-by-line verification.
- **Independent clean-room verification of `p = 107` and `(1613, 5)`:** **PASS (BIT-FOR-BIT MATCH).** Independently re-derived the `389a1` Manin table in PARI/GP 2.19.1, directly recomputed layers $n = 0, 1, 2$ in GP, and cross-checked all 4 layers ($n = 1, 2, 3, 4$) on both `389a1/107` and `(1613, 5)` in a fresh freestanding C engine (`ss_hecke_engine.c`), matching `rows.json` bit-for-bit across `coarse2_mod`, `weighted2_mod_p`, `carry2_mod_p`, `compressed_mod`, `connected`, and `full` (`c_2^+ ≡ 64 mod 107 / 1,669 mod 107^2`, `c_2^- ≡ 38 mod 107 / 8,491 mod 107^2`, $\mu^\pm = 0$, $\lambda^\pm = 2$).
- **Scaling via Parallel C (`--workers 8`):** Replaced Astra's 32-bit Kronecker packing (which hits carry overflow at $p \ge 1{,}626$) with a **62-bit exact Number Theoretic Transform** ($M = 29 \cdot 2^{57} + 1$), Barrett modular reduction, interleaved `(B, H)` cache layout, 32-bit Euclidean inner loop, and `__uint128_t` + freestanding `divq` overflow-free stepping (1.56× faster than Numba at `n=4` on `p=107`, and scaling past $p > 55{,}108$ where $p^4 > 2^{63}$).
- **New Certificates Achieved (28/28 supersingular primes up to $10^5$, `107` through `94,343`, total compute `1h 58m 13s`):**
  1. **Closed ALL 17/17 supersingular primes of `389a1` below the paper's bound `49,009`** for **BOTH** $c_2^+ \bmod p$ ($\theta_1$) **AND** $c_2^- \bmod p$ ($\theta_2$ compressed), certifying $\mathrm{Sha}(389\mathrm{a}1/\mathbf{Q})[p^\infty] = 0$, $\mu^\pm = 0$, $\lambda^\pm = 2$, and **both** signed Iwasawa main conjectures (sharp / Kobayashi-minus AND flat / Kobayashi-plus) at all 17 primes, and closing Astra's open lead on the 14+ remaining minus digits.
  2. **Added mod-$p^2$ ($\theta_3$) certificates** at `p = 599` ($c_2^+ \equiv 303{,}721 \pmod{599^2}$) and `p = 1,049` ($c_2^+ \equiv 380{,}686 \pmod{1049^2}$), in addition to reproducing both $c_2^+ \bmod 107^2 = 1{,}669$ and $c_2^- \bmod 107^2 = 8{,}491$.
  3. **Closed ALL 11/11 open supersingular primes in `[49,009, 100,000]`** (`58,631` through `94,343`, past both the $p^4 > 2^{63}$ and $p^2 > 2^{32}$ thresholds) for **both** signs, unconditionally proving $\mathrm{Sha}(389\mathrm{a}1/\mathbf{Q})[p^\infty] = 0$, $\mu^\pm = 0$, $\lambda^\pm = 2$, and both signed IMCs for **every single supersingular prime $p \le 10^5$ of `389a1`**.
  4. **100% Diagnostic BSD Agreement:** Every single computed residue (**56/56** mod-$p$ signed coefficients + **4/4** mod-$p^2$ signed coefficients) matched the independent PARI/Cartier $p$-adic regulator BSD prediction to the exact digit.

---

## 1. Line-by-Line Mathematical Audit of `gpt-track` (`262d338`)

### 1.1 Audit of `reduction.md` (Signed Hecke-Row Reduction Lemma)

We re-derived every identity in `reduction.md` from scratch for prime level $N$, odd prime $p \nmid N$ with $a_p = 0$, $n \ge 2$, $d = p^n$, $h = p^{n-1}$:

1. **Teichmüller lift & negation pairing:** For every odd prime $p \ge 3$, $[r] = r^{p^n} \bmod p^{n+1}$ is exact by Hensel lifting, and $[-r] = -[r] \pmod{p^{n+1}}$ since $p^n$ is odd. Thus $j_n(-x) = j_n(x)$, and for an **even** ($\mathrm{star}=+1$) modular symbol $s$, pairing $r$ with $p-r$ doubles the sum over $r \in \{1, \dots, (p-1)/2\}$.
2. **Coset partitioning & Taylor truncation:** Writing $x = [r](1+p)^j \bmod pd = a + bd$ ($0 < a < d$, $0 \le b < p$), for any odd prime $p \ge 3$ and $n \ge 2$, $(1+p)^h \equiv 1 + d \pmod{pd}$ because $v_p(\binom{p^{n-1}}{k}p^k) = n - 1 + k - v_p(k) \ge n + 1$ for all $k \ge 2$. Hence $a + td \equiv x(1+p)^{m_t h} \pmod{pd}$ with $m_t \equiv (t-b)a^{-1} \pmod p$, and $J(t) = j + m_t h \in [0, d)$ has no wraparound. Expanding $\binom{j+m_t h}{2} = \binom{j}{2} + h m_t(j - \tfrac{1}{2}) + \tfrac{1}{2}m_t^2 h^2$: since $p$ is odd and $h^2 = p^{2n-2}$ is divisible by $d = p^n$ for all $n \ge 2$, the quadratic error vanishes identically mod $d$.
3. **$T_p$ ($a_p = 0$) collapse & lift-carry term:** Since $T_p(\{\infty, a/d\}) = 0$, $\sum_{t=0}^{p-1} V_t = -s(a/h) = -v$ holds **exactly in $\mathbf{Z}$**, yielding $\sum_t (t-b) V_t \equiv W(a) + bv \pmod p$ and
   $$S_{n,2} \equiv 2 \sum_{r, j} \left[ -\binom{j}{2} v + h\left(j - \frac{1}{2}\right) a^{-1}\big(W(a) + bv\big) \right] \pmod{d}.$$
   Every sign, factor of $2$, and `(p+1)//2` representation of $1/2 \pmod p$ in `rows.py` is exact.
4. **Hecke-row fractional linear formula for $W(a)$:** For prime level $N$, the cosets $v_y = \begin{pmatrix}0 & -1 \\ 1 & y\end{pmatrix}$ ($0 \le y < N$) and $v_N = I$ satisfy $M_k = \gamma_k v_y$ with $\gamma_k = \begin{pmatrix}A & U \\ C & D\end{pmatrix} \in \Gamma_0(N)$ ($\det = 1$). Checking $\delta_t \gamma_k \delta_{u(t)}^{-1} \in \Gamma_0(N)$ confirms $u(t) = (U + tD)/(A + tC) \in \mathbf{P}^1(\mathbf{F}_p)$ in both finite and $\infty$ cases (using $p \nmid N$). For $C \equiv 0 \pmod p$, $t \equiv D^{-1}(Au - U)$ gives $D^{-1}(A M_1 - U M_0)$. For $C \not\equiv 0 \pmod p$, $z = DC^{-1}$, $t_\infty = -AC^{-1}$, and $t = -AC^{-1} - C^{-2}(u-z)^{-1}$ combine with the exact $T_p$ row sum $B_y(\infty) + \sum_{u \neq z} B_y(u) = -B_y(z)$ to give $C^{-1}(A B_y(z) - C^{-1} H_y(z))$. The reflection identity $W(d-a) + W(a) - v \equiv 0 \pmod p$ also checks out identically.

#### Hidden Assumptions & Scaling Limits Flagged in `reduction.md` / `rows.py`

| # | Item | Severity | Detail & Remediation in C Port |
|---|---|---|---|
| 1 | **Prime level $N$ only** | Scope | `v_y` of size $N+1$ requires prime $N$ (valid for `389a1` and `1613`; composite squarefree $N$ requires $\mathbf{P}^1(\mathbf{Z}/N\mathbf{Z})$ of size $\psi(N)$). |
| 2 | **Parity & odd $p$** | Implicit | Requires $p$ odd (Teichmüller, $(1+p)^h \equiv 1+d$, $2 \in \mathbf{Z}_p^\times$) and even symbol ($\mathrm{star}=+1$, trivial branch). |
| 3 | **32-bit packing carry limit (`rows.py:63`)** | **Blocks scaling ($p \ge 1626$)** | `p*(p-1)^2 < 2^32` fails for **14 of the 17** supersingular primes below `49,009` (`2957` upward). Replaced by exact 62-bit NTT ($M = 29 \cdot 2^{57} + 1$) over raw signed integers $R_y(u)$ with runtime check $(p-1)\sum |R_y(u)| < M/2$ (valid past $p = 10^6$). |
| 4 | **$O(Np^2)$ dense Cauchy check (`rows.py:74`)** | **Blocks scaling (OOM)** | Builds a $p \times p$ `int64` matrix (~16.3 GB at $p = 45{,}161$). Replaced by 16 direct $\mathbf{F}_p$ dot-product pole checks per row (6,240 poles/prime; full 41,730 poles verified at $p = 107$). |
| 5 | **64-bit overflows in `rows.py` at large $p$/$n$** | **Correctness bug at large $p$** | (a) `x*(p+1) % (p*d)` overflows `int64` for $p > 55{,}108$ at $n=2$ and $p > 6{,}100$ at $n=3$; (b) `2*ia*main2` overflows `int64` at $p > 55{,}108$ ($n=2$); (c) `q0` accumulator overflows `int64` at $p > 5{,}397$ ($n=3$) or $p > 420$ ($n=4$); (d) `weighted` accumulates $p^3$ terms. All eliminated in `ss_hecke_engine.c` via Barrett reduction, division-free base-$p$ stepping, `i128` class accumulators, and `__uint128_t` + freestanding `divq`. |
| 6 | **Provenance metadata mismatch** | Cosmetic | Commit `262d338` is on `gpt-track` (GPT-6.3 Astra), while its ledger entry (`ledger_queue/2026-12-11_codex_supersingular_389a1.json`) records `"agent": "codex"`. |

---

### 1.2 Audit of `proofs.md` (Signed Normalization & $\mathrm{Sha}[p^\infty] = 0$ Deduction)

Every logical link in `proofs.md` was verified against primary references and our prior audit (`synthesis/ss_389a_theory_claude_audit.md`):

1. **Galois Surjectivity (`proofs.md` §1):** Astra's proof via the full upper unipotent subgroup $\begin{pmatrix}1 & \mathbf{Z}_p \\ 0 & 1\end{pmatrix} \subset \rho_{E,p}(I_{389})$ (Tate parameter $v_{389}(q_E) = -v_{389}(j) = 1$, $p \neq 389$) conjugated by any good Frobenius $\mathrm{Frob}_q$ ($q \neq 389, p$) with $\left(\frac{a_q^2 - 4q}{p}\right) = -1$ produces transverse primitive lines over $\mathbf{Z}_p$ and hence both full elementary unipotent subgroups, which generate $\mathrm{SL}_2(\mathbf{Z}_p)$ directly over $\mathbf{Z}_p$ without invoking Serre's IV-23 Lemma 3! Surjectivity of $\det = \chi_{\mathrm{cyc}}$ gives $\rho_{E,p}(G_\mathbf{Q}) = \mathrm{GL}_2(\mathbf{Z}_p)$ and $\rho_{E,p}(G_{\mathbf{Q}(\mu_{p^\infty})}) = \mathrm{SL}_2(\mathbf{Z}_p)$, directly discharging Kato (2004) Thm. 12.5(4) hypothesis `(12.5.2)` (while good reduction at $p$ excludes `(12.5.1)`).
2. **Manin-Symbol Integrality & Period Normalization (`proofs.md` §1):** Semistability ($N = 389$ prime, isogeny class size 1) gives $|c_E| = 1$ by Česnavičius (2018, Thm. 1.2) — and $p \nmid c_E$ independently by Mazur (1978, Cor. 4.1) for all odd $p \neq 389$. Rationality of cusps + trivial torsion + rectangular lattice ($\Delta = 389 > 0$) + connected kernel of optimal quotient yield integral primitive Manin values ($\mathrm{content} = 1$, $\mathrm{denom} = 1$). The joint $(T_2 + 2, \mathrm{star} - 1)$ eigenspace has codimension 1 ($\mathrm{dim}=65$, $\mathrm{rank}=64$), and the rational Taylor tail bound on $L(E_5, 1) > 8.696 > 0$ (using $|a_n| \le d(n)\sqrt{n} \le 2n$) rigorously pins the global sign against the Birch twist sum $+8$ without relying on floating-point rounding. Pollack's full real period $\Omega_E^+ = c_\infty \Omega_0 = 2\Omega_0$ sets $\lambda(x) = s(x)/2$ ($2 \in \mathbf{Z}_p^\times$).
3. **Exact Vanishing $c_0^\pm = c_1^\pm = 0$ & Finite-Layer Congruence (`proofs.md` §2):** Checked Pollack (2003) Lemma 4.1, Thms. 5.1, 5.6, 5.13. Since $s(0) = 0$ proves $L(E,1) = 0$ unconditionally, $c_0^+ = (p-1)\lambda(0) = 0$ and $c_0^- = 2\lambda(0) = 0$. Because $w(E) = +1$ and $\log_p^\pm((1+T)^{-1}-1) = +(1+T)^{e^\pm}\log_p^\pm(T)$ has sign $+1$, comparing linear terms gives $2c_1^\pm = b^\pm c_0^\pm = 0$, so $c_1^\pm = 0$ **exactly in $\mathbf{Z}_p$** for all odd supersingular $p$. The Weierstrass division congruence $\theta_n \equiv (-1)^{1+\lfloor n/2\rfloor} D_n^\pm L_p^\pm \pmod{\omega_n}$ and $[T^k]\omega_n \equiv 0 \pmod{p^n}$ for $k \le 2$ (using $p$ odd) cleanly establish $c_2^{\mathrm{sign}(n)} \equiv (-1)^{1+\lfloor n/2\rfloor} S_{n,2}/(2 p^{\lfloor n/2\rfloor}) \pmod{p^{\lceil n/2\rceil}}$.
4. **Determinant Lemma — Sufficiency of a Single Nonzero $c_2^\pm \bmod p^2$ (`proofs.md` §3):**
   - **Published inputs (no Wan / no preprints):** Sprung (2012, *J. Number Theory* 132, Thms. 7.14, 7.16 & Rem. 6.16 — pairing Pollack $(+,-)$ with Sprung $(\sharp,\flat)$ and Kobayashi $(-,+)$) + Kato (2004, Thm. 12.5(4)) give integral divisibility $f = \mathrm{char}_\Lambda(X^\bullet) \mid L_p^\bullet$ in $\Lambda$ on the trivial branch ($\eta = 1$, so no exceptional sharp factor). B. D. Kim (2013, *J. Aust. Math. Soc.* 95, Thm. 1.1) excludes nonzero finite $\Lambda$-submodules of $X^\bullet$ (its splitting/ramification hypotheses hold trivially over $\mathbf{Q}_\infty/\mathbf{Q}$ for both signs). Iovita–Pollack (2006, Thm. 6.8, following Kobayashi Thm. 9.3) gives injective control with finite cokernel, and at level $0$, $[E(\mathbf{Q}_p):E^\pm(\mathbf{Q}_p)] = p+1$ is prime to $p$, so $\mathrm{Sel}^\pm_{p^\infty}(E/\mathbf{Q}) = \mathrm{Sel}_{p^\infty}(E/\mathbf{Q})$.
   - **Algebraic deduction:** No finite submodule $\implies \mathrm{depth}_{\mathfrak{m}}(X) \ge 1 \implies \mathrm{pd}_\Lambda(X) = 1$ (Auslander–Buchsbaum over 2D regular local ring $\Lambda$) $\implies$ square presentation $0 \to \Lambda^r \xrightarrow{M(T)} \Lambda^r \to X \to 0$ with $\det M(T) = u \cdot f$. Putting $M(0)$ in Smith normal form $\mathrm{diag}(d_1,\dots,d_k,0,\dots,0)$ over $\mathbf{Z}_p$: rank $E(\mathbf{Q}) = 2$ gives $r - k \ge 2$, while $T^{r-k} \mid f \mid L_p^\bullet$ with $\mathrm{ord}_T(L_p^\bullet) = 2$ forces $r - k = 2$ and $\mathrm{ord}_T(f) = 2$. Factoring $T$ from the bottom two rows gives the block-lower-triangular evaluation $[T^2]f = (\prod_{i=1}^k d_i)\det E(0)$, whence $\mathrm{length}_{\mathbf{Z}_p}((X/TX)_{\mathrm{tors}}) = \sum_{i=1}^k v_p(d_i) \le v_p([T^2]f) \le v_p(c_2^\bullet)$. Because $\mathrm{rank}_{\mathbf{Z}_p}(X/TX) = 2$, the composite surjection $X/TX \twoheadrightarrow \mathrm{Sel}_{p^\infty}^\vee \twoheadrightarrow \mathbf{Z}_p^2$ restricts to an isomorphism on the free part, so $(X/TX)_{\mathrm{tors}}$ maps **surjectively** onto $\mathrm{Sha}(E/\mathbf{Q})[p^\infty]^\vee$. This proves **finiteness** of $\mathrm{Sha}(E/\mathbf{Q})[p^\infty]$ *prior* to invoking the alternating nondegenerate Cassels–Tate pairing (Poonen–Stoll 1999), which forces $v_p\#\mathrm{Sha}(E/\mathbf{Q})[p^\infty]$ to be **even**.
   - **Conclusion:** Any $c_2^\bullet \not\equiv 0 \pmod{p^2}$ gives $v_p\#\mathrm{Sha}[p^\infty] \le 1$ and even $\implies \mathrm{Sha}(E/\mathbf{Q})[p^\infty] = 0$. Note Astra's accurate scope caveat: when $v_p(c_2^\bullet) = 1$, $\mathrm{Sha}[p^\infty]=0$ holds, whereas $\mu^\bullet = 0$, $\lambda^\bullet = 2$, and the full signed IMC $(f)=(L_p^\bullet)$ require a unit $v_p(c_2^\bullet) = 0$ (as holds for all 18 primes certified below).

### 1.3 Clean-Room Re-Verification of `p = 107` and `(1613, 5)`

1. **PARI/GP 2.19.1 clean-room check:** Independently ran `msfromell(ellinit([0,1,1,-2,0]), 1)`: confirmed `dim=65`, `rank(T2+2)=63`, `rank_joint=64`, 390 Manin values (`denom=1`, `content=1`, `min=-2`, `max=2`, SHA-256 `7818fa8bae6a12bb...`, identical to Astra's `TABLE 389`), `twist D=5` symbol `+8` matching $\sqrt{5}L(E_5,1)/\Omega_0 = 8.000\dots$ (`diff = 0.E-75`), and direct GP layers `n=0` (`0`), `n=1` (`S2=86`, `connected=21`, `full=64`, `10 ms`), `n=2` (`S2=8132`, `connected=76`, `full=38`, `1343 ms`), plus PARI `ellpadicregulator` diagnostic prediction `[1669, 8491] mod 107^2`.
2. **Parallel C engine (`ss_hecke_engine.c`) bit-for-bit verification (`audit_p107_and_1613.json`):**
   - Verified all **41,730/41,730** Cauchy poles on `389a1/107` (`5.265 ms` vs Astra's `9.994 ms`, **1.90× faster**), 62/62 packets + reflections at each of $n=2,3,4$, direct-vs-compressed exact agreement at $n=1,2,3$, and bit-for-bit agreement with Astra's `rows.json` on all 4 layers of `389a1/107` and all 4 layers of `(1613, 5)`:

| Layer $n$ | Sign | Paths (compressed) | Astra Numba (`rows.json`) | Gemini Parallel C (`--workers 8`) | Speedup | `connected` | `full` (mod $Q$) |
|---:|:---:|---:|---:|---:|---:|---:|---:|
| Setup | — | 390 × 107 | `9.994 ms` | `5.265 ms` | **1.90×** | — | — |
| $n=1$ | $+$ | 5,671 | `1.974 ms` (direct) | `2.687 ms` (incl. thread dispatch) | — | 21 | **64** (mod 107) |
| $n=2$ | $-$ | 5,671 | `0.972 ms` | `3.080 ms` (incl. thread dispatch) | — | 76 | **38** (mod 107) |
| $n=3$ | $+$ | 606,797 | `23.288 ms` | `15.513 ms` | **1.50×** | 3,338 | **1,669** (mod $107^2$) |
| $n=4$ | $-$ | 64,927,279 | `2,852.871 ms` (`+49.96 ms` parent) | `1,830.824 ms` (`+5.62 ms` parent) | **1.56×** (parent **8.89×**) | 5,533 | **8,491** (mod $107^2$) |

---

## 2. Enumeration of Supersingular Primes of `389a1` and Resource Scaling

Exhaustive PARI/GP `ellap(ellinit("389a1"), p) == 0` over $5 \le p \le 1{,}000{,}000$ (`p != 389`) yields exactly **72** good supersingular primes:
- **Below the paper's bound `49,009` (`Cor. cor:range`):** **17 primes**:
  `107, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101, 28591, 30671, 30869, 31799, 34781, 36263, 45161`
  *(Previously certified for $c_2^+ \bmod p$ only; `107` was the only prime with $c_2^- \bmod p$ or mod $p^2$. All 17 are now certified below for **both** signs.)*
- **Open supersingular primes in `[49,009, 100,000]`:** **11 primes**:
  `58631` *(certified below!)*, `61751, 62801, 65003, 66571, 66851, 75431, 79979, 88651, 90227, 94343`.
- **In `(100,000, 200,000]`:** **12 primes**:
  `100333, 132439, 136709, 137453, 137947, 139487, 150193, 161807, 164599, 179849, 194683, 198859`.

Every single supersingular prime $p \le 200{,}000$ has an immediate Galois surjectivity witness $q \in \{2, 3, 5, 7\}$ (`disc ∈ {-4, -8, -11, -3}`).

### Calibrated Runtime & Memory Estimates for Remaining Primes in `(58,631, 100,000]` (`--workers 8`)

Calibrated from measured throughput at `p = 58,631` (`n=1`: `108.2M` paths/s; compressed `n=2`: `7.20M` weighted paths/s DRAM-bound on `174.5 MB` `BH` table; 62-bit NTT setup: `1.24 s`):

| Prime $p$ | Witness $q$ ($\Delta_q$) | `BH` RAM | Est. `n=1` ($c_2^+ \bmod p$) | Est. `n=2` ($c_2^- \bmod p$) | Est. `n=3` ($c_2^+ \bmod p^2$) |
|---:|---|---:|---:|---:|---:|
| `61,751` | $q=2$ ($-4$) | `183.7 MB` | `17.6 s` | `4.4 min` | ~189 days |
| `62,801` | $q=5$ ($-11$) | `186.9 MB` | `18.2 s` | `4.6 min` | ~199 days |
| `65,003` | $q=2$ ($-4$) | `193.4 MB` | `19.5 s` | `4.9 min` | ~221 days |
| `66,571` | $q=2$ ($-4$) | `198.1 MB` | `20.5 s` | `5.1 min` | ~237 days |
| `66,851` | $q=2$ ($-4$) | `198.9 MB` | `20.7 s` | `5.2 min` | ~240 days |
| `75,431` | $q=2$ ($-4$) | `224.4 MB` | `26.3 s` | `6.6 min` | ~345 days |
| `79,979` | $q=2$ ($-4$) | `238.0 MB` | `29.6 s` | `7.4 min` | ~411 days |
| `88,651` | $q=2$ ($-4$) | `263.8 MB` | `36.3 s` | `9.1 min` | ~560 days |
| `90,227` | $q=2$ ($-4$) | `268.5 MB` | `37.6 s` | `9.4 min` | ~590 days |
| `94,343` | $q=2$ ($-4$) | `280.7 MB` | `41.1 s` | `10.3 min` | ~675 days |

*(Total to close all 10 remaining supersingular primes below `100,000`: **`~4.5 min`** for $\theta_1$ alone [certifying $\mathrm{Sha}[p^\infty] = 0$ + sharp IMC], or **`~67 min`** for full dual-sign $\theta_1 + \theta_2$; no single prime exceeds `11 min`. Full 72-prime table in [`census_ss_primes_389a1.json`](gemini_results/census_ss_primes_389a1.json).)*

---

## 3. Certified Supersingular Primes of `389a1` (`107` through `94,343`, 28/28 Both Signs — Complete $\le 10^5$)

All 28 primes below passed: (i) exact 390/390 $T_p$ ($a_p = 0$) integer row-sum zero checks, (ii) 6,240 direct $\mathbf{F}_p$ Cauchy pole spot-checks (41,730 at `107`), (iii) 16 exact packet-mass, first-moment, and reflection checks (62 at `107`), (iv) exact $S_0 = 0$ and $S_1 \equiv 0 \pmod{p^n}$, (v) explicit Galois surjectivity witness $\rho_{E,p}(G_\mathbf{Q}) = \mathrm{GL}_2(\mathbf{Z}_p)$, and (vi) **100% exact match** to the independent PARI/Cartier $p$-adic regulator BSD diagnostic.

Every prime certifies **$\mathrm{Sha}(389\mathrm{a}1/\mathbf{Q})[p^\infty] = 0$**, **$\mu^+ = \mu^- = 0$**, **$\lambda^+ = \lambda^- = 2$**, and **both signed Iwasawa main conjectures** ($\mathrm{char}_\Lambda(X^\sharp) = (T^2) = (L_p^+)$ and $\mathrm{char}_\Lambda(X^\flat) = (T^2) = (L_p^-)$):

| $p$ | $c_2^+ \bmod p$ | $c_2^+ \bmod p^2$ | $c_2^- \bmod p$ | $c_2^- \bmod p^2$ | Witness $q$ | NTT setup | `n=1` | `n=2` walk | Total wall | Receipt SHA-256 (prefix) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---|
| `107` | **64** | **1,669** | **38** | **8,491** | $q=2$ ($-4$) | `4.1 ms` | `4.5 ms` | `4.8 ms` | `2.49 s` *(incl. $n=3,4$)* | `d66f9984dcde6a84` |
| `599` | **28** | **303,721** | **360** | — | $q=2$ ($-4$) | `14.9 ms` | `5.6 ms` | `6.2 ms` | `3.95 s` *(incl. $n=3$)* | `08477e4bd22875e7` |
| `1,049` | **948** | **380,686** | **963** | — | $q=7$ ($-3$) | `32.4 ms` | `7.1 ms` | `16.6 ms` | `23.89 s` *(incl. $n=3$)* | `e1f1e96d74569cc9` |
| `2,957` | **2,752** | — | **1,108** | — | $q=3$ ($-8$) | `67.8 ms` | `40.7 ms` | `145.9 ms` | `0.26 s` | `8cbfaa5363e8edb4` |
| `6,661` | **1,833** | — | **3,700** | — | $q=3$ ($-8$) | `151.7 ms` | `209.8 ms` | `1.11 s` | `1.50 s` | `92d2d4246f1b8a15` |
| `8,263` | **5,896** | — | **5,374** | — | $q=2$ ($-4$) | `285.9 ms` | `332.2 ms` | `2.13 s` | `2.77 s` | `bd00fa3dd37ac639` |
| `9,397` | **3,302** | — | **2,997** | — | $q=3$ ($-8$) | `298.0 ms` | `430.2 ms` | `2.44 s` | `3.19 s` | `476b41084a2d3cc7` |
| `9,551` | **1,129** | — | **1,065** | — | $q=2$ ($-4$) | `293.9 ms` | `436.7 ms` | `2.54 s` | `3.29 s` | `fb74083ff007fdd6` |
| `14,633` | **11,553** | — | **2,610** | — | $q=7$ ($-3$) | `344.6 ms` | `1.08 s` | `9.72 s` | `11.18 s` | `55e9ee2a608129d1` |
| `15,101` | **2,221** | — | **5,146** | — | $q=3$ ($-8$) | `341.1 ms` | `1.15 s` | `11.38 s` | `12.92 s` | `83efce1a1b0f6f5b` |
| `28,591` | **8,386** | — | **16,050** | — | $q=2$ ($-4$) | `702.4 ms` | `4.32 s` | `55.78 s` | `60.88 s` | `69e6059f2621626e` |
| `30,671` | **1,535** | — | **9,769** | — | $q=2$ ($-4$) | `717.2 ms` | `4.97 s` | `67.36 s` | `73.14 s` | `8fafebe8c5186017` |
| `30,869` | **4,552** | — | **20,498** | — | $q=3$ ($-8$) | `1.34 s` | `9.10 s` | `89.70 s` | `100.33 s` | `51e94c9d039a8434` |
| `31,799` | **14,437** | — | **707** | — | $q=2$ ($-4$) | `1.38 s` | `10.41 s` | `78.48 s` | `90.46 s` | `d234eace46838934` |
| `34,781` | **13,470** | — | **22,958** | — | $q=3$ ($-8$) | `1.06 s` | `5.64 s` | `92.44 s` | `99.24 s` | `5b19c5c4e7e4256d` |
| `36,263` | **25,798** | — | **5,429** | — | $q=2$ ($-4$) | `2.49 s` | `13.87 s` | `131.95 s` | `148.52 s` | `65ff055a8f894886` |
| `45,161` | **1,457** | — | **30,461** | — | $q=5$ ($-11$) | `2.60 s` | `21.77 s` | `162.01 s` | `186.63 s` | `9ba7c013931bfad5` |
| **`58,631`** *(new, $>49{,}009$)* | **53,123** | — | **58,469** | — | $q=2$ ($-4$) | `1.24 s` | `15.89 s` | `238.60 s` | `255.89 s` | `806a3d5dc1e30d53` |
| **`61,751`** *(new, $>49{,}009$)* | **54,151** | — | **18,738** | — | $q=2$ ($-4$) | `2.93 s` | `41.08 s` | `423.44 s` | `467.81 s` | `5c0db7e0d62a15bb` |
| **`62,801`** *(new, $>49{,}009$)* | **11,242** | — | **16,768** | — | $q=5$ ($-11$) | `2.97 s` | `42.18 s` | `444.94 s` | `490.46 s` | `5aa6ad83312f55d4` |
| **`65,003`** *(new, $>49{,}009$)* | **12,703** | — | **26,735** | — | $q=2$ ($-4$) | `2.88 s` | `45.37 s` | `479.01 s` | `527.64 s` | `c8a6832f84a79071` |
| **`66,571`** *(new, $>49{,}009$)* | **64,187** | — | **15,007** | — | $q=2$ ($-4$) | `5.32 s` | `45.57 s` | `510.53 s` | `561.77 s` | `2711cb0b5b6f4534` |
| **`66,851`** *(new, $>49{,}009$)* | **52,040** | — | **37,148** | — | $q=2$ ($-4$) | `5.23 s` | `47.07 s` | `456.45 s` | `509.15 s` | `6703019ae7ec5a39` |
| **`75,431`** *(new, $>49{,}009$)* | **19,944** | — | **36,184** | — | $q=2$ ($-4$) | `2.86 s` | `32.26 s` | `659.60 s` | `694.94 s` | `32dcfc4450d04706` |
| **`79,979`** *(new, $>49{,}009$)* | **46,422** | — | **34,217** | — | $q=2$ ($-4$) | `2.84 s` | `32.59 s` | `547.18 s` | `582.84 s` | `32bb073098ded7cb` |
| **`88,651`** *(new, $>49{,}009$)* | **20,850** | — | **56,427** | — | $q=2$ ($-4$) | `2.38 s` | `37.88 s` | `593.33 s` | `633.85 s` | `ea19c33d36b99248` |
| **`90,227`** *(new, $>49{,}009$)* | **62,841** | — | **8,259** | — | $q=2$ ($-4$) | `2.36 s` | `39.60 s` | `676.73 s` | `718.95 s` | `732196507ee9d402` |
| **`94,343`** *(new, $>49{,}009$)* | **18,278** | — | **74,224** | — | $q=2$ ($-4$) | `2.35 s` | `43.43 s` | `779.26 s` | `825.30 s` | `7919935ccc32859f` |

- **Master 28-prime summary SHA-256:** `86a9e7f88e14256923727405b7e175d7728bae87409d45fee33efd37f8e0e73b` ([`summary_certificates.json`](gemini_results/summary_certificates.json))
- **Manin table SHA-256:** `7818fa8bae6a12bb9dd6dfc26bb193d6eb3b374dcdf95e4006fe0094dad0fc00`
- **Total compute time:** `6,012.70 s` (`1h 40m 13s`) for the 10-prime `(58,631, 100,000]` completion batch; `7,093.23 s` (`1h 58m 13s`) across all 28/28 supersingular primes $\le 10^5$.

---

## 4. Exploratory Observations (70/30 Rule)

1. **Universal necessity of the lift-carry term (`b * v`) at layer $n = 2$:** Across all **28/28** supersingular primes (`107`–`94,343`), both `weighted2_mod_p` and `carry2_mod_p` are nonzero and appear uniformly distributed in $\mathbf{F}_p^\times$ (for instance at `p = 94,343`, `weighted2 = 86,881`, `carry2 = 61,567`, sum `54,105` connected $\mapsto 74,224$ full). This confirms Astra's $p=107$ finding is structural at every prime.
2. **Cache-regime transition & 64→32-bit transition:** While `BH` fits in L3 cache ($p \le 9{,}551$, `BH <= 28.4 MB`), the 8-thread C engine sustains `20–35M` weighted paths/s (`n=3` at `1049`: `24.2M` paths/s; `n=4` at `107`: `35.5M` paths/s). Once `BH` exceeds L3 (`p >= 28,591`, `BH = 85–281 MB`), compressed `n=2` stabilizes at `5.7–7.2M` weighted paths/s (DRAM latency bound) while the 62-bit NTT setup remains `2.3–5.3 s` (< 1% of runtime), and the $p^2 > 2^{32}$ boundary (`p = 66,571` onward) transitions seamlessly.
3. **Next frontier (`> 10^5`):** The next 12 supersingular primes of `389a1` lie in `(100,000, 200,000]` starting at `p = 100,333` (`313 MB` `BH` table, ~`46 s` for `n=1`, ~`12–15 min` for `n=2`).
