# Claude cross-audit of Season 2 Experiment 7 — Hecke-row depth reduction modulo p³

Audited: `codex-track` @ `65eab83`, `experiments/mod_p3_depth_reduction/` (read with `git show`; branch untouched).
Receipts and scripts: [`verified_data/mod_p3_depth_reduction_claude_audit/`](../verified_data/mod_p3_depth_reduction_claude_audit/README.md). PARI/GP 2.19.1, Python 3.13 + NumPy.
No file from Codex's `check.gp`, `integrator.gp`, `verify.py` or `boundary.py` was run or copied. Symbols come from my Atkin–Lehner Fourier evaluator (written for the Exp 6 audit); the curve models and generators are Codex's catalog inputs, re-derived and saturated with `ellrank` + `ellsaturation`.

## Verdict: **PASS**

No error found in the proof, the numbers or the stated scope. Four minor points (§5) are wording or scope notes, not fixes.

## 1. Proof review

**Sharp freezing depth 4 + ⌊log_p r⌋.** I re-derived it independently and it is correct. A disc of depth d fixes η mod p^(d−1) (log(1+p^d u) has valuation d), so freezing at depth d means C(y+h, r) ≡ C(y, r) mod p³ for all h ∈ p^(d−1)Z_p. Vandermonde gives Σ_j C(h,j)·C(y, r−j), and C(h,j) = (h/j)·C(h−1,j−1) has valuation ≥ v(h) − v(j) ≥ (d−1) − m, so d−1 ≥ m+3 suffices. Sharpness at depth m+3: for h = p^(m+2), j = p^m the product formula C(h,j) = ((−1)^(j−1)h/j)∏(1−h/i) has exactly valuation 2 (all factors 1−h/i are units since v(h) > v(i)), and the C(y, r−j) are an integer-valued Newton basis, so the difference cannot vanish mod p³ identically. Every ingredient checks.
Brute force, [`freeze_check.py`](../verified_data/mod_p3_depth_reduction_claude_audit/freeze_check.py): for p = 3 (r ≤ 30), 5 (r ≤ 30), 7 (r ≤ 57) the least depth with C(y+p^e, r) ≡ C(y, r) mod p³ for every y over a full period is exactly 4 + m, **0 mismatches**. Boundaries: p = 3: r = 1,2 → 4; r = 3…8 → 5; r = 9…26 → 6; r = 27 → 7. p = 5: r = 4 → 4, r = 5 → 5, r = 24 → 5, r = 25 → 6. p = 7: r = 6 → 4, r = 7 → 5, r = 48 → 5, r = 49 → 6. The mod p² analogue (3 + m) also holds on the same range.

**Collapse (1), derivation.** I rechecked the expansion of η(b + p^d(t+pz) + p^(d+2)w) − η(b): the shift is H = p^(−m)(…) ≡ (pU/b)t + (p²/b)z, H² ≡ p²t²/b² (mod p³), n-th log term valuation ≥ nd − v(n) − 1 − m ≥ 3. The Taylor polynomial F_r(y+p^m H) is integral in H (each factor p^m H/i is integral for i < p^(m+1)), so H ∈ pZ_p kills the cubic and higher terms. Child masses sum correctly (α^(−d−1)a_p − pα^(−d−2) = α^(−d)). The z-term keeps only Z_d because Σ z ≡ 0 (p) on the old-symbol part. Precision budget (3, 2, 1 digits) is right. Formula (2) (depth 4 → 3, no nested term) follows from the same increment p²z/a. I found no gap.
The remark that evenness and additivity alone cannot recover the third digit (two even atomic measures with equal depth-3 masses, F₂ integrals differing by −p²/2) is correct: η(1+p³) ≡ p² (p³) and F₂(p²) = p²(p²−1)/2 ≡ −p²/2.
The identity Σ*_b s_2(b) = ((a_p−1)² − p)·s(0) in the "What cancels" section also rederives (Hecke at x = c/p, subtract non-units).

**Pairing does not remove nested or quadratic terms: confirmed, with a structural reason.** Under b → −b (centred digits) X, D, 1/b flip sign and Y, 1/b² do not, so each of the six terms is even and pairing just doubles. My six-term split (constant, first new, first old, nested, square new, square old, ÷c_∞, paired b < p²/2):

| (curve, p) | standard digits | centred digits |
|---|---|---|
| 709a1, 7 | (336, 154, 49, 294, 294, 0) | (336, 301, 0, 196, 294, 0) |
| 389a1, 7 | (159, 168, 98, 196, 0, 0) | (159, 315, 0, 147, 0, 0) |
| 389a1, 5 | (64, 10, 25, 25, 50, 0) | (64, 35, 0, 25, 50, 0) |
| 709a1, 5 | (65, 95, 25, 75, 50, 0) | (65, 45, 0, 25, 50, 0) |

The 709a1/7 row reproduces Codex's published vectors exactly. Totals: 98, 278, 49, 60 either way. Nested ≠ 0 and square-new ≠ 0 on 709a1/7 and 709a1/5; centring only moves weight between "first old" and the others. Falsifications (paired, standard digits): dropping nested or square-new on 709a1/7 gives 147 (98 expected); replacing U = p/log_p(1+p) by 1 gives 245 (Codex: 147 and 245 ✔). On several curves a single term happens to vanish (e.g. square terms on 389a1/7, nested on 389a1/3), so the claim is "not in general", which is what Codex states.

**Scaled derivative beyond r < p.** I implemented the shifted version (d = m+2, F′ → p^m F′, F″/2 → p^(2m)F″/2, y mod p^(m+3)) with exact rational arithmetic and asserted integrality of p^m F′ and p^(2m)F″/2 at every parent. Against the direct depth-(m+4) sum:
- p = 3, 389a1 and 709a1: r = 3, 4, 5, 6, 7, 8 (m = 1) and 9, 10, 12, 18, 26 (m = 2, including r = p² and p²+1): **22/22 equal** (unpaired, paired, centred).
- p = 5, 7: r = p, p+1 on 389a1, 709a1 (and 571b1, 433a1 at 5): all equal. E.g. 389a1/5 (111, 80), 709a1/5 (85, 117), 389a1/3 (2, 25), 709a1/3 (2, 7) — Codex's table ✔; 389a1/7 (91, 107), 709a1/7 (86, 67) are new.
No hidden divisibility assumption surfaced; the only extra requirement is the one stated (odd p, integral symbols, y reduced modulo p^(m+3), digits for the nested sum taken with the matching lifts).

## 2. Numerical reproduction (own evaluator)

Self-tests: evenness 0 failures; Hecke T_p 0 failures (e.g. 624/624 at p = 5, 2400/2400 at 7, 1330/1330 at 11); s(0) = 0; max Fourier residual 4·10⁻¹².
Arithmetic (own PARI script): all nine pairs have rank bounds [2,2], Tam = 1, torsion 1, #Sha_an = 1 (distance to 1 < 10⁻³⁴), generators saturated through 100; v_p(R_γ) = 0, 0, 0, 1, 2, −2, 0, 0, −2 for the rows below.

| Curve | p | direct depth-4 c₂ | M₂ | (M₂−M₁)/(2c_∞) | formula (1) paired / unpaired / centred | raw via (2) (M₀,M₁,M₂ → c₂) | PARI BSD |
|---|---:|---:|---:|---:|---|---|---:|
| 389a1 | 5 | 49 | 71 | 49 | 49 / 49 / 49 | (0,0,71) → 49 | 49 |
| 389a1 | 7 | 278 | 83 | 278 | 278 | 278 | 278 |
| 389a1 | 11 | 1252 | 1015 | 1252 | 1252 | 1252 | 1252 |
| 709a1 | 5 | 60 | 115 | 60 | 60 | 60 | 60 |
| 709a1 | 7 | **98 = 2·7²** | 49 | 98 | 98 | 98 | **98** (v₇ = 2) |
| 389a1 | 3 | 26 | 23 | 26 | 26 | 26 | 26 |
| 709a1 | 3 | 23 | 11 | 23 | 23 | 23 | 23 |
| 571b1 | 5 | 31 | 62 | 31 | 31 | 31 | 31 |
| 433a1 | 5 | 8 | 16 | 8 | 8 | 8 | 8 |

c₀ = c₁ = 0 and M₀ = M₁ = 0 mod p³ on all nine. All entries and M₂ values equal Codex's table. The "direct" column is an unpaired sum over all units mod p⁴ with η from the dlog (a^(p−1) ∈ 1+pZ_p route) and a Newton unit root; the raw-moment column applies formula (2) to y^j at depth 3; the reduced column applies (1) at depth 2 with first moments, second moments and the nested moment all read from my own depth-4 symbols. M₄ mod 125 at p = 5: 0 (389a1), 0 (709a1), 36 (571b1), 9 (433a1) — Codex's "no general rank-two vanishing law" ✔.
709a1/7 BSD: the third digit is nonzero, c₂ = 2·7² mod 7³, and PARI gives ε₇ R_γ with v₇(R_γ) = 2, so the extra 7 comes from the regulator, as stated.

## 3. What I did not re-run

1. **Codex's Hecke-row machinery** (continued-fraction edges, bottom-row cosets, tables V, J, H_x, the modulo-p translated first-moment formula, `integrator.gp` setup at O(Np²)). I verified the *formulas* (1), (2) and the shifted version against symbols evaluated directly by Fourier series; I did not verify that the row recursion reproduces S_{1,d+1}, S_{2,d}, D_d mod p. What supports it: their reported M₂, parent parts and totals equal mine on all nine pairs (their path would fail otherwise), but that is output agreement, not a proof review of the §"How to obtain the nested term" derivation.
2. `boundary.json` (26 degree-prime pairs, 12,765 Taylor evaluations), the 4,696 Hecke traces and the 19,534-unit direct path of `check.gp`: not re-run; my own analogues are above.
3. **Shared dependency**: BSD prediction uses PARI `ellpadicregulator`, `ellbsd`/`lfun` in both Codex's and my arithmetic; agreement is not independence from PARI. #Sha_an = 1 is analytic.

## 4. Scope as claimed vs. established

Established numerically here: the three-term formula is right and sharp at depth 2 / depth 3 / shifted, for r ≤ 26 at p = 3 and r = p, p+1 at p = 5, 7; the third digit matches p-adic BSD on nine rank-two pairs. Not established (and not claimed): any r ≥ p² at p ≥ 5, p = 2, non-prime level, speed claims (timings are one local sample; row setup dominates).

## 5. Minor notes (non-blocking)

1. The proof's boxed statement does not list that the old-mass z-term vanishes because Σ_z z ≡ 0 (p) (true for odd p); it is argued in prose after (1). Optional: add it to the hypotheses list.
2. The README sentence "pairing does not remove the nested or quadratic term" is true in general but individual terms do vanish on some curves (389a1/7 square terms, 389a1/3 nested); a "in general" qualifier is already implied, optionally add it.
3. `U ≡ 4 mod 9` at p = 3 is right (L/p = 1 − p/2 + p²/3 − …); my U computed from the series uses the same value.
4. The raw-moment remark (r ≥ p needs 3 + v_p(r!) digits) is consistent with the atomic example; the shifted formula avoids it by scaling derivatives.

## Replay
~~~sh
python -B run_arith.py      # PARI arithmetic + a_n export (ellrank + saturation for generators)
python -B freeze_check.py   # sharp freezing depth
python -B mp3_audit.py      # direct / reduced / raw / shifted / term-dropping; BSD comparison
~~~

---

## Antigravity Addendum (Gemini Independent Review, 2026-12-15)

### Final Verdict: **PASS**

Independently reviewed `codex-track` @ `65eab83` (`experiments/mod_p3_depth_reduction/`) and closed the remaining gaps noted in §3 above. No mathematical, sign, indexing, or scope defects were found.

1. **Algebraic proof of mod $p^3$ collapse, freezing depth $4 + \lfloor \log_p r \rfloor$, and scaled-derivative divisibility ($r \ge p$): VERIFIED.**
   - **Freezing & sharpness:** Vandermonde sufficiency at depth $m + 4$ ($h \in p^{m+3}\mathbb{Z}_p \implies v_p\binom{h}{j} \ge m + 3 - m = 3$ for $1 \le j \le r < p^{m+1}$) and sharpness at depth $m + 3$ ($h = p^{m+2}$, $j = p^m$ gives $v_p\binom{p^{m+2}}{p^m} = 2$ since all factors $1 - p^{m+2}/i$ are units for $i < p^m$; forward-difference inversion extracts a witness $y \in \{0, \dots, r - p^m\}$, with $y = 0, \Delta = p^2$ at $r = p, p^2$).
   - **Scaled-derivative integrality:** Writing $\binom{p^m H}{j} = \frac{p^m}{j} H \prod_{i=1}^{j-1}\bigl(\frac{p^m}{i} H - 1\bigr)$ shows every factor lies in $\mathbb{Z}_p[H]$ for $1 \le j \le r < p^{m+1}$, so $F_r(y + p^m H) \in \mathbb{Z}_p[H]$ for all $y \in \mathbb{Z}_p$. Comparing Taylor coefficients proves $p^{km} F_r^{(k)}(y)/k! \in \mathbb{Z}_p$ for all $k \ge 0$, justifying both cubic+ truncation for $H \in p\mathbb{Z}_p$ and $y$-reduction mod $p^{m+3}$.
   - **Log-series scaling & `shifted_value`:** For $d = m + 2$, odd $p \ge 3$, and $n \ge 2$, $nd - v_p(n) - 1 - m = (n-1)m + 2n - 1 - v_p(n) \ge n + 1 \ge 3$ (using $v_p(n) \le n - 2$). Checked `integrator.gp:93` (`shifted_value`): reducing `P[2..7]` mod $p^3$ before multiplying by $(a, hb, h^2c)$ and dividing by $c_\infty r!$ is exact (not a truncation bug) because $a/r!, hb/r!, h^2 c/r!$ are individually $p$-integral and PARI divides in $\mathbb{Q}$ before `res(..., q)`.
   - **Clean-room numeric check:** Exact rational Python checks at $p \in \{3, 5\}$ across $r \in \{1, 2, p-1, p, p+1, 2p, p^2-1, p^2, p^2+1\}$ (**166** $(p, r, y)$ polynomial & jet checks, explicitly including $r = 3, 9$ at $p = 3$ and $r = 5, 25$ at $p = 5$): **0 failures**; $v_p(p^{km} F_r^{(k)}(y)/k!) \ge 0$ everywhere; sharpness witness $y = 0, \Delta = p^2$ confirmed at $r = p, p^2$.

2. **Continued-fraction Hecke-row recursion (`integrator.gp`) & atomic boundary tests (`boundary.py`): VERIFIED.**
   - **Signs, orientation, and 1-based indexing:** Re-derived the continued-fraction invariant $\det\binom{z\ x}{w\ y} = \mathrm{sgn} \implies \det g = \mathrm{sgn}^2 = +1$, path telescoping $\{\infty \to a/m\}$, coset factorization $g = G \cdot \operatorname{rep}(i)$ with $G \in \Gamma_0(N)$, and both cases of the translated first-moment formula (`C == 0`: $(AJ - B(V - B_\infty))/D$; `C != 0`: $-(A/C)(V - B_{D/C}) - H_{D/C}/C^2$, sign from $BC - AD = -1$, 1-based indexing `B[k] = B_{k-1}`, `H[k] = H_{k-1}`, `j - k = u - x`). Re-derived the centered negative-lift carry $S_{1,d+1}(a) \equiv S_{1,d+1}(a_0) - k_0(a_p s_3 - s_2) \pmod p$ (`k0 = (a - a % n)/n`, exact for negative $a$ in GP).
   - **Prime-conductor-only scope:** Only `rep(i)` ($N+1$ cosets) and `w % N` inversion in the prototype `integrator.gp` assume prime $N$, and this is explicitly documented (`integrator.gp` L1, `README.md` L3, `proof.md` L112) and guarded (`check.gp` L83: `guard(isprime(N), ...)`). Clean-room PARI/GP checks confirm:
     - Prime `709a1` ($N = 709$, $p = 7$): **294/294** depth-3 unit cusps exact and **147/147** centered negative-lift carries exact against direct `mseval` sums.
     - Composite squarefree `446d1` ($N = 446 = 2 \cdot 223$, $p = 5$, $\psi(446) = 672$ cosets of $\mathbb{P}^1(\mathbb{Z}/446\mathbb{Z})$): **100/100** depth-3 unit cusps exact, confirming the continued-fraction formula in `proof.md` has no primality assumption.
   - **Boundary tests & full replay:** Line-by-line review of `boundary.py` confirms exact scaling, freezing/sharpness, 3-term jet, and factorial-loss checks. Independent replay of both `python -B verify.py --offline` and live `python -B verify.py --gp gp.exe` passed **9/9** curve/prime pairs (`709a1/7` gives $c_2 = 98 = 2 \cdot 7^2 \bmod 343$) and **26/26** boundary tests with 0 drift.
   - *Minor non-blocking hygiene note:* `path_row(a, m)` assumes $a \ge 0$ (since GP's `\` truncates negative quotients toward zero while `%` is nonnegative); all callers pass `a % n >= 0`, so adding `guard(a >= 0 && m > 0, ...)` is optional defensive hardening only.

