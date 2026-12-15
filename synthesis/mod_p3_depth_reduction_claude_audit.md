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
