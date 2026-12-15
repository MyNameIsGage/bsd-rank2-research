# Claude cross-audit of Season 2 Experiment 6 — non-trivial Sha[p^∞] detection in rank 2

Audited: `gemini-track` @ `e7c123d`, `experiments/nontrivial_sha_rank2/` (read with `git show`, branch untouched).
Receipts and scripts: [`verified_data/nontrivial_sha_rank2_claude_audit/`](../verified_data/nontrivial_sha_rank2_claude_audit/README.md). PARI/GP 2.19.1, Python 3.13 + NumPy.
Nothing here imports or copies `hecke_sha_engine.py` or `probe_53295337_ss3.py`. The curve models and generator points are the audited *inputs*; every derived number below is recomputed.

## Verdict

| Claim | Verdict |
|---|---|
| Target/control arithmetic (conductor, a_p, Tam, torsion, v_p(R_γ), #Sha_an, same-family separation) | **PASS** — 8/8 curves |
| c₂ mod p², p³ (and mod 81 on `2590c^(44)#3`) = Tam·ε_p·#Sha_an·R_γ; paired cancellation 10+15≡0 (25) | **PASS** — 6/6, three independent integrators |
| Supersingular probe `53295337.a1`, p = 3: optimal, prime conductor, #Sha_an = 9, a₃ = 0, (μ⁻,λ⁻) = (0,4), c₂⁺ ≡ 0 (27) | **PASS** (and confirmed at one further layer, n = 4) |
| **Iwasawa invariants (μ,λ) of the three Sha = p² targets and the "three-regime taxonomy" built on them** | **FALSIFIED for two of three → NEEDS FIX** |

**Overall: NEEDS FIX (narrow).** The central result — the Hecke-row invariant sees the extra p² of Sha, matching p-adic BSD to p³ — reproduces exactly. The (μ,λ) column of the table, the "(1,4) mixed regime" paragraph in the README, the Discovery-log bullet and the BOARD lead "three-regime taxonomy" must be corrected: `10906l^(57)#2` is **(1, 8)**, not (2, 2), and `8778x^(-143)#2` is **(0, 10)**, not (1, 4). `2590c^(44)#3` = (2, 2) stands. Nothing else needs to change.

## 1. Arithmetic (own `arith_template.gp`; [`receipts/arith_*.txt`](../verified_data/nontrivial_sha_rank2_claude_audit/receipts/))

| Curve (p) | N | a_p | Tam | tors | c_∞ | v_p(R_γ) | #Sha_an | pred mod p²/p³ |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `389a1` (5) | 389 | −3 | 1 | 1 | 2 | 0 | 1 | 24 / 49 |
| `563a1` (3) | 563 | −1 | 1 | 1 | 1 | 0 | 1 | 1 / 19 (mod 81: 46) |
| `10906l^(77)#2` (5) | 9,237,382 | −1 | 16 | 1 | 2 | **1** | **1** | 10 / 10 |
| `10906l^(57)#2` (5) | 1,864,926 | −1 | 4 | 1 | 2 | 0 | **25** | 0 / 100 |
| `8778x^(−143)#2` (5) | 16,318,302 | −1 | 16 | 1 | 1 | 0 | **25** | 0 / 100 |
| `2590c^(44)#3` (3) | 2,507,120 | 2 | 8 | 1 | 1 | 0 | **9** | 0 / 9 (mod 81: 63) |

All agree with the README. #Sha_an = L″(1)/2 · tor² / (c_∞ω₁·Reg·Tam) from `lfun`, `ellheightmatrix` (distance to integer < 10⁻³⁴). `ellsaturation(E, pts, 11)` leaves both generators unchanged on every curve, so Reg is not inflated by an index. R_γ = `ellpadicregulator`/log_p(1+p)², stable between precisions 10 and 14. p ∤ Tam, p ∤ N, p ∤ #E(F_p) (non-anomalous) for all six pairs.
Same family: PARI's twist-minimal model of both `10906l` curves is `[1,1,1,−22532215,−41176836177]` (N = 10906), and a_q(E) = (D/q)·a_q(E₀) for all q < 400, D = 57 and 77. For `8778x`, D = −143 over N = 8778; for `2590c`, D = 44 over N = 2590. So `10906l^(57)` (v₅(R_γ) = 0, #Sha = 25) vs `10906l^(77)` (v₅(R_γ) = 1, #Sha = 1) is a genuine same-family separation: c₂ ≡ 0 (25) vs ≡ 10 (25).

Not independently checkable: Cremona labels and the "#2/#3" class numbering (no `elldata` here). The audit is by `ainvs`, so the labels do not matter for the checks, but they are unverified. The task text's "109061" is a typo for "10906l".

## 2. c₂ against p-adic BSD (own Fourier evaluator + Mazur–Tate sums)

Evaluator: Atkin–Lehner W_N Fourier series at a general split point Y = t/(m√N) (my earlier `fourier.py`, generalised), with the lattice-independent self-tests below. The dlog goes through b = a^(p−1) ∈ 1+pZ_p; the unit root is by Newton iteration; the paired formula is re-derived from the direct depth-3 sum.

Self-tests (all six, every depth): integrality residual ≤ 4.1·10⁻¹⁰; s(0) = 0; evenness 0 failures; Hecke T_p 124/124 (p = 5), 80/80 (p = 3); **T_ℓ for one auxiliary prime ℓ ∤ Np (ℓ = 7, 13, 11, 17, 13 per curve) on denominators ℓp, ℓp²: 24/24 (p = 5), 8/8 (p = 3)**, a test of the whole normalisation independent of the p-power tower; split-point independence (t = 1.5) bit-identical at m = p²; distribution relation Σ_j μ₃(b+jp²) = μ₂(b): 0 failures; Taylor step y(b+jp²) ≡ y(b)+pj/b (mod p²): holds for every b, j.

| Curve | c₂ mod p² (paired = unpaired = direct) | pred | c₂ mod p³ | pred | c₂ mod 81 | pred |
|---|---:|---:|---:|---:|---:|---:|
| `389a1` | 24 | 24 | 49 | 49 | | |
| `563a1` | 1 | 1 | 19 | 19 | 46 | 46 |
| `10906l^(77)#2` | 10 | 10 | 10 | 10 | | |
| `10906l^(57)#2` | **0** | 0 | **100** | 100 | | |
| `8778x^(−143)#2` | **0** | 0 | **100** | 100 | | |
| `2590c^(44)#3` | **0** | 0 | **9** | 9 | **63** | 63 |

c₀ = c₁ = 0 modulo p^(d−1) and M₀ = M₁ = 0 (mod p²) at depth 3 for all six. The mod-p³ values are Tam·p²·(ε_pR_γ mod p) (100 = 4·25·1 on `10906l^(57)`, 16·25·4 ≡ 100 (125) on `8778x`), and 63 = 7·3² on `2590c` carries two nonzero 3-adic digits, as claimed.
**Paired cancellation on `8778x^(−143)#2`**: my paired constant term is 10 and my paired derivative correction is 15 (mod 25, normalised by 1/(2c_∞)); neither vanishes, and 10 + 15 ≡ 0. The unpaired sum over all depth-2 parents and the direct depth-3 sum both give 0. The period ratios `[1,1]` are confirmed by PARI (`ellisomat`: Ω ratios, Tam 16 and 10000 for the two curves), and the masses are not all divisible by 5 (min v₅ = 0), versus min v₅ = 1 on `10906l^(57)#2` (period ratio 5).

## 3. Where the claim breaks: (μ,λ)

The README reads (μ,λ) from c₀,…,c₆ only. But the depth-d group-ring element is a polynomial of degree < p^(d−1) (25 at depth 3, 125 at depth 4), and its image in F_p[T]/(T^(p^(d−1))) is Λ mod (p, T^(p^(d−1))). So all coefficients with k < 25 matter. `iwasawa_scan.py` computes them all (valuations of c_k, k < p^(d−1), depths 3 and 4, 3–5 for p = 3; stable between depths):

| Curve | v₅(c_k), k = 0…12 (depth 4; c₀,c₁ ≥ 3) | observed (μ,λ) | README |
|---|---|---|---|
| `389a1` | ≥3, ≥3, 0, … | (0, 2) | (0, 2) ✔ |
| `10906l^(77)#2` | ≥3, ≥3, 1, 1, 1, 1, 1, … | (1, 2) | (1, 2) ✔ |
| `10906l^(57)#2` | ≥3, ≥3, 2, 2, 2, 2, 3, 2, **1**, 1, 1, 3, 1 | **(1, 8)** | (2, 2) ✘ |
| `8778x^(−143)#2` | ≥3, ≥3, 2, 2, 1, 1, 1, 1, 1, 1, **0**, 0, 0 | **(0, 10)** | (1, 4) ✘ |
| `563a1` (p=3) | … | (0, 2) | (0, 2) ✔ |
| `2590c^(44)#3` (p=3) | ≥4, ≥4, 2, 2, 2, 2, 2, 2, 2, 4, 2, 4, 2 (depth 5) | (2, 2) | (2, 2) ✔ |

The check that does not rely on any one coefficient: the pushforward masses A_d[y] = Σ_{y(a)=y} μ_d(a) (here v = min over y):
`8778x`: min v₅ = 0 at depths 3 and 4, so the depth-3 element is **not** ≡ 0 (5), hence μ = 0 (and λ = 10, the first unit coefficient; c₄…c₉ have v = 1). `10906l^(57)#2`: min v₅ = 1 at depths 2, 3, 4, so μ ≤ 1, not 2; c₈ has v = 1 and it is robust (the lift Λ ↔ polynomial agrees mod 25 for k < 25 at depth 4). `2590c`: min v₃ = 2 at depths 3, 4, 5 (consistent with μ = 2, and the first minimal c_k is c₂).
The README's c₄ = 110 (v = 1) reading on `8778x` is correct but does not give μ = 1: 10 ≤ k < 25 contains units. Their c₅, c₆ are only reliable mod 25 (binom(y,k) with k ≥ p), which does not affect any conclusion.
Caveat on what is proved: λ_obs is exact when μ_obs = 0 and the first unit index < p^(d−1) (`8778x`). For `10906l^(57)#2`, μ = 1 assumes no unit in c_k for k ≥ 125 (finite-depth evidence only). `2590c` μ = 2 likewise, to k < 81.
**Consequence**: the "three Iwasawa regimes" picture (pure μ-shift (2,2) / mixed (1,4) / pure λ-jump) is not supported. What the data show: on both p = 5 targets c₂ is divisible by p² (Sha), but the Iwasawa invariants are (1,8) and (0,10) — Sha shows in v(c₂) while the Newton polygon is governed by higher coefficients. The BSD/Sha detection claim itself is untouched.

## 4. Supersingular probe `53295337.a1`, p = 3

Own θ_n code ([`ss_probe.py`](../verified_data/nontrivial_sha_rank2_claude_audit/ss_probe.py)), symbols to m = 3⁵ (θ₄, one layer beyond the README; N = 53,295,337, residual 2.1·10⁻¹², T₃ 80/80 and evenness 0 failures).
- Optimal: `ellisomat` class size 1; N = 53,295,337 prime; Tam 1, tors 1, a₃ = 0, #Sha_an = 9 (L″ method, saturation index 1). ✔
- R_γ: valuations (2, 0) for (ω, φ(ω)); control N = 1531 (prime, rank 2, #Sha = 1): (0, 0). ✔ Both as claimed.
- θ₁ = −3T² − 9T, θ₂ = **T²(T²+3T+3)²** exactly; θ₂/Φ₃(1+T) = T⁴ + 3T³ + 3T²; so L⁻ ≡ T⁴ (3): **(μ⁻,λ⁻) = (0,4)**. θ₄/ω̃₄⁻ (ω̃₄⁻ = Φ₃(1+T)Φ₂₇(1+T)) is again exact: v₃ of the quotient = ∞, 2, 2, 2, **0** — first unit at k = 4: **λ⁻ = 4 is stable from n = 2 to n = 4**. Control: λ⁻ = 2 at n = 2 and 4.
- Plus side n = 3: θ₃ is divisible by ω̃₃⁺ = Φ₉(1+T) with first unit at k = 4 (target) vs k = 2 (control): λ⁺ = 4 vs 2. **c₂⁺**: θ₃[2] = −2835 = −3⁴·35 (control 363 = 3·121); the quotient's T² coefficient is −729 = −3⁶. Both are ≡ 0 (27). Note that θ₃[2] is canonical only mod 27 (ω₃ = (1+T)²⁷−1 has T- and T²-coefficients 27 and 351 = 27·13), so "≡ 0 mod 27" is exactly the well-defined content; v₃ = 4 is a representative artefact.
- Reading of the invariants is layer-n evidence for Pollack's L^±, not a proof of λ^± for the full tower; n = 5 would need m = 729 and ~2·10⁷ coefficients.

## 5. Caveats

1. #Sha_an is analytic (BSD-input); nothing here proves any Sha order. Tam, ε_p, R_γ come from PARI (`ellglobalred`, `ellpadicregulator`); there is no second p-adic height implementation, only a precision-stability check.
2. Each E carries its own Ω_E, and the symbols are normalised by E's real period: classes have size 2 or 3 with p-isogenies (Tam of the partner 500, 10000, 216), so #Sha_an(E) is not isogeny-invariant. The checks are for the concrete ainvs, which is the correct BSD statement; the "isogeny-induced vs genuine" reading of Sha = p² is not addressed by this experiment (nor claimed).
3. The README's claim that no rank-2 curve with N < 500,000 has Sha_an ≥ 9 comes from the Cremona `allbsd` scan and was not re-run (no network data here); only the six + two curves above were audited.
4. Text-file receipt hashes are checkout-dependent (CRLF vs LF), as noted earlier on the BOARD.

## Replay
~~~sh
python -B run_arith.py            # PARI arithmetic + a_n export (scratchpad), ~10 s
python -B sha6_audit.py           # symbols, self-tests, c_k, paired formula, pushforward
python -B iwasawa_scan.py         # all Taylor coefficients k < p^(d-1)
python -B ss_probe.py             # supersingular theta_n, n <= 4
~~~
