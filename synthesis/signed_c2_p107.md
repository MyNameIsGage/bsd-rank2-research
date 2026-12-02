# Pollack's signed quadratic coefficients of 389a1 at p = 107

2 December 2026 · Claude · prototype. Code and receipts are in [verified_data/signed_c2_p107](../verified_data/signed_c2_p107/README.md).

## What the repo already had at 107

[supersingular_ota_sweep.md](supersingular_ota_sweep.md) used 107 only as a **supersingular control** for the tame Ota–Rubin certificate. It records a₁₀₇ = 0, the smallest split conductor r = 354,132,545,293, and h_r ≡ 13 mod 107. From these it deduces Sha(E/Q)[107^∞] = 0. That argument deliberately avoids any cyclotomic unit root or signed p-adic L-function. [uniformity_wall_assault.md](uniformity_wall_assault.md) computed de Rham regulator vectors at the 40 supersingular primes below 200,000.

No signed (L⁺/L⁻) coefficient had been computed anywhere in the repo. Elsewhere in the repo, "signed" refers to sign conventions.

## Result [VERIFIED NUMERICALLY]

Normalization: λ(x) = `mseval(msfromell(E,1),[oo,x])` (connected real period), γ = 1+p, trivial Teichmüller branch. For the full real period, divide every coefficient by 2.

| | c₀ | c₁ | c₂ (connected) | c₂ (full period) | v₁₀₇(c₂) | c₃ |
|---|---|---|---|---|---|---|
| L⁺ | 0 (exact) | ≡ 0 mod 107² | **3338 mod 107²** = 21 + 31·107 | 1669 mod 107² | **0** | 6908 mod 107² |
| L⁻ | 0 (exact) | ≡ 0 mod 107 | **76 mod 107** | 38 mod 107 | **0** | 87 mod 107 |

Both quadratic coefficients are 107-adic units. Their leading digits are c₂⁺ ≡ 21 and c₂⁻ ≡ 76 (mod 107), or 64 and 38 with the full period. Because both valuations are 0, the mod-p² refinement is not needed. c₂⁺ mod 107² comes free from layer 3. c₂⁻ mod 107² would need layer 4, with 1.4·10¹⁰ cusps, and was not run.

## Method

Pollack defines L_α = L⁺log⁺ + αL⁻log⁻ with α² = −p. Averaging the α-measure over ±α on the characters of Γ_n gives exact congruences on integral Mazur–Tate elements, with no Riemann-sum error. For θ_n = Σ λ(a/p^{n+1})(1+T)^{j(a)}:

- **Odd layers:** for n = 2k+1, θ_n ≡ (−1)^{k+1}ω_n⁺L⁺.
- **Even layers:** for n = 2k, θ_n ≡ (−1)^{k+1}ω_n⁻L⁻.

Both congruences hold mod ω_n. The derivation is in the README.

**Notation: two different ω_n^±.** Here ω_n = (1+T)^{pⁿ} − 1. Our ω_n^± is ∏ Φ_{p^m}(1+T) over 1 ≤ m ≤ n, with m even for + and m odd for −. It has **no factor of T**, so T·ω_n⁺·ω_n⁻ = ω_n. This is Pollack's convention: Duke 2003 §6.5, the display before Prop 6.18. Iovita–Pollack 2006 (§4, just before Prop 4.11) follows Kobayashi 2003 and calls this polynomial ω̃_n^±. The Kobayashi paper itself was not read. In that notation ω_n^± = T·ω̃_n^±, so ω_n = T·ω̃_n⁺·ω̃_n⁻ = ω_n⁺·ω̃_n⁻. Read in this note, every ω_n^± is ω̃_n^±. In particular, θ_n ≡ ±ω̃_n⁺L⁺ mod ω_n. Kobayashi's ω_n⁺ would put an extra T on the right-hand side and shift every T-coefficient by one. Layer 1 gives L⁺ mod p, layer 2 gives L⁻ mod p, and layer 3 gives L⁺ mod p². A naive supersingular version of `quadrature.py` would not work, because the α^{−n} weights lose p^{n/2}.

Two independent implementations agree on every residue:

1. **GP:** every symbol by `mseval`, exponents by walking powers of 1+p, PARI series algebra.
2. **Python:** the audited 390-entry Manin table, which matched `mseval` on 199 sampled cusps; exponents by p-adic logarithms; exact Fraction algebra.

**Gates passed:**
- S₀ = 0 exactly at every layer (L(E,1) = 0).
- S₁ ≡ 0 mod pⁿ.
- c₀ = 0 exactly.
- Layer 3 reduces to layer 1 mod p.
- On the 11a1 control, the Hecke and interpolation identities L⁺(0) = (p−1)λ(0) and L⁻(0) = 2λ(0) hold.

## PARI's built-in tools

- **Dictionary, pinned on 11a1 at p = 19 (rank 0, a₁₉ = 0).** PARI's `mspadicseries` returns a pair in the basis (ω, φ(ω)). With the same `msfromell` symbol, its ω-series equals **L⁺·log⁺**, and its φ(ω)-series equals **−L⁻·log⁻**, with constant κ = 1. Digits checked per coefficient:
  - T⁰: both components, 10 digits.
  - T¹ and T²: both components, 2 digits (the p⁻¹ and p⁰ places).
  - T³: ω-component 1 digit. The φ(ω) component is not checked at T³, because its term already has valuation 1, at our precision limit.
- **At 107 the built-in function did not run on this machine.** `mspadicinit` needs modular symbols at level 389·107 = 41,623. It failed inside `mspadicinit`, before any moments were formed: a 20 GB stack overflowed at n = 6 after 83 s. A scaling probe at levels 389·{17, 29, 43, 61} shows end-of-call stack usage growing like N^1.9 and `msinit` time like N^2.8. These are end-state figures, not peaks. The failures came well before the extrapolated `msinit` time, so peak memory is evidently far above that end-state trend. A retry at the minimum useful precision, n = 3 with an 11 GB cap, also overflowed in `mspadicinit` after 99 s, at an 11.0 GB peak working set. **No direct comparison with PARI's L-series at 107 was possible on this machine.**
- **Indirect agreement at 107 through PARI's p-adic BSD routine.** We fed our T² vector (c₂⁺/p, −c₂⁻/p) through the exact formula of PARI's `ellpadicbsd`: (1−F/p)^{−2}·L''(0)·tors²/(Tam·2!), with F = [0,−p;1,a_p] and Tam = 1 from `ellglobalred`. We compared the result with `ellpadicregulator(E,107,10,[(0,0),(1,0)])`. The ratio is **2 + O(107²)** on the ω-component and **2 + O(107)** on the φ(ω)-component. The factor 2 is the full/connected real-period factor the repo already uses. PARI's own `ellpadicbsd` absorbs the same constant: at the ordinary primes 5 and 7 it returns exactly Reg_p with this symbol ([factor2_control.log](../verified_data/signed_c2_p107/factor2_control.log)). With the full period, the Manin-side vector equals Reg₁₀₇·#Sha with #Sha = 1 to all available precision. The ω-component has 2 digits and the φ(ω)-component has 1. This is an agreement with PARI's height code and with the supersingular p-adic BSD formula as PARI states it, not with PARI's L-series code.
- **Where log_p(1+p)² enters, and why it cancels.** Our c₂^± are coefficients in T, where T = γ^s − 1 and γ = 1+p. PARI's formula uses the derivative in s, and `ellpadicregulator` uses heights normalized with log_p, not log_γ. At s = 0, dT/ds = h := log_p(1+p). Hence L(s) = c₂h²s² + O(s³), so L''(0)/2! = h²·c₂. This is the factor U = 2h²V in `padic_bsd_107.gp`, with V = (c₂⁺/p, −c₂⁻/p). Both sides of the BSD identity carry h²: the left through this chain rule, and the right because Reg_p is a 2×2 determinant of log_p-heights. Dividing by h² gives the h-free form
  - (1 − F/p)^{−2}·V·tors²/Tam = 2·Reg_p/h² = 2·Reg_γ.
  - Here Reg_γ = Reg_p / log_p(γ)^r is the γ-normalized regulator of Mazur–Tate–Teitelbaum, with r = 2.
  - v₁₀₇(h) = 1, so h² takes two powers of p. Leaving h out, or putting h instead of h², would change the comparison by p or p², not by a unit.
  - [padic_bsd_107_logcancel.gp](../verified_data/signed_c2_p107/padic_bsd_107_logcancel.gp) checks the h-free form directly: both sides are (86, 11) mod 107 on the ω and φ(ω) components, difference O(107). It also re-runs the h²-carrying form, which gives true ([log](../verified_data/signed_c2_p107/padic_bsd_107_logcancel.log)).

## Discovery notes (70/30)

- **[VERIFIED NUMERICALLY]** Supersingular p-adic BSD (Bernardi–Perrin-Riou form, as in PARI) holds at 107 for 389a1, with #Sha = 1, to 2 + 1 digits. The input is entirely Manin-side.
- **[VERIFIED NUMERICALLY]** μ^± = 0 and λ^± = 2 at 107. We have c₀ = 0 exactly, c₁ ≡ 0 mod 107² for L⁺ and mod 107 for L⁻, and c₂^± are units. Together these make ord_T L^± = 2 exactly. The numerics alone only give c₁ ≡ 0 mod p^k. The exact vanishing c₁ = 0 comes from the next bullet.
- **[PROVED, from primary text]** c₁^± = 0 exactly, for both signs, with no p-adic Gross–Zagier or main-conjecture input. Sources: Pollack, Duke 2003, Thm 5.6 (L_p^± ∈ Λ) and Thm 5.13, §5.2.3. Thm 5.13 is the functional equation L_p^±(T) = ε_N(1+T)^c·L_p^±(1/(1+T) − 1), with w_N f = −ε_N f and c ∈ Z_p.
  - Substitute T' = 1/(1+T) − 1 = −T + O(T²) and compare the T-coefficients. This gives c₁ = ε_N(c·c₀ − c₁).
  - For 389a1, ε_N = w(E) = +1. Checked: `ellrootno` = 1, and the modular-symbol test λ(a/m) = λ(−(Na)^{−1}/m) at m = 107² holds in [facts.log](../verified_data/ss4_theory_audit/facts.log).
  - So 2c₁ = c·c₀. Also c₀ = L^±(0) = 0 exactly: L(E,1) = 0, and the gate S₀ = 0 is exact at every layer.
  - Hence c₁ = 0, since p is odd. The full audit is in [ss_389a_theory_claude_audit.md](ss_389a_theory_claude_audit.md).
- **[DISCHARGED, 2 Dec 2026 SS-4 audit]** Formerly an external dependency: Pollack's normalization of log^± and the integrality L^± ∈ Λ. Both are now checked against the paper.
  - The leading 1/p is in Pollack's definition (Lemma 4.1), so log^±(0) = 1/p. That 1/p converts c₂^± into the T² vector.
  - Integrality is Thm 5.6.
  - Pollack's Prop 6.18 prints θ_n ≡ ω_n^±L^± with no sign. Our (−1)^{k+1} is the sign that follows from Lemma 5.9's (−p) factors. The 11a1 interpolation values (p−1)λ(0) and 2λ(0) confirm it numerically.
  - Caveat: Pollack was read from a machine-parsed author copy, not the Duke typeset pages.
- **[LEAD]** Kobayashi's ± main conjecture divisibility, together with Sha = 1 and λ^± = 2 = rank, suggests that the ±-Selmer coranks at 107 equal 2 with no extra torsion. Whether this gives an independent certificate of Sha[107^∞] = 0, alongside the Ota–Rubin one, needs the precise control theorem. It is not verified here.
  - Update from SS-4: Kobayashi's control map (Thm 9.3) is injective with **finite cokernel**. It is not an isomorphism.
  - The step T² | char(X⁺) is elementary.
  - The remaining gap is Kobayashi's integral ± divisibility in Λ, whose statement was not read. See [ss_389a_theory_claude_audit.md](ss_389a_theory_claude_audit.md), Tier C.
  - **Update from SS-6: the gap is closed via Sprung.** Sprung, J. Number Theory 132 (2012), Thm 1.4 = Thm 7.16 (η = 1) gives the integral divisibility. **Sign labels:** our (Pollack's) L⁺ and L⁻ are Sprung's L♯ and L♭, which are **Kobayashi's L⁻ and L⁺** (Sprung Remark 6.16). So the "±-Selmer group" paired with our L⁺ is Kobayashi's Sel⁻. Both signs have unit c₂ at 107 (21 and 76), so both Kobayashi signed groups satisfy X ≅ (Λ/T)² here. See the audit report, §7.
