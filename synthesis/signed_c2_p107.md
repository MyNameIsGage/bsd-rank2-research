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

Both congruences hold mod ω_n. The derivation is in the README. Layer 1 gives L⁺ mod p, layer 2 gives L⁻ mod p, and layer 3 gives L⁺ mod p². A naive supersingular version of `quadrature.py` would not work, because the α^{−n} weights lose p^{n/2}.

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

## Discovery notes (70/30)

- **[VERIFIED NUMERICALLY]** Supersingular p-adic BSD (Bernardi–Perrin-Riou form, as in PARI) holds at 107 for 389a1, with #Sha = 1, to 2 + 1 digits. The input is entirely Manin-side.
- **[VERIFIED NUMERICALLY]** μ^± = 0 and λ^± = 2 at 107. We have c₀ = 0 exactly, c₁ ≡ 0 mod 107² for L⁺ and mod 107 for L⁻, and c₂^± are units. ord_T L^± is 1 or 2. It equals 2 exactly when c₁ = 0 exactly, which needs an external input such as the p-adic Gross–Zagier vanishing at analytic rank 2. That input is not proved here.
- **[EXTERNAL DEPENDENCY]** We take Pollack's normalization of log^± as given, including the leading 1/p that converts c₂^± into the T² vector, and the integrality L^± ∈ Λ behind the layer precisions. The parity and sign derivation is our own, and its interpolation values (p−1)λ(0) and 2λ(0) match the numerical 11a1 control. The constants have not been checked line by line against Pollack's paper.
- **[LEAD]** Kobayashi's ± main conjecture divisibility, together with Sha = 1 and λ^± = 2 = rank, suggests that the ±-Selmer coranks at 107 equal 2 with no extra torsion. Whether this gives an independent certificate of Sha[107^∞] = 0, alongside the Ota–Rubin one, needs the precise control theorem. It is not verified here.
