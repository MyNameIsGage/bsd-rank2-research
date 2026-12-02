# Signed (Pollack) quadratic coefficients of 389a1 at p = 107

Prototype. Every number here was produced by the scripts in this directory with PARI/GP 2.19.1 and Python 3.13.16.

## Conventions

- **Curve and symbol.** The curve is 389a1, `[0,1,1,-2,0]`, with a₁₀₇ = 0. The symbol is λ(x) = `mseval(msfromell(E,1), [oo,x])`, the repo's plus symbol for the path ∞ → x, normalized by the connected real period. The full real period is twice that, so full-period coefficients are the values below divided by 2. Valuations are unchanged.
- **Variable.** γ = 1+p and T = [γ] − 1, on the trivial Teichmüller branch. These match `prime16231/quadrature_controls.gp` and PARI's `mspadicseries`.
- **Pollack's decomposition.** L_α = L⁺·log⁺ + α·L⁻·log⁻ with α² = −p. Here log⁺ = p⁻¹∏_{m even} Φ_{p^m}(1+T)/p and log⁻ = p⁻¹∏_{m odd} Φ_{p^m}(1+T)/p. The α-measure is μ_α(a+p^mZ_p) = α^{−m}λ(a/p^m) − α^{−m−1}λ(a/p^{m−1}).

## Finite-layer identity

Let θ_n = Σ_{a∈(Z/p^{n+1})^×} λ(a/p^{n+1})·(1+T)^{j(a)}, where ⟨a⟩ = γ^{j(a)}. Evaluating μ_α at the characters of Γ_n and taking the α ↔ −α average or difference gives:

- **n = 2k+1:** θ_n ≡ (−1)^{k+1} ω_n⁺ L⁺ (mod ω_n), with ω_n⁺ = ∏_{even 1≤m≤n} Φ_{p^m}(1+T) (Pollack's convention, no factor T; in Iovita–Pollack 2006 §4, following Kobayashi 2003 (not read here), ω_n⁺ is T times this and ω̃_n⁺ equals it).
- **n = 2k:** θ_n ≡ (−1)^{k+1} ω_n⁻ L⁻ (mod ω_n), with ω_n⁻ = ∏_{odd 1≤m≤n} Φ_{p^m}(1+T) (= ω̃_n⁻ in the Iovita–Pollack/Kobayashi notation).

These use log^±(ζ−1) = p^{−1−#}·ω_n^±(ζ−1) at characters of Γ_n. Working modulo T⁴ fixes c₀ exactly. It fixes c₁, c₂ and c₃ modulo p^⌈n/2⌉ for L⁺ and modulo p^{n/2} for L⁻, because the indeterminacy is T·ω_n^∓·Λ. Consequently layer 1 gives L⁺ mod p, layer 2 gives L⁻ mod p, layer 3 gives L⁺ mod p², and layer 4 gives L⁻ mod p².

**Interpolation check of signs and parity.** Hecke relations give layer 1 L⁺(0) = (p−1)λ(0) and layer 2 L⁻(0) = 2λ(0). These are exactly the values Pollack's interpolation predicts. The 11a1 control verifies them numerically.

## Files

| File | Role |
|---|---|
| `signed_gp.gp` | GP implementation. Bins come from `mseval` with j(a) obtained by walking powers of 1+p, and the series algebra uses PARI power series |
| `signed_py.py` | Independent implementation. Bins come from the audited 390-entry Manin table (sha256 0482…ea7e) with j(a) from p-adic logs, and the algebra uses exact `Fraction` arithmetic. `--gp` checks the table against `mseval` on 199 sampled cusps |
| `control_11a1_p19.gp` | Dictionary control with PARI's built-in `mspadicseries` on the rank-0 curve 11a1 at its supersingular prime 19 |
| `signed_389_107.gp` | The 389a1, p = 107 layers in GP |
| `padic_bsd_107.gp` | Exploration: compares the T² vector with PARI's supersingular p-adic BSD expression |
| `pari_oms_107.gp`, `probe_scaling.gp` | Attempts at PARI's built-in function at level 389·107 = 41,623, with a scaling probe |

## Results (receipts in this directory)

| Layer | Sign | Precision | c₂ | c₃ | GP log | Python log |
|---|---|---|---|---|---|---|
| 1 | L⁺ | mod 107 | 21 | 60 | `signed_389_107_n12.log` | `signed_py_n12.log` |
| 2 | L⁻ | mod 107 | 76 | 87 | `signed_389_107_n12.log` | `signed_py_n12.log` |
| 3 | L⁺ | mod 107² | 3338 | 6908 | `signed_389_107_n3.log` (344 s) | `signed_py_n3.log` |

At every layer c₀ = 0 exactly and c₁ ≡ 0 to the stated precision. The values are for the connected-period normalization; halve them for the full real period. v₁₀₇(c₂⁺) = v₁₀₇(c₂⁻) = 0.

- **Dictionary control:** `control_11a1_p19.log`. PARI's ω-series is L⁺log⁺ and its φω-series is −L⁻log⁻, with κ = 1.
- **p-adic BSD:** `padic_bsd_107.log`. With the full period, (1−F/p)^{−2}·L''(0)/2 equals Reg₁₀₇ to O(107⁴) and O(107³).
- **log_p(1+p)² cancellation:** `padic_bsd_107_logcancel.gp` / `.log`. L''(s=0)/2! = h²·c₂ with h = log_p(1+p), v_p(h) = 1. Dividing by h² gives (1−F/p)^{−2}·(c₂⁺/p, −c₂⁻/p) = 2·Reg_p/h² = 2·Reg_γ, both sides equal (86, 11) mod 107 (ω, φ(ω) components).
- **PARI's built-in function at 107:** `pari_oms_107*.{log,err,resources}`. It overflowed a 20 GB stack at n = 6 and an 11 GB stack at n = 3. `probe_scaling.log` has the scaling probe.

Replay, from this directory, with `$GP` set to the gp.exe path in REPRODUCE.md:

```powershell
& $GP -fq control_11a1_p19.gp
"NLAYERS=[1,2];" + (Get-Content -Raw signed_389_107.gp) | Set-Content -Encoding ascii run.gp; & $GP -fq run.gp
python -B signed_py.py --layers 1 2 3 --gp $GP
"C2PLUS=3338+O(107^2);C2MINUS=76+O(107);" + (Get-Content -Raw padic_bsd_107.gp) | Set-Content -Encoding ascii bsd.gp; & $GP -fq bsd.gp
```
