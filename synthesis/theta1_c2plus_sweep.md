# θ₁-only c₂⁺ sweep of 389a1 at the 17 supersingular primes below 49,009

2 December 2026 · Claude · receipts in [verified_data/theta1_c2plus_sweep](../verified_data/theta1_c2plus_sweep/README.md).

## Result [VERIFIED NUMERICALLY]

**Pollack's quadratic coefficient c₂⁺ is a p-adic unit at every one of the 17 odd supersingular primes of 389a1 below 49,009.** No prime gives c₂⁺ ≡ 0 (mod p).

Normalization is the same as in [signed_c2_p107.md](signed_c2_p107.md): λ(x) = `mseval(msfromell(E,1),[oo,x])` (connected real period), γ = 1+p, trivial Teichmüller branch. The full-period value is the connected value divided by 2. Every row also has c₀⁺ = 0 exactly and c₁⁺ ≡ 0 (mod p).

| p | c₂⁺ mod p (connected) | c₂⁺ mod p (full period) | unit? | C sweep gates | GP `mseval` full bins | height prediction | Codex 38421cf |
|---:|---:|---:|:---:|:---:|:---:|:---:|:---:|
| 107 | 21 | 64 | ✔ | pass | match | 21 ✔ | 21 ✔ |
| 599 | 56 | 28 | ✔ | pass | match | 56 ✔ | ✔ |
| 1,049 | 847 | 948 | ✔ | pass | match | 847 ✔ | ✔ |
| 2,957 | 2547 | 2752 | ✔ | pass | match | 2547 ✔ | ✔ |
| 6,661 | 3666 | 1833 | ✔ | pass | match | 3666 ✔ | ✔ |
| 8,263 | 3529 | 5896 | ✔ | pass | match | 3529 ✔ | ✔ |
| 9,397 | 6604 | 3302 | ✔ | pass | match | 6604 ✔ | ✔ |
| 9,551 | 2258 | 1129 | ✔ | pass | match | 2258 ✔ | ✔ |
| 14,633 | 8473 | 11553 | ✔ | pass | match | 8473 ✔ | ✔ |
| 15,101 | 4442 | 2221 | ✔ | pass | match | 4442 ✔ | ✔ |
| 28,591 | 16772 | 8386 | ✔ | pass | stopped | 16772 ✔ | ✔ |
| 30,671 | 3070 | 1535 | ✔ | pass | stopped | 3070 ✔ | ✔ |
| 30,869 | 9104 | 4552 | ✔ | pass | stopped | 9104 ✔ | ✔ |
| 31,799 | 28874 | 14437 | ✔ | pass | stopped | 28874 ✔ | ✔ |
| 34,781 | 26940 | 13470 | ✔ | pass | stopped | 26940 ✔ | ✔ |
| 36,263 | 15333 | 25798 | ✔ | pass | stopped | 15333 ✔ | ✔ |
| 45,161 | 2914 | 1457 | ✔ | pass | stopped | 2914 ✔ | ✔ |

**Units:** 17 of 17. **Zeros:** none. The 16 new primes are all units, and p = 107 is the control.

### What each column means

- **C sweep gates.** These come from `theta1.py`, and every one is an assertion.
  - S₀ = 0 exactly and S₁ ≡ 0 (mod p).
  - At 150 random b/p² per prime, the C symbol equals PARI `mseval`.
  - At the same samples, the C kernel's bin index j satisfies (1+p)^j ≡ b^{1−p} (mod p²).
  - λ is even and j(−b) = j(b).
- **GP `mseval` full bins.** An independent implementation with no Manin table and no C. Every one of the p(p−1) symbols is evaluated by `mseval`, and j is obtained by walking powers of 1+p from Teichmüller lifts. "match" means the complete p-vector of bin sums is identical to the C sweep (sha256 of all bins). It matched at all 10 primes ≤ 15,101. For p ≥ 28,591 it needs 1–2 h per prime under load, so those 7 runs were stopped unfinished (scripts kept as `gp_runs/run_<p>.gp.stopped`). Those rows rest on the other three columns.
- **Height prediction.** This is a consistency check, not part of the proof chain. `padic_bsd_predict.gp` solves for c₂^± mod p from PARI's `ellpadicregulator`, assuming the supersingular p-adic BSD formula with #Sha = 1. It uses the relation that the [107 prototype](signed_c2_p107.md) pinned: (1−F/p)^{−2}·L''(0)/2 = 2·Reg_p in the connected normalization. It shares no code with the Manin-side computation.
- **Codex 38421cf.** Codex independently evaluated the same layer at all 17 primes on codex-track (`verified_data/theta1_codex_audit/receipts/results.csv` at commit 38421cf). All 17 pairs (connected, full) are identical to ours. We read only their results file, not their code. **Note:** Codex's next commit fba1cdd ("Auto-sync ledger queue and board") deletes that whole directory again, so those receipts are not on main.

## Method

This is layer n = 1 of the signed reduction derived in [signed_c2_p107.md](signed_c2_p107.md):

θ₁ = Σ_{b∈(Z/p²)^×} λ(b/p²)·(1+T)^{j(b)} ≡ −L⁺ (mod ω₁), with ω₁ = (1+T)^p − 1 ≡ T^p (mod p).

So for k < p, c_k⁺ ≡ −Σ_j C(j,k)·hist[j] (mod p), where hist[j] is the bin sum over ⟨b⟩ = (1+p)^j.

For b = a + ps, the bin index is j(b) = s/a − q(a) (mod p), with q the Fermat quotient. So the kernel walks b in order with no modular exponentiation. Symbols come from the edge-table continued fraction of [prime16231/finite_layer.c](../verified_data/prime16231/finite_layer.c), rewritten in 64-bit arithmetic. The old kernel's j product reached about 2p² ≈ 4.08·10⁹ at 45,161, against 2³² ≈ 4.29·10⁹. Using the symmetry b ↔ −b, the kernel evaluates p²/2 continued fractions per prime. The whole 17-prime sweep took **33 s** on 28 threads, of which 7.3 s was spent at 45,161.

## Hypotheses for Sha(389a1)[p^∞] = 0 (attribution: Gemini's theoretical audit)

The deduction "c₂⁺ unit ⟹ Sha(E/Q)[p^∞] = 0" comes from **Gemini's audit, as relayed in this task**. It goes through Kato–Kobayashi divisibility, Kobayashi's ± control theorem and B. D. Kim (2013). No written audit is in the repo yet. **Claude has not re-derived it, and this report does not claim the theorem.** The numerical inputs it needs, checked here for each prime, are:

| Input | Status at all 17 primes | Receipt |
|---|---|---|
| a_p = 0, p ≥ 5, good reduction | ✔ | [supersingular_389a1_49009.md](supersingular_389a1_49009.md), `surj_check.log` |
| ρ̄_{E,p} surjective (Serre Prop. 19 witnesses; isogeny class size 1) | ✔ | `surj_check.log` |
| Tam = 1, E(Q)_tors = 1, conductor 389 | ✔ | `surj_check.log` |
| c₀⁺ = 0, c₁⁺ ≡ 0, c₂⁺ unit, so λ⁺ = 2 = rank and μ⁺ = 0 | ✔ | `sweep.json` |
| Pollack's log^± normalization and L^± ∈ Λ integrality, which tie the layer-1 residue to the coefficient of L⁺ | **external dependency**, as in the 107 report | [signed_c2_p107.md](signed_c2_p107.md) |

The connected and full periods differ by the factor 2, which is a unit at odd p, so unit status does not depend on that choice. The Manin table is primitive (gcd of its entries = 1).

## Exploration (30%)

- **[VERIFIED NUMERICALLY] Supersingular p-adic BSD, leading digit of the + component, at all 17 primes.**
  - *Question.* Does the height side (`ellpadicregulator`, with #Sha = 1) predict the Manin-side c₂⁺ mod p at every supersingular prime, not just at 107?
  - *Answer.* Yes, 17 of 17. The predicted valuations are all 0.
- **[VERIFIED NUMERICALLY] The − component too, at 599 and 1049.**
  - *Question.* Do the predicted c₂⁻ values hold?
  - *Method.* A separate layer-2 run (denominator p³, walk kernel, j mod p²) through θ₂ ≡ Φ_p(1+T)·L⁻.
  - *Answer.* c₂⁻ ≡ 76, 121 and 877 at 107, 599 and 1049. These equal the height predictions exactly. Layer 2 at 2957 would take about 170 s, over the 90 s probe bound, so it was not run.
- **[PREDICTION, not verified] c₂⁻ mod p at the other 14 primes, from heights.** All 17 predicted c₂⁻ are units. The values are 2216 (2957), 739 (6661), 2485 (8263), 5994 (9397), 2130 (9551), 5220 (14633), 10292 (15101), 3509 (28591), 19538 (30671), 10127 (30869), 1414 (31799), 11135 (34781), 10858 (36263) and 15761 (45161). Each is checkable from layer 2 at cost about p³/2. Any one of them failing would falsify the formula as stated.

## Replay

```powershell
$GP = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
Set-Location verified_data/theta1_c2plus_sweep
python -B theta1.py --primes 107 599 1049 2957 6661 8263 9397 9551 14633 15101 28591 30671 30869 31799 34781 36263 45161 --gp $GP --out replay.json
```
