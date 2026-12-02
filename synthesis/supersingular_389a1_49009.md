# Supersingular primes of 389a1 below 49,009

**Curve.** 389a1, minimal model y² + y = x³ + x² − 2x (PARI `[0,1,1,-2,0]`), conductor 389.
**Range.** Odd primes 3 ≤ p < 49,009 (5,035 primes). The bad prime 389 is multiplicative (a₃₈₉ = 1), and a₂ = −2, so 2 is ordinary.

**Result [VERIFIED NUMERICALLY].** Exactly 17 odd primes below 49,009 are supersingular, and a_p = 0 at every one of them:

| # | p | a_p |
|---:|---:|---:|
| 1 | 107 | 0 |
| 2 | 599 | 0 |
| 3 | 1,049 | 0 |
| 4 | 2,957 | 0 |
| 5 | 6,661 | 0 |
| 6 | 8,263 | 0 |
| 7 | 9,397 | 0 |
| 8 | 9,551 | 0 |
| 9 | 14,633 | 0 |
| 10 | 15,101 | 0 |
| 11 | 28,591 | 0 |
| 12 | 30,671 | 0 |
| 13 | 30,869 | 0 |
| 14 | 31,799 | 0 |
| 15 | 34,781 | 0 |
| 16 | 36,263 | 0 |
| 17 | 45,161 | 0 |

Plain list: 107, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101, 28591, 30671, 30869, 31799, 34781, 36263, 45161.

**Method.** Supersingular means p | a_p. For p ≥ 5 the Hasse bound |a_p| ≤ 2√p < p forces a_p = 0, so the two conditions coincide here; at p = 3, a₃ = −2 is not divisible by 3. Every odd prime in range was tested, so the list is complete, not just a confirmation of 17 named primes.

Two independent computations agree on all 5,035 primes:

1. PARI/GP 2.19.1 `ellap` over every odd prime ([sweep.gp](../verified_data/supersingular_389a1_49009/sweep.gp), [sweep.log](../verified_data/supersingular_389a1_49009/sweep.log)). This is the same gp.exe pinned in REPRODUCE.md for the p = 16,231 case.
2. Direct point counting in Python 3.13 + numpy, with no PARI involved: a_p = −Σₓ ((4x³+4x²−8x+1)/p) using a table of squares mod p, plus a Hasse-bound assertion on every a_p ([pointcount.py](../verified_data/supersingular_389a1_49009/pointcount.py), [pointcount.json](../verified_data/supersingular_389a1_49009/pointcount.json)).

The first entry, 107, matches the supersingular control a₁₀₇ = 0 already recorded in [supersingular_ota_sweep.md](supersingular_ota_sweep.md). The target prime 16,231 is ordinary (a_p = 128), so it does not appear in the list.

**Reproduce** (from `verified_data/supersingular_389a1_49009/`):

```powershell
& 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe' -fq sweep.gp
python -B pointcount.py
```
