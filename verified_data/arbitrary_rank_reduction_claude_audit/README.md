# Claude cross-audit of Season 2 Experiment 3 / 3B (234446a1) — receipts

Report: [synthesis/arbitrary_rank_reduction_claude_audit.md](../../synthesis/arbitrary_rank_reduction_claude_audit.md)

Nothing here imports or copies Codex's `symbols.py`, `kernel.c`, `audit.py`, `manin.py`, `fast.c` or `run.py`.
`p157.py` optionally reads Codex's `parents.csv` **as data**, to compare it parent by parent.

## Pipeline (all independent of Codex's code)

| File | What it does |
|---|---|
| `export_an.gp` | Exports a_n, n ≤ 4.8·10⁷ (PARI `ellan`) to the scratchpad as `an.npy`. Not committed (300 MB). |
| `fourier.py` | Plus symbols s(a/m) = Re λ(a/m)/Ω⁺ for **all** a mod m. It uses the Atkin–Lehner matrix of W_Q, Q = N/gcd(m,N), split at Im z = 1/(m√Q), then buckets n mod m and applies one inverse FFT. Truncation is e^{−2π·4}. |
| `lifts.py` | Gauss-reduced lattice lifts of every class of P¹(Z/N) (351,672 classes), choosing the lift of least Fourier cost. |
| `manin_table.py` | Evaluates 342,664 classes **directly**; fills 9,008 by 2-term, 3-term and conjugation relations. Retests every relation on the whole table. Also contains the vectorised continued-fraction walk. |
| `small_primes.py` | p = 5, 7, 11, 13: a direct depth-three sum from Fourier symbols **only**. No Manin table, Hecke rows, Taylor step or pairing. → `small_primes.json` |
| `p157.py` | p = 157 → `p157.json`. Checks the CF walk against direct Fourier at whole denominators, including all 24,492 cusps at 157². Runs the direct depth-three sum over all 157³ units, the paired depth-two formula, and the per-parent comparison with Codex's `parents.csv`. |
| `arithmetic_claude.gp` | Reduction type, Tamagawa, torsion and isogeny class at 157; Mordell–Weil independence mod 157 with **own** auxiliary primes; R_γ(157) at precisions 6 and 12. → `arithmetic_claude.txt` |
| `padic_bsd_claude.gp` | 2·ε_p·R_γ at 5, 7, 11, 13, 157, printed p-adically. → `padic_bsd_claude.txt` |
| `freezing_depth.py` | Least depth at which binom(η, r) mod p² freezes, against ⌊log_p r⌋+3, with integer floor-log. 46 cases at p = 5, 7, including r = 5, 25, 7, 49. → `freezing_depth.txt` |
| `wuthrich_s9_probe.py` | All plus symbols with denominator ≤ 40; the Wuthrich §9 check. → `wuthrich_s9_probe.txt` |
| `lead_prime_power_zeros.py` | Exploration: plus symbols vanish at 3, 9, 27 but **not** at 81 (falsified). → `lead_prime_power_zeros.txt` |
| `msinit_probe.gp/.log` | Dead end: `msinit(234446,2,1)` overflows a 28 GB PARI stack. |
| `selftests.py` | Split-point independence, Hecke on complex λ, [1/7]^±, and the non-circular T₅ proof that [a/27]⁺ = 0 from denominator-135 symbols. → `selftests.txt` |
| `rank_and_scan.gp` | `ellrank` bounds and the v(R_γ) scan over good ordinary p < 500. → `rank_and_scan.txt` |
| `fill_probe.py` | Coverage probe for the relation fill (cost caps 3e5 to 2.5e6). |
| `convert_an.py` | Converts the `an.txt` text export to `an.npy`. |

## Replay (PARI/GP 2.19.1, Python 3.13, NumPy; no C compiler needed)

~~~sh
gp -q -f export_an.gp              # several minutes (not timed); writes the scratchpad an.txt
python -B convert_an.py
python -B small_primes.py 5 7 11 13
python -B manin_table.py           # ~40 s
python -B p157.py <path to Codex parents.csv>   # optional argument
gp -q -f -s 512M arithmetic_claude.gp
gp -q -f padic_bsd_claude.gp
python -B freezing_depth.py
python -B selftests.py
gp -q -f -s 512M rank_and_scan.gp
~~~

Scratchpad paths are hard-coded in `fourier.py` and `manin_table.py` (`SP`). Edit them to replay elsewhere.

## Headline numbers (all [VERIFIED NUMERICALLY] here)

| p | c₀..c₃ | c₄ mod p² | M₄ mod p² | 2ε_pR_γ mod p² |
|---:|---|---:|---:|---:|
| 5 | 0 | 11 | 3 | 1+2·5 = 11 |
| 7 | 0 | 21 | 28 | 3·7 = 21 |
| 11 | 0 | 24 | 63 | 2+2·11 = 24 |
| 13 | 0 | 11 | 21 | 11 |
| 157 | 0 | 5338 = 34·157 | 9734 | 34·157 |

The p = 157 paired formula gives constant 10990 and correction 18997, for a total of 5338.
