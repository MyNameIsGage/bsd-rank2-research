# Independent test of h_r / w_r^2 (30 November 2026)

All code here was written for this test. Nothing under `verified_data/` outside this directory was imported, called or copied. `compare_project_lifts.py` only **reads** the project's published data table `../uniformity_lemma/combinations/lifts.csv`, and only after `q7_389a1_part1.csv` existed. Report: `../../synthesis/independent_w_test.md`.

Software: Python 3.13.16 (numpy, numba 0.68.1, mpmath), PARI/GP 2.19.1 at `C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe`, Windows 11, 32 logical cores.

## Files

| File | Role |
|---|---|
| `PREDICTION.txt` | Pre-registered constant for 2045c1, written before any of its h_r (SHA-256 in the report) |
| `manin_numeric.py` | 389a1 Manin table by direct period integrals (Fricke path, prime N) |
| `manin_algebraic.py` | Manin table for squarefree N: relations, Merel–Hecke eigen-functional, scale from closed-path integrals |
| `manin_389a1.json`, `manin_389a1_algebraic.json`, `manin_2045.json` | Tables (plus symbol in Omega_0 units) and their exactness checks |
| `hsum.py`, `hsum_general.py` | Implementation B of h_r: own continued-fraction path sum (numba) |
| `hsum.c` | Same algorithm in C; not used (no C headers on this machine) |
| `h_pari.gp`, `check_h_pari.py` | Implementation A of h_r: PARI `msfromell`/`mseval`, every a summed |
| `wdiv.gp` | Method A for w_r: PARI finite-field q-division points, Kummer translation, `ellweilpairing`; dependence test by group generators and discrete logs |
| `wdiv_own.py` | Method B for w_r: pure Python division polynomials, Cantor–Zassenhaus, F_{r^7}, Tonelli–Shanks, own Miller Weil pairing; PARI-free eligibility |
| `run_rows.py` | Driver: eligibility scan, w (method A), h (implementation B) |
| `curve_search*.gp`, `curve_invariants.gp`, `curve_invariants.log` | Choice of the new curve and its invariants |
| `kernel_diff.py`, `kernel_diff_*.log` | Kernel provenance and symmetric/explicit-sign agreement |
| `summarize.py`, `summary.json` | Counts and cross-check tallies |
| `q7_389a1_part1.csv`, `q7_389a1_extension.csv`, `q7_2045.csv` | Result rows (r, g, d1, d2, w, H, h, ratio, dependence, u_P, u_Q, bins) |
| `wcheck_own_*.csv`, `hcheck_pari_*.csv` and logs | Second-method results |

## Replay (from this directory, `$GP` = path to gp.exe)

~~~sh
python manin_numeric.py 0 1 1 -2 0 389 manin_389a1.json --gp $GP
python manin_algebraic.py 0 1 1 -2 0 manin_389a1_algebraic.json --gp $GP
python manin_algebraic.py 1 1 1 -10 12 manin_2045.json --gp $GP
python run_rows.py --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --table manin_389a1.json --scan 1 5668027 --chunk 500000 --out q7_389a1_part1.csv --workers 16 --gp $GP
python run_rows.py --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --table manin_389a1.json --scan 5668028 500000000 --chunk 5000000 --out q7_389a1_extension.csv --workers 30 --gp $GP
python run_rows.py --curve 1 1 1 -10 12 --P 2 -4 --Q 3/4 13/8 --q 7 --table manin_2045.json --scan 1 4000000 --chunk 500000 --out q7_2045.csv --workers 4 --gp $GP
python run_rows.py --curve 1 1 1 -10 12 --P 2 -4 --Q 3/4 13/8 --q 7 --table manin_2045.json --scan 4000001 12000000 --chunk 1000000 --out q7_2045.csv --workers 4 --gp $GP
python wdiv_own.py q7_389a1_part1.csv --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --out wcheck_own_389_part1.csv
python wdiv_own.py q7_389a1_extension.csv --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --out wcheck_own_389_extension.csv --workers 28
python wdiv_own.py q7_2045.csv --curve 1 1 1 -10 12 --P 2 -4 --Q 3/4 13/8 --q 7 --out wcheck_own_2045.csv
python check_h_pari.py q7_389a1_part1.csv --curve 0 1 1 -2 0 --q 7 --out hcheck_pari_389_part1.csv --gp $GP
python check_h_pari.py q7_2045.csv --curve 1 1 1 -10 12 --q 7 --out hcheck_pari_2045.csv --gp $GP
python check_h_pari.py q7_389a1_extension.csv --curve 0 1 1 -2 0 --q 7 --out hcheck_pari_389_extension.csv --only R1 R2 ... --gp $GP
python -B kernel_diff.py q7_389a1_extension.csv manin_389a1.json 7 5772397 6074923 6325117 6657533
python -B compare_project_lifts.py
python -B summarize.py
~~~

The extension run was a single launch of the fifth command. It was stopped on request after passing r = 3e8 (15:39:22). The finished rows are exactly the first 1,164 primes of the 1,880-prime eligible list, through r = 300,702,319. Rerunning the command resumes from the CSV, since finished r are skipped. `run_rows.py` then used `hsum.py`. The driver was later switched to `hsum_general.py` for the composite conductor; `kernel_diff_*.log` shows both kernels and both sign modes agree on recomputed rows.
