# Uniformity deep-dive audit and blind split-prime test (Claude, 30 November 2026)

Report: [`../../synthesis/uniformity_claude_audit.md`](../../synthesis/uniformity_claude_audit.md).

All code in this directory was written for this task. No code elsewhere under `verified_data/` was opened, imported or run. Two project data tables were read, as data only, for comparison: `../uniformity_lemma/census/regulators.csv` and `../nontrivial_sha/rank2_through_5000.csv` (the latter only for the label 1325e1).

Software: PARI/GP 2.19.1 (`gp.exe`, no elldata), Python 3.13.16, Windows 11, 32 logical cores.

| File | Role |
|---|---|
| `PREDICTION.txt`, `PREDICTION.sha256` | Pre-registered constants, definitions and scan rule. SHA-256 `4abd982b…f70a`, written 16:31:53 −07:00, before any modular symbol of either curve existed |
| `curve_search.gp`, `curve_search.log` | Brute-force search for rank-two candidates (ellrank \([2,2]\), analytic rank 2) |
| `curve_invariants.gp`, `curve_invariants.log` | Invariants of each candidate: local data, torsion, isogeny class, basis, regulator, \(\Omega_0\) by direct integration, \(\#\Sha_{\rm an}\), Serre witnesses |
| `period_lattice.gp`, `period_lattice.log` | Newform closed-path periods against the Néron lattice (evidence of X0(N)-optimality and Manin constant 1) |
| `splitlib.gp` | Pipeline: eligibility, least primitive root, \(w\) from division points with the Weil pairing, \(w^2\) from Tate pairings, exact bins via `mseval`, period calibration |
| `run_split.py` | Parallel driver; writes `<name>_rows.csv` and `<name>_summary.json` |
| `blindA_1325_*`, `blindB_13120_*`, `blind_run.log` | **Blind test results** |
| `control_389a1_*` | Validation against the published 389a1 rows at \(q=7\), \(r\le2\cdot10^6\) |
| `audit_389a1_q5_*` | Recomputation of the deep-dive's \(q=5\) row (35 eligible, 20 independent) |
| `audit_census.py`, `audit_census.json`, `audit_census.log`, `audit_census_run1.*`, `audit_census_run2.*` | Census audit: full-range traces; sampled PARI `ellpadicregulator` and own Cartier \(E_2\). Run 1: 99 failures (an output bug on anomalous primes, and memory exhaustion from 16 parallel processes). Run 2: retry with 6 workers, still failing above \(q\approx3.65\cdot10^5\) on a 3 GB stack. Run 3: a 20-prime subset on a 9 GB stack |
| `audit_arith.gp`, `audit_arith.log` | Scripted checks of the displayed arithmetic, and an independent recomputation of the five Kurihara residues |
| `surj_389.gp`, `surj_389.log` | Serre surjectivity witnesses for 389a1, \(5\le q\le400\) |

The replay commands are in the report.
