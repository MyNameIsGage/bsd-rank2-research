# Receipts: length-two Kurihara derivatives (q = 17–31) and tame witnesses (q = 139, 149) on 389a1

Claude, 1 December 2026. Report: [synthesis/kurihara_length2_test.md](../../synthesis/kurihara_length2_test.md). All code here is new; nothing is imported from other `verified_data/` directories.

| File | Contents |
|---|---|
| `manin_table.gp`, `manin_table.txt` | PARI export of the 390 plus Manin-symbol values of `msfromell(E,1)` at level 389, with 4,000 random `mseval` controls (`CTRL a n value`) |
| `mslib.py` | Numba evaluator for \(\{\infty\to a/n\}^+\) via continued fractions; witness kernels (plain and Fricke-reduced) |
| `hypotheses.gp`, `hypotheses.log` | Reduction type, \(\#E(\mathbf F_q)\), irreducibility witnesses, supersingular primes \(\le3000\), Tamagawa and isogeny data |
| `kurihara.py`, `kurihara_pairs.json`, `kurihara_run.log` | Admissible primes (GP `ellap`, `ellgroup`), the five deep-dive anchors, the pre-fixed scan, certificates with full \(q\times q\) bins and norm-relation checks, and all 28 pairs among the first eight admissible primes per \(q\) |
| `direct_check.py`, `direct_check.json` | Independent direct-PARI recomputation of the five certificate bin matrices (`mseval` on every unit) |
| `local_images.gp`, `run_local_images.py`, `local_images.log` | Images of \(P,Q\) in \(E(\mathbf F_\ell)/q\), normalized to \(\mathbf P^1(\mathbf F_q)\) |
| `analyze.py`, `analysis.json` | Zero pattern of \(\bar\delta\) against the local determinant (140/140), and the rank-one ratio test (negative) |
| `rsearch.py`, `rsearch_q139.jsonl`, `rsearch_q149.jsonl` | Complete eligible-\(r\) scans through \(r\approx1.004\cdot10^{13}\): per-block prime counts, trace checksums and hits |
| `calibrate_witness.py`, `calibrate_witness.json` | Witness kernels on 10 board rows: plain sum = Fricke sum, and \(h_r\) = board value |
| `run_witness.py`, `witness_q*_r*.json`, `*.partial.json`, `witness_q*.log` | Witness driver: PARI eligibility, generator and \(\log_g389\); 1,500 `mseval` spot checks at \(r\); 200 Fricke-partner checks; checkpointed exact bins; moments |

Software: PARI/GP 2.19.1, Python 3.13, numba 0.68.1, numpy 2.5.5, on Windows 11 with 32 logical cores. Replay commands are at the end of the report.
