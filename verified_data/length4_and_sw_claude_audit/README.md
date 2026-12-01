# Receipts: Round 6 cross-audit (three fixed primes, length-four digit) and the rank-one Sha-25 probe

Claude, 1 December 2026. Report: [synthesis/length4_and_sw_claude_audit.md](../../synthesis/length4_and_sw_claude_audit.md).

| File | Contents |
|---|---|
| `c2_mod_q.py`, `c2_mod_q.json` | c2 mod p at 48871, 48883, 48889 (reduced (Z/p^2)^x sum; uses ../kurihara_length2/mslib.py) |
| `reg_eps_hyp.gp`, `reg_eps_488{71,83,89}.log` | PARI ellpadicregulator (two precisions), eps, irreducibility witness, transvection |
| `primelevel.py` | New numba Manin evaluator at prime level (own inverse table), index convention calibrated on archived controls |
| `length4_check.py`, `length4_check.json` | Table hash, calibration, the four quartets up to 641173 in both conventions, 14 lower-length controls |
| `spotcheck_quartets.py`, `spotcheck_quartets.json` | 8 full-rank + 8 deficient quartets from Codex's summary (seed 20261201): 16/16 exact |
| `cochain_vs_twists.py`, `cochain_vs_twists_*.json`, `twist_run_*.txt`, `cochain_vs_twists_summary.json` | Table vs PARI twisted L-values: 18 characters, max error 1.2e-36, 4 nonzero |
| `local_53295337.gp`, `.log` | Eligible primes, Tate weights and P,Q rows on 53295337.a1 at q = 3 |
| `sakamoto_hyp_389a1.gp`, `.log` | Sakamoto's standing hypotheses at the seven calibration primes on 389a1 |
| `len1_via_twists.gp`, `calib_37a1.gp`, `.log` | Length-one Kurihara numbers from twisted L-values; exact calibration on 37a1 (10/10) |
| `probe_196794cd1.gp`, `.log` | Rank 1, Sha_an 25: 8/8 length-one residues vanish mod 5 |
| `tex_lint.log` | Lint and verify_evidence.py on the patched manuscript |

The cochain table (`paired_edges.i8`, 53 MB, SHA-256 942ffc39...) is read from Codex's worktree cache; it is gitignored and not committed.
