# Claude cross-audit of Season 2 Experiment 7 — receipts

Report: [synthesis/mod_p3_depth_reduction_claude_audit.md](../../synthesis/mod_p3_depth_reduction_claude_audit.md). Verdict: PASS.
Nothing from Codex's `check.gp`, `integrator.gp`, `verify.py`, `boundary.py` is used. `mp3_audit.py` imports my Fourier evaluator from `../nontrivial_sha_rank2_claude_audit/sha6_audit.py`.

| File | What it does |
|---|---|
| `arith_template.gp`, `run_arith.py` | PARI arithmetic (conductor, Tam, torsion, ellrank + saturation, L''(1)/2, Reg, #Sha_an, eps_p, R_gamma, BSD prediction mod p^2..p^5) and a_n export for 389a1, 709a1, 571b1, 433a1. |
| `freeze_check.py` | Brute-force least freezing depth of C(eta, r) mod p^3 (p = 3, 5, 7). |
| `mp3_audit.py` | Direct depth-4 sums, raw moments M_0..M_4, formula (1) at d = 2 (unpaired, paired, centred, six-term split), raw path via (2), term-dropping falsifications, shifted formula (r >= p) vs direct depth m+4. |
| `receipts/` | arith_*.txt, mp3_*.json, freeze_check.json, stdout logs. |

Paths to `gp.exe` and the scratchpad are hard-coded; a_n exports are not committed.
