# Claude cross-audit of Season 2 Experiment 6 — receipts

Report: [synthesis/nontrivial_sha_rank2_claude_audit.md](../../synthesis/nontrivial_sha_rank2_claude_audit.md). Verdict: core BSD/Sha detection PASS; the (mu, lambda) readings of two targets NEEDS FIX.
Nothing here imports or copies `hecke_sha_engine.py` / `probe_53295337_ss3.py` from `gemini-track`; curve models and generator points are audited inputs.

| File | What it does |
|---|---|
| `arith_template.gp` | Per-curve PARI arithmetic: minimal model, conductor, Tamagawa, torsion, isogeny class and period ratios, twist-family test, L''(1)/2, Reg, #Sha_an, saturation, eps_p, R_gamma, p-adic BSD prediction mod p^2..p^5; exports a_n to the scratchpad. |
| `run_arith.py` | Fills the template for the 8 curves, writes `receipts/arith_*.txt`. |
| `sha6_audit.py` | My Atkin-Lehner Fourier evaluator (general split point), self-tests (integrality, evenness, T_p, T_l, split-point independence, distribution relation, Taylor step), Mazur-Tate c_k, c_2 by depth, paired/unpaired/direct depth-2/3 formulas, pushforward valuations. Writes `receipts/result_*.json`. |
| `iwasawa_scan.py` | All Taylor coefficients k < p^(d-1) -> observed (mu, lambda). `receipts/iwasawa_scan.json`. |
| `ss_probe.py` | Supersingular theta_n (n <= 4) for `53295337.a1` and control N = 1531, exact division by omega-tilde^+-. `receipts/ss_probe_results.json`. |

Scratchpad paths (`SP`) and the `gp.exe` path are hard-coded; edit to replay. a_n exports are not committed (up to 40 MB of text).

~~~sh
python -B run_arith.py && python -B sha6_audit.py && python -B iwasawa_scan.py && python -B ss_probe.py
~~~
