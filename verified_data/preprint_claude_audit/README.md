# Receipts: referee audit of paper/rank2_bsd_389a1.tex and length-two discovery probes

Claude, 1 December 2026. Report: [synthesis/preprint_claude_audit.md](../../synthesis/preprint_claude_audit.md).

| File | Contents |
|---|---|
| `audit_numbers.gp`, `audit_numbers.log` | 51 PARI and arithmetic checks of numerical claims, each tagged with its manuscript line (all PASS) |
| `audit_digits.py`, `audit_digits.json` | 11 quoted tame digits recomputed with `../kurihara_length2/mslib.py`; tab:blind compared with the original blind-run CSVs (15/15) |
| `tex_lint.py`, `tex_lint.log` | Structural lint of the patched source (no TeX engine on this machine), plus the project's `verify_evidence.py` result |
| `probelib.gp` | Shared probe routines: direct-PARI Kurihara sums, admissible primes, local slopes, closed-path calibration |
| `probe_A_tamagawa.gp`, `.log` | H1 on 1141a1 at q=5 (Tamagawa 5): 21/21 length-two residues vanish, 17 with distinct slopes |
| `probe_B_sha.gp`, `.log` | H2 on 2834d1 at q=5 (Sha_an = 25): delta_1 = 25, length one all zero, 8/15 length-two nonzero, zero classes transitive |
| `probe_C_hypotheses.gp`, `.log` | Transvection data for surjectivity at 5; Gamma_0 indices; msinit(194040) timing (82.6 s) |
| `find_curves.gp`, `find_curves.log` | Bounded model search; it found no hit in its coefficient box, so the two models were taken from the LMFDB `ec_curvedata` API (1141.a1 = 1141a1, 2834.e1 = 2834d1) |

Software: PARI/GP 2.19.1, Python 3.13, numba 0.68.1. Each probe ran under 90 s.
