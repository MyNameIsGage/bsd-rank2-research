# Receipts: determinant formula and p = 48,869 cross-audit; k_min probes

Claude, 1 December 2026. Report: [synthesis/determinant_and_sw_claude_audit.md](../../synthesis/determinant_and_sw_claude_audit.md).

| File | Contents |
|---|---|
| `c2_mod_q.py`, `c2_mod_q.json` | c2 = [T^2]L_q mod q on 389a1 by the reduced (Z/q^2)^x sum; q = 5, 7, 11, 13, 139, 149, 16231, 48869 |
<<<<<<< HEAD
| `reg_eps_hyp.gp`, `reg_eps_139.log`, `reg_eps_48869.log` | PARI ellpadicregulator at two precisions, eps, irreducibility witness, transvection, torsion, Tamagawa |
| `padic_check.gp`, `padic_139.log` | Attempt with PARI ellpadicbsd/ellpadicL (stack overflow at 2 GB; no result in 400 s at 16 GB) |
=======
| `reg_eps_hyp.gp`, `reg_eps_139.log`, `reg_eps_48859.log`, `reg_eps_48869.log` | PARI ellpadicregulator at two precisions, eps, irreducibility witness, transvection, torsion, Tamagawa (48,859 is the first prime outside SW Thm 12.3) |
| `padic_check.gp`, `padic_139.log` | Attempt with PARI ellpadicbsd/ellpadicL. The 2 GB stack overflowed (that log was overwritten). The 16 GB run was killed by a 400 s timeout, so the log holds only the stack warning |
>>>>>>> claude-track
| `local_weights.gp`, `det_formula_check.py`, `det_formula_check.json` | Independent test of D_n/2 = b_l b_m det^2 on 140 + 5 pairs (144 matched, 1 outside the domain) |
| `find_tam5.gp`, `find_tam5.log` | Bounded search for rank-0/1 curves with 5 exactly dividing the Tamagawa product |
| `probe_H3_rank0_tam.gp`, `.log` | H3: N=3219 rank 0, c_3=5: delta_1 = 5, 0/15 length-two |
| `probe_H4_rank1_tam.gp`, `.log` | H4': N=1113 rank 1, c_7=5: 0/10 length-one; control 37a1: 9/10 |
| `probe_parity_1141.gp`, `.log` | Parity control: 1141a1 length-three residue 11805 = 0 mod 5 |
| `tex_lint.log` | Structural lint and verify_evidence.py on the patched manuscript |

The probes reuse `../preprint_claude_audit/probelib.gp`; c2 reuses `../kurihara_length2/mslib.py` (own code).
