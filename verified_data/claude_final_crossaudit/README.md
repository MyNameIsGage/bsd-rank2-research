# claude_final_crossaudit: receipts

Report: [`synthesis/claude_final_crossaudit.md`](../../synthesis/claude_final_crossaudit.md). One-command replay from the repository root:

```powershell
python -B verified_data/claude_final_crossaudit/run_all.py $env:BSD_GP --full
```

| File | What it checks |
|---|---|
| `A_brackets.gp` | 38 two-prime rows on 389a1 at q=5 over Q(sqrt(-7)): v_b, u_b, delta_b, B_b |
| `B_fields.gp`, `B_extra.gp` | 15 multi-field rows, the Heegner hypothesis, the 857@13 switch, and (lambda,mu) for the q=7 and D=-19 rows |
| `B_lambdamu.gp`, `B_lambdamu_direct.gp` | (lambda,mu) of 389a1 and its -7 twist: via the PARI twist argument, and directly on the conductor-19061 model |
| `C_mu.gp`, `C2_imprimitive.gp` | conductor-27 symbols of 53295337.a1 from twisted L-values (11a1 calibration); exact test of the vanishing of the imprimitive components |
| `D_algebra.py` | exact linear algebra (Cauchy-Binet, complementary minors, vertical coefficient); Cassels-Tate table arithmetic; 1058c1 determinants; Sel_3 determinant; densities |
| `E_heights.gp` | 1050c1, the 1058c1 Gram matrix and published digits, the fresh test at (131,151), and the 2834d1 vertical residues |
| `F_lmfdb.json`, `H_sw_range.gp` | LMFDB overlap (0/17) and the Stein-Watkins range of the five curves with N < 1e8 |
| `G_lean_replay.txt` | offline Lean rebuild and `Audit.lean` axiom report |
