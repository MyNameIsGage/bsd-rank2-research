# Outcome of the mod-25 probe on 389.a1

Both chosen pairs have exact Kim coefficient ring Z/25 at q=5. PARI/GP independently verified good reduction, primality of the auxiliary integers, 25 divisibility of every ell-1 and #E(F_ell), and the local lines in the ordered rational basis P=(0,0), Q=(1,0). The table uses PARI's plus-symbol normalization and the least primitive roots. A change of normalization by a 5-adic unit preserves the reported valuation classes.

| Pair | Least primitive roots | Local slopes mod 25 | Determinant mod 25 | Mixed integer | D mod 25 | Time (s) |
|---|---|---|---:|---:|---:|---:|
| 5351, 10651 | 11, 7 | (1,17), (1,13) | 21 | 1960072 | 22 | 2.829 |
| 10651, 13151 | 7, 13 | (1,13), (1,8) | 20 | 9835300 | 0 | 6.219 |

The transverse pair gives another length-two mod-5 unit, 2, and hence the usual fixed-prime certificate. The equal-line pair has different local slopes modulo 25 although its two slopes agree modulo 5. Its mixed coefficient is **zero in Z/25**. Thus this pair does not realize a valuation-one certificate. The reported integer uses chosen log representatives. Dividing that integer by 25 cannot recover a third canonical digit because the coefficient ring for this pair has order 25.

Both Manin runs reproduced the direct PARI full-unit sum 22280 on (101,151), whose second digit is nonzero and whose residue is 5 modulo 25. That pair was a software control only. Each timed probe generated a fresh 390-entry table and used the existing C# Manin evaluator. The two test cases establish neither a general determinant-square identity modulo 25 nor a cofinite-prime conclusion.

To reproduce with Python on Windows, run the following from the Codex worktree, substituting the path to the installed PARI/GP executable.

~~~powershell
$gpExe = 'C:/path/to/gp.exe'
python verified_data/kurihara_length2_codex_audit/precision/run.py transverse --gp $gpExe
python verified_data/kurihara_length2_codex_audit/precision/run.py same-line --gp $gpExe
~~~

The input code hashes, raw GP table, direct control, local data and exact output are in each case's receipt and raw transcript. Preregistered deadline was 80 seconds per pair.
