# Two ordinary tame witnesses on 389a1

The GP program starts with the minimal model, two rational points, and the requested \(q,r\). It proves primality, checks the progression, counts the curve at \(q,r\), obtains the group factors, and finds the least primitive root \(g\) and \(\log_g389\). For each residue modulo \(q\) it selects four exponents before evaluating the symbols, for 556 and 596 distinct test points. It compares PARI's modular symbol from infinity to \(a/r\) with a continued-fraction sum from a fresh 390-edge Farey cochain. It independently checks the symbol at \(-a\) and \(-(389a)^{-1}\), and both ray-bin labels. The PARI msfromell plus symbol is common to the direct and Farey evaluations.

| \(q\) | \(r\) | \(a_q\) | \(\#E(\mathbf F_q)\) | \(g\) | \(h_r\) | \(w^2\) |
|---:|---:|---:|---:|---:|---:|---:|
| 139 | 611181424853 | 16 | 124 | 2 | 57 | 41 |
| 149 | 1042156455871 | 10 | 140 | 3 | 126 | 86 |

**Bin reconstruction.** The 64 archived range records in each case form consecutive intervals. The number of paired half-group orbits plus reconstructed Fricke fixed points exhausts the half-group. Direct PARI evaluates the two fixed points at 139 and the one at 149. Their component-symbol values are \(8,2\), and \(0\), respectively. After doubling for plus symmetry, all 139 and 149 bin totals agree individually with the archived final arrays. Their integer quadratic moments are \(-958587450\) and \(2273310708\). Each constant sum is zero exactly and both linear moments vanish modulo the specified prime. The checks sample fresh cusps and reuse the archived block sums for full-bin assembly.

**Independent local prediction.** To construct \(U,V\in E[q](\mathbf F_r)\), the program tries rational finite-field points in increasing \(x\), extracts exact \(q\)-torsion by point order, and requires a nontrivial Weil pairing. It then computes reduced Tate logarithms \(A_{ij}\) for \(U,V\) against \(P,Q\) in the common base \(g^{(r-1)/q}\), and \(e\), the log of the Weil pairing of \(U,V\). The square \((\det A/e)^2\) gives 41 and 86, respectively. The recorded modular moments agree with \(-2w^2\) at both ordinary coefficient primes. This tests the proposed extension of the component-period singleton normalization at two new \(q\). The pairing calculation uses only local curve arithmetic. The archived bin moments themselves require no leading-unit assumption.

**Progression search.** A separate GP pass checking primality, trace, and group factors in 15 windows of 513 progression indices recovered every listed hit and matched the archived hit list inside each tested window. Archive interval coverage and prime totals agree. The first reported hit was confirmed in each archive. Minimality across all intervening indices still rests on the original scan. A fresh trace sweep through 3000 found the supersingular coefficients \(107,599,1049,2957\) above 3.

From the repository root with BSD_GP pointing to a PARI/GP installation, the three commands below regenerate the transcripts and result JSON. The --gp option can also supply an executable path. Each child process has a 75-second timeout. The two final-bin files, two sets of superblocks, and two progression archives are read as Git blobs pinned to peer commit 7084db8. Python reads the archived data without importing the peer implementation.

~~~powershell
python -B verified_data/kurihara_length2_codex_audit/witness/run.py 139
python -B verified_data/kurihara_length2_codex_audit/witness/run.py 149
python -B verified_data/kurihara_length2_codex_audit/witness/scan.py
~~~
