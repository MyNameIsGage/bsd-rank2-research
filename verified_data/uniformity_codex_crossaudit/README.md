# Independent split-prime audit receipts

The only mathematical inputs in `spotcheck.gp` are the models, rational points, and predicted residues in Part 2 of `synthesis/uniformity_claude_audit.md`. All scripts in this directory were written for this audit. The production sum uses the PARI rational plus-eigensymbol as shared input, a newly constructed table on the projective line modulo the conductor, and independent continued-fraction path evaluation. Claude's implementation and per-prime data are not inputs.

From this directory in PowerShell, set `$gpExe` to a local PARI/GP executable. The run here used GP 2.19.1 with executable SHA-256 `313c8ede2498f623c69b8c5de29b578c7d3a172f9c8c55f6189f1b8786651725`. Give the 13120 job an 8 GB stack. The earlier 2 GB attempt stopped in symbol initialization before computing any row and is preserved in `initial_2G_13120.txt`. An intermediate 8 GB run was stopped during edge construction after period calibration. The final script constructs the rational endpoints before calling the evaluator to avoid copying the large symbol context in GP. Both final runs use that same script.

~~~powershell
$env:AUDIT_CONDUCTOR = '1325'
& $gpExe -fq -s 2G spotcheck.gp 2>&1 | Tee-Object run_1325.txt
if ($LASTEXITCODE) { throw '1325 audit failed' }
$env:AUDIT_CONDUCTOR = '13120'
& $gpExe -fq -s 8G spotcheck.gp 2>&1 | Tee-Object run_13120.txt
if ($LASTEXITCODE) { throw '13120 audit failed' }
python -B verify_transcripts.py | Set-Content -Encoding ascii rows.csv
if ($LASTEXITCODE) { throw 'receipt verification failed' }
~~~

## Interpreting the logs

- Each `PERIOD` row gives the numerator and modular inverse, exact plus-symbol on the closed path, Fourier cutoff, absolute discrepancy, and an upper bound for the omitted tail. For \(\rho=\exp(-2\pi/N)\), summing to \(K=8N\) bounds the tail of the difference divided by the real component period by \(4\rho^{K+1}/((1-\rho)\Omega_0)\), since \(|a_n|\le d(n)\sqrt n\le 2n\). The period checks use floating-point arithmetic. The Manin paths, bins, moments and pairings use exact arithmetic.
- Each `ROW` lists the prime, least primitive root, group order, group invariant factors, Weil-pairing logarithm of the torsion basis, \(2\times2\) matrix of logarithms of the reduced Tate pairings with \(P,Q\), seven rational bin totals, \(H\), \(h\), \(w^2\), and the ratio (a dash denotes a zero denominator). Exponents are taken relative to \(\zeta=g^{(r-1)/7}\). For torsion basis \(A,B\) and logarithm \(\epsilon=\log_\zeta e_7(A,B)\), the determinant of the Tate matrix divided by \(\epsilon\) gives the Kummer Weil logarithm up to sign. Its square is independent of that sign.
- Each `PASS` row gives conductor, number of primes \(r\equiv1\bmod49\) of good reduction scanned, number surviving \(49\mid\#E(\mathbf F_r)\), number eligible, number with independent Kummer vectors, number with dependent Kummer vectors, and wall time in milliseconds. Every eligible prime is retained in order until at least five independent rows and one dependent row have been included. Full rational 7-torsion is checked by group invariants and by splitting the division polynomial.
- The seven bins have index \(j=(-\log_g a)\bmod7\). Evenness permits combining the paths for \(a\) and \(-a\). The sum \(\sum_{j=0}^6\binom j2 B_j\) gives \(H\). The transcript verifier recomputes this sum, the cardinality from the invariant factors, the squared pairing determinant, and the residue and ratio columns. Its CSV output collects exactly the verified rows.
