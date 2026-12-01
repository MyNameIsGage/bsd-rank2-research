# Independent audit of all 140 mixed digits

The inputs are the minimal model \(y^2+y=x^3+x^2-2x\), \(P=(0,0)\), \(Q=(1,0)\), and the coefficient primes \(17,19,23,29,31\). The archived data used for comparison are pinned at Git revision 7084db8. No computation imports Claude's code. The plan records both tests and their limits.

## Finite-field predictions

The GP scan takes the first eight good primes \(\ell\equiv1\bmod q\) with \(q\mid d=\#E(\mathbf F_\ell)\), including prime powers dividing \(d\). At all 40 primes the rational \(q\)-torsion has dimension one. For the generator \(H\) of the largest cyclic factor returned by GP, \(T=[d/q]H\) has exact order \(q\). Trial multiplication computes \(x,y\) from \([d/q]P=xT,\ [d/q]Q=yT\). This chooses a local basis independently of the rational generators and Claude's coordinates. Let \(g\) be the least primitive root and \(\zeta=g^{(\ell-1)/q}\). The GP receipt stores \(H,T,x,y\), the reduced Tate pairing \(t_q(T,H)^{(\ell-1)/q}\), and its log \(b_\ell\) to base \(\zeta\). All logarithms are verified by exponentiation. These data are independent of the archived modular-symbol integers.

For each pair we predicted the full-period digit \(b_\ell b_m (x_\ell y_m-y_\ell x_m)^2\bmod q\). The component-period digit is twice this number. The two multipliers were fixed in advance, with no fitting to the 140 cases. All 140 rows match both recorded residues, including all ten zeros. The projective slopes of all 40 points agree with Claude's localized images and no zero row occurs. [140-row comparison](L-pairs.csv) · [GP output](L-gp.txt) · [Audit and archived-input fingerprints](L-result.json)

The raw ratio test in Claude's report has an exact explanation. Let \(\Delta_{ab}\) denote the minor on two local evaluation rows. On transverse pairs the component digit divided by \(\Delta_{ab}\) is \(2 b_a b_b\Delta_{ab}\) in the chosen coordinates. For \(i<k<j<l\), canceling the common nonzero local factors in the tetrad identity leaves
\[
 \Delta_{ij}\Delta_{kl}-\Delta_{il}\Delta_{kj}
   =\Delta_{ik}\Delta_{jl}.
\]
Thus, when the four crossed ratios exist, their equality holds precisely when one of the two omitted pairs has equal slopes. The test is unchanged by any rescaling of a local generator. The replay verifies both the projective-line criterion and every reported tally.

| \(q\) | Matches | Equal-line zeros | Tetrads passing / defined | First-pair exact component sum | Full digit |
|---:|---:|---:|---:|---:|---:|
| 17 | 28/28 | 4 | 25/48 | −455596 | 2 |
| 19 | 28/28 | 2 | 8/49 | −160090 | 2 |
| 23 | 28/28 | 2 | 12/53 | 269830 | 20 |
| 29 | 28/28 | 1 | 1/56 | 4765778 | 17 |
| 31 | 28/28 | 1 | 1/56 | −1541380 | 1 |

## Exact first-pair matrices

For each first pair a separate GP process reconstructs all 390 even Manin coefficients from the curve, evaluates 64 deterministic test cusps directly with mseval, and supplies every singleton symbol at both primes. The compiled C# loop enumerates half the units, applies evenness under \(a\mapsto-a\), and computes each cusp through its integer continued fraction. It accumulates the full \(q\times q\) integer matrix and the two marginals at ungrouped unit residues. Every entry in the five archived matrices agreed, covering 2,981 cells, five integer mixed moments and 320 direct cusp controls. Both exact marginals satisfy the Hecke norm relation on every nonzero residue class at both primes, using the independently evaluated singleton symbols. The five B*-result.json receipts contain the freshly generated matrices, full digit and subgroup counts.

The 135 remaining archive records publish exact mixed integers and lower-moment summaries. The second-stage [full integer replay](all_integers/README.md) independently enumerates the units and reconstructs all 140 full bin matrices, so it can check the integer lifts and all lower moments in addition to the weighted residue predictions. The five earlier small-conductor calibration sums were compared with the stated anchor values. The canonical PARI eigensymbol and finite-field routines are shared arithmetic dependencies with the report under audit.

## Replay

Set BSD_GP to the PARI executable. Use Python 3 and PowerShell 7. From the repository root run the following commands. Each certificate test recreates its own JSON receipt. The L test writes the local GP transcript and pair CSV and prints the JSON summary.

~~~powershell
$p = 'verified_data/kurihara_length2_codex_audit/pairs'
python -B "$p/audit_local.py" | Set-Content -Encoding utf8 "$p/L-result.json"
foreach ($q in 17,19,23,29,31) { python -B "$p/audit_bins.py" $q }
~~~

The initial GP parser rejected a prefix increment before any scan. Its error transcript is retained. A subsequent source-comparison check included two independent execution times in the arithmetic equality; it was corrected to compare all fields except elapsed time. The completed GP scan took 0.040 seconds. The five complete certificate processes took 1.225, 1.258, 1.032, 10.645 and 2.020 seconds.
