# Complete twelve-prime quartic census at 3 on 53295337.a1

This census uses all 495 unordered four-element subsets of the same twelve eligible primes \(13,19,31,37,43,103,109,157,163,271,307,313\). Each row includes the signed mixed integer, its reduction, the localization rank and the Tate-weighted determinant prediction. The [CSV](rows.csv) is in ascending order of conductor. The [summary](summary.json) reports the 162 previously measured and 333 additional rows separately. These counts apply to this twelve-prime slate.

| Group | Quartets | Rank-four units | Rank-three zeros | Rank-two zeros |
|---|---:|---:|---:|---:|
| Previously measured | 162 | 82 | 77 | 3 |
| New conductors | 333 | 199 | 132 | 2 |
| Complete slate | 495 | 281 | 209 | 5 |

All 495 Tate-weighted predictions passed. Of the 281 units, 139 are 1 and 142 are 2. The direct sweep evaluated 9,049,707,904 contributing sign pairs across 4,234 windows. The longest window took 3.689 seconds. The 333 new conductors account for 8,930,718,848 of these sign pairs. [Run metadata](run.json)

## Direct arithmetic

Use the positive full Néron period \(\Omega\) and the primitive roots in the [local data](../../length4_and_sw_extension/quartets/weights.json). For each sign pair of units \(a,-a\bmod n\), the integer symbol is \(2\operatorname{Re}F(a/n)/\Omega\). The representative of a logarithm is in \(\{0,1,2\}\). The signed lift is the sum of the symbol times the product of the four logarithm representatives. Thus any zero-log coordinate makes the contribution exactly zero as an integer. The 16 nonzero-log cells suffice for the entire signed lift, before reduction. The [paired cochain construction](../../length4_and_sw_extension/cochain/README.md) certifies every integral Manin edge on the prime-level projective line.

The [native evaluator](sparse.c) iterates \(1\le y\le(n-1)/2\) and takes the Euclidean path for \((n,y)\). Its cusp numerator is \(\pm y^{-1}\). Two periodic bit masks skip exactly the zero-weight arguments. The remaining exponents are the negative logarithms of \(y\). At consecutive remainders \((x,z)\), the summand is the archived edge at \(x z^{-1}\bmod N\). The infinity edge at \(N\mid z\) and the zero edge both evaluate to zero. A short integer lookup table stores every Euclidean suffix with \(0<z<x<1024\). Filling it in increasing order of \(x\) uses exactly the same edge plus the already computed suffix for \((z,x\bmod z)\). Signed 16-bit suffix entries are sufficient by the Fibonacci bound on the number of steps and the signed-byte edge bound. The largest conductor is \(4,244,627,743<2^{32}\); all numerators and remainders are unsigned, and modular products and signed cell sums use 64 bits. Even 48 edges of absolute value 127 on every contributing path at the largest conductor would give cell sums fitting in signed 64 bits.

Every computation reads only the signed edge table, its inverses, the conductor and primitive roots. The driver verifies both archived whole-array hashes before releasing production windows. It compares the exact 16-cell vector of each of two reference conductors as a calibration. Every line of [the window transcript](windows.jsonl) records the conductor, start inclusive, stop exclusive, 16 signed bin sums, 16 counts and elapsed native seconds. The coordinator enforces an 80-second response timeout per window. The verifier checks gap-free coverage of the entire sign-representative interval and the Chinese remainder count \(\varphi(n)/(2\cdot81)\) for each nonzero-log cell. A separate single-cusp evaluator uses Python modular inverses at every edge and tests all 16 C bin slots individually for 236 cusps, including exceptional projective rows and unsigned conductors above \(2^{31}\). [Single-cusp controls](cusp_controls.json)

## Full-grid reconstruction and checks

The [additional lower grids](lower.json) were independently computed from **all** unit sign representatives with the earlier complete-bin evaluator. Together with the earlier proper divisors these give all 12 singleton, 66 pair and 220 triple grids. To reconstruct a zero-coordinate cell at level \(n=m\ell\), let \(e\) be the positive log vector of \(\ell\) in the coordinates of \(m\). The sum over the \(\ell\)-coordinate is exactly
\[
a_\ell B_m(j)-B_m(j+e)-B_m(j-e).
\]
In fact the \(\ell\)-Hecke relation includes all \(\ell\) lifts of a cusp of \(m\), as well as the cusp with numerator multiplied by \(\ell\). The removed nonunit lift accounts for the opposite log shift. Subtract the two nonzero-coordinate cells from this marginal. Ordering all cells by increasing number of zero coordinates makes this an explicit recursion. The compressed [full grids](full_grids.i64le.zlib) contain 81 signed little-endian 64-bit integers per row in the order of rows.csv, ordered lexicographically in the four log coordinates. The 16 nonzero-log cells are direct sums. The 65 other entries are reconstructed.

The [offline verifier](verify.py) checks all four possible removal directions. It also checks the exact integer Fricke identity at every cell. For \((n,N)=1\), the split-path Fricke relation gives the same real paired symbol at \(a/n\) and \(b/n\) for \(b\equiv-(Na)^{-1}\bmod n\), because the Fricke eigenvalue of this curve is \(-1\). Since \(\log(-1)=0\bmod3\), this gives \(B_n(j)=B_n(-\log N-j)\). The reflection supplies an independent check relating the directly evaluated cells to each other or to the reconstructed cells. It is compared on all 40,095 quartic cells. All 13,122 entries of the old 162 grids are compared against their complete direct sums as integers.

## Reproduction

From the repository root, use Python 3.11 or newer with assertions enabled. This offline command checks the recorded maximum against the archived transcript and verifies the arithmetic using only versioned inputs.

~~~powershell
$dir = 'verified_data/selmer_determinant_and_sw49k/quartets'
python -B "$dir/verify.py"
~~~

For a full recomputation, use a disposable checkout and preserve the archived CSV, grid archive and summary. Start with an empty or absent windows.jsonl in that checkout, since compute.py resumes from completed rows. Installations with PARI/GP and Clang on PATH can locate them as below. Otherwise set the variables to the absolute paths of the installed executables. On Windows, Clang must support the x86_64-w64-windows-gnu target and have LLD available. On Unix, the existing compiler helper also supports a compatible cc. The cochain rebuild supplies the ignored edge and inverse tables from the earlier [certified reconstruction](../../length4_and_sw_extension/cochain/README.md). Skip that command if the two certified cache files are already present.

~~~powershell
$dir = 'verified_data/selmer_determinant_and_sw49k/quartets'
$gpExe = (Get-Command gp -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
$env:BSD_CC = (Get-Command clang -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
python -B verified_data/length4_and_sw_extension/cochain/rebuild.py --gp "$gpExe"
python -B "$dir/compute.py" --workers 8
python -B "$dir/lower.py"
python -B "$dir/cusp_controls.py"
python -B "$dir/verify.py" --fresh-timings
~~~

The fresh-timings mode requires every window to meet the same 80-second deadline. It prints the new observed maximum and checks all deterministic summary fields, CSV rows and uncompressed grid bytes against the archived outputs. The optional write mode can then record the new timing in the replay checkout.
