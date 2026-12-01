# Full integer replay of the 140-pair grid

The native calculation enumerates every unit modulo \(n=\ell m\), using the even-symbol identity \(M^+(a/n)=M^+((n-a)/n)\) and the equality of the two discrete-log residues at \(a\) and \(-a\). The original 135 extra rows contain integer moments without full cell data. This replay retains the complete independently computed integer bin matrices for all 140 pairs.

PARI reconstructs the 390-entry level-389 even Manin table from the minimal curve and tests the native continued-fraction evaluator on 64 seeded unit numerators at each conductor. These checks include 448 cusps with conductor above the signed 32-bit limit. At 148 sampled cusps the numerator itself exceeds that limit. The table's SHA-256 agrees with the independent first-pair matrix runs, using the same serialization. [GP calibration](controls.json)

For each numerator the native kernel takes ordinary integer Euclidean quotients and sums the oriented projective-edge entries. The product \(\ell m\) and all range endpoints are constructed in Python and checked before narrowing to unsigned 32-bit values in C. All conductors are below \(2^{32}\). The convergent update uses a 64-bit product; its denominator is at most \(n\). A window accumulates the doubled plus symbols in signed 64-bit bin cells. A safe absolute bound is \(2\,\mathrm{WINDOW}\,(2\lceil\log_2(n)\rceil+1)\max|M_{\mathrm{edge}}|\), well inside that range. Python sums the cells, linear moments and integer mixed moments with unbounded integer arithmetic.

The fixed, disjoint windows partition the interval from 1 through \((n-1)/2\) for each conductor. The twelve-worker pool runs each one in a subprocess with a 75-second deadline. An interrupted run can reuse complete windows in its worktree-local scratch directory. Each durable range receipt gives the interval, unit count, exact moments, and elapsed time. Each row receipt gives final moments, units and the matrix hash. After verifying all rows, the driver removes the compiled DLL, object files, temporary windows and log lookup tables.

The compressed matrix archive is UTF-8 JSON compressed with zlib. Each object contains an ordered triple [q,l,m] and a flattened row-major matrix, indexed by the two least nonnegative discrete logarithms modulo q. Use Python's zlib.decompress to read it.

From the repository root:

~~~powershell
$p = 'verified_data/kurihara_length2_codex_audit/pairs/all_integers'
python -B "$p/verify.py"
~~~

For a new arithmetic replay, set BSD_GP and BSD_CC to the local PARI and Clang executables and use a fresh output folder inside this worktree. For example, run python -B recompute.py --output replay in this directory and then python -B verify.py --output replay. Both accept the same output folder. A new run uses the retained finite-field comparison in the parent folder. Its integer computation receives the curve, conductors and primitive roots. The archived integers and prior first-pair matrices are read only for final equality checks. Per-window time and row-completion order depend on the host. The offline verifier checks archive hashes, interval coverage, range count and moments, all integer rows and Tate values, all five first-pair matrices, and all lower-moment assertions.


**Completed results.** All 140 signed integer moments agreed. The computation covered 64,340,217,536 group elements in 1,411 windows. The largest modulus was 4,153,809,259. The 140 new matrices contain 83,468 integer cells. The maximum recorded native-process elapsed time was 1.811 seconds. [Summary](summary.json) · [Row receipts](rows.jsonl) · [Window receipts](windows.jsonl) · [Compressed matrices](integer_bins.json.zlib)

The first finalizer encountered a variable-name collision while hashing the archived input after all 140 completed rows had been recorded. The corrected finalizer recovered the per-window arrays, regenerated the summary and archive, replayed the 8,960 cusp controls, and passed the offline verifier.
