# Exact mixed sums and localization tests

The files train.json, holdout.json and extension.json contain full integer bins in lexicographic order, with the discrete log of the actual cusp numerator as the first through last base-3 coordinates in ascending order of prime factors. Each sign pair contributes once using the doubled real symbol. All lower and degree-four inputs were computed from the same certified level-53295337 cochain. See [the normalization and proof](../../../synthesis/length4_and_sw_extension.md).

For path index \(y\) the Euclidean remainders starting at \((n,y)\) give the symbol of \(\pm y^{-1}/n\). Thus the bin uses \(-\log_{g_\ell}(y)\). At conductor 27 the two orientations differ and the implemented one agrees with the independent direct Fourier check. The orientation-independent degree-four scalar control used the opposite local representatives. [Orientation replay](../cochain/orientation27.json) · [Scalar control](../cochain/scalar_crosscheck.json)

For a factor \(\ell\) removed from \(n\), set \(m=n/\ell\), and let \(e\) be the logarithm vector of \(\ell\) at the remaining primes. Summing the removed bin coordinate leaves the integer \(a_\ell B_m(j)-B_m(j+e)-B_m(j-e)\) by the weight-two Hecke distribution relation. The verifier checks every marginal, the size of every fiber, the central zero, all smaller digits, determinants and Tate weights, and the three independent earlier two-prime Fourier bin matrices. The mixed coefficient only depends modulo 3 on the representatives chosen for each local discrete log.

Use Python with assertions enabled and a C compiler supported by the repository’s finite-layer helper. From the worktree root, after the [cochain reconstruction](../cochain/README.md), run the commands below. Pass your local GP executable in place of the PowerShell variable. Each conductor worker has an 80-second limit. The summary and finite-conductor enumeration can be replayed from the committed receipts independently of the large cache.

~~~powershell
$dir = 'verified_data/length4_and_sw_extension/quartets'
python -B "$dir/run_weights.py" $gpExe
python -B "$dir/run.py" --stage train
python -B "$dir/run.py" --stage holdout
python -B "$dir/run.py" --stage extension
python -B "$dir/verify.py"
python -B "$dir/minimum_conductor.py" $gpExe
~~~
