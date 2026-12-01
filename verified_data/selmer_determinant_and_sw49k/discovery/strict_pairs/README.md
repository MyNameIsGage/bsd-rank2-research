# Strict single-q-layer pairs at 37 and 41

The rational rows were selected in [G1](../G1.json) before examining the modular-symbol sums. Both auxiliary primes of each pair satisfy \(q\parallel\ell-1\) and \(q\parallel\#E(\mathbf F_\ell)\). The [prediction](plan.md) was that the mixed digit equals \(b_\ell b_m\det(U)^2\bmod q\) in full real Néron period normalization. The two new complete all-unit sums give the following.

| \(q\) | \((\ell,m)\) | Local weights | \(\det U\) | Signed full-period integer | Digit | Normalized ratio |
|---:|---|---|---:|---:|---:|---:|
| 37 | 15541, 17539 | 3, 36 | 5 | −767640 | 36 | 1 |
| 41 | 11399, 16319 | 25, 27 | 9 | −6214717 | 22 | 1 |

The script uses fresh GP local pairings, least primitive roots, a 390-entry modular-symbol cochain and 18 direct GP cusp controls per conductor. The previously checked all-integer kernel sums exactly 272,540,520 and 185,992,564 unit contributions. Its plus-symbol is normalized by the connected-component period; division by two converts the signed integer to the full real period on 389a1. The committed receipts retain all \(q^2\) integer bins and the elapsed time and range of each window. Each GP process and native worker has a 70-second deadline. These observations concern two fixed coefficient primes. A cofinite determination requires control of the additional Selmer classes and of analytic primitivity as \(q\) varies. [37](q37.json) · [41](q41.json)

Run the arithmetic with Python, passing the path to GP. Run verify.py to check the committed bin sums, coverage, weights and ratios independently of GP and the native cache.

~~~powershell
$dir = 'verified_data/selmer_determinant_and_sw49k/discovery/strict_pairs'
python -B "$dir/run.py" $gpExe
python -B "$dir/verify.py"
~~~
