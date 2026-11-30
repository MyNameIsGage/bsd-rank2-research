# Two-prime Kurihara controls for 389a1

30 November 2026. For each \(q=5,7,11,13\), enumerate good auxiliary primes \(\ell\nmid389q\) with \(\ell\equiv1\pmod q\) and \(a_\ell\equiv2\pmod q\). Test unordered pairs in increasing order of their larger prime, breaking ties by the smaller prime. Stop at the first nonzero mixed residue. The receipt includes every preceding pair and its local group invariants. [Exact bins and local data](mixed.json) · [Auxiliary moduli and definition of the derivative](https://arxiv.org/html/2505.09121v1#S2.SS3.SSS3)

With \(n=\ell_1\ell_2\), use the least positive primitive root at each factor, \(j_i(a)=[\log_{g_i}(a)]_{0,\ldots,q-1}\), and form
\[
D_n=\sum_{a\in(\mathbf Z/n)^\times} M^+(a/n)j_1(a)j_2(a).
\]
Here \(M^+\) is the oriented plus symbol from infinity to the cusp, normalized by the Néron identity-component period on the minimal model \([0,1,1,-2,0]\). Both signs of every numerator are included. The plus Manin table has integral entries of gcd one. Both ray variables enter to the first power. Inverting both rays preserves the mixed residue. At each tested conductor, the ideal generated in \(\mathbf Z_q\) by the four integers \(\ell_i-1,\ell_i+1-a_{\ell_i}\) has valuation one. Thus \(D_n\bmod q\) gives the Kurihara number in this integral period convention. A unit rescaling of the period preserves primitivity.

| \(q\) | \(\ell_1,\ell_2\) | \(g_1,g_2\) | \(n\) | Exact \(D_n\) | \(D_n\bmod q\) |
|---:|---|---|---:|---:|---:|
| 5 | 41, 61 | 6, 2 | 2,501 | −6 | 4 |
| 7 | 113, 281 | 3, 3 | 31,753 | −2,730 | 0 |
| 7 | 113, 673 | 3, 5 | 76,049 | 1,668 | 2 |
| 11 | 397, 991 | 5, 6 | 393,427 | 37,852 | 1 |
| 13 | 131, 911 | 2, 17 | 119,341 | 3,256 | 6 |

Both factors at each nonzero row have one-dimensional rational \(q\)-torsion in the reduction. The zero control at \(q=7\) uses \(E(\mathbf F_{281})\simeq\mathbf Z/42\times\mathbf Z/7\), which qualifies under the two congruences and would be skipped by a condition requiring nonidentity unipotent Frobenius. These products are an alternative fixed-prime Selmer test. They supply no primitive mixed residue for a coefficient prime outside the four displayed and no leading-unit comparison for a prime conductor.

The Python implementation uses complete forward continued-fraction paths on the archived integral Manin edges. A separate GP implementation builds the normalized eigensymbol from the curve, evaluates each cusp directly, and checks the full \(q\times q\) integer bin matrix. Both implementations use the same model, classical symbol convention, path orientation and generators. The archived edge calibration originally came from PARI. The arithmetic error is zero in the displayed integer sums. From the repository root, set `BSD_GP` to the PARI/GP executable and run the following command to re-enumerate the primes, recompute all sums and verify the receipt. [Python implementation](pairs.py) · [Fresh GP symbols and finite groups](direct.gp)

~~~powershell
python -B verified_data/uniformity_lemma/kurihara/pairs.py
~~~
