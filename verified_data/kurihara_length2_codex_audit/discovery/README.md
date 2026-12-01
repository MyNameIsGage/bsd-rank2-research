# The extra Selmer-class obstruction

D1 enumerates nonidentity-unipotent auxiliary primes and records rational Kummer rows for both curves. On 53295337.a1 the independent repository 3-descent and signed upper bound give dimension four, including the two rational Kummer classes. This is a statement about the actual residual Selmer group. [Descent and upper bound](../../../synthesis/nontrivial_sha_benchmark.md)

D2a–c evaluate all unit cusps at the stated product of two primes. The composite-conductor program reuses the period and error enclosures of the [fixed-prime Fourier certificate](../../ota_audit/benchmark_moments.py). For every unit \(a\bmod n\), put \(b=-(Na)^{-1}\bmod n\). Splitting the integral at height \(1/(n\sqrt N)\) and using the Fricke relation expresses its doubled real part as the sum of two damped Fourier series at \(a,b\). The identity requires \((a,n)=(N,n)=1\) and holds for composite \(n\). The cusp pair \(\{a,-a\}\) contributes one lattice integer because the prime-level cusp is rational, there is no rational torsion, and the semistable optimal curve has unit Manin constant. Each term was uniquely enclosed with an outward rational error bound, then classified by the two discrete logs. Fractions with a common factor with \(n\) were skipped. Generator bases and the exact \(3\times3\) integer bin matrices are in the three result files. The maximum interval width was less than 0.019 of one integer.

D3 is an independent direct PARI plus-symbol sum on 389a1 at the same coefficient prime. The real-period conversion on 389a1 is \(1/2\); on 53295337.a1 it is one. Comparison is by nonvanishing and uses no identification of the two curves' absolute periods.

H139 and H149 compute the full-period ordinary cyclotomic quadratic digit from every unit residue \(u\bmod q^2\). On the trivial character branch with generator \(1+q\), the exponent is \(j(u)=-((u^{q-1}-1)/q)\bmod q\), with exponentiation first performed modulo \(q^2\). The binomial \(\binom j2\bmod q\) is constant on each such disk for odd \(q\). For the ordinary unit root \(\alpha\equiv a_q\bmod q\), the mass on the disk is \((\alpha^{-2}M^+(u/q^2)-\alpha^{-3}M^+((u\bmod q)/q))/2\). The named \(r\)'s, their tame symbols and their archived bins do not enter. Output columns are coefficient prime, trace, unit-disk count, raw upper and lower weighted sums, full \(c_2\), normalized regulator, Euler factor, quotient, and regulator precision. The regulator for the certified rational basis is computed twice and divided by \(\log(1+q)^2\).

## Replay

From the repository root in PowerShell, set the GP path and run:

~~~powershell
$gpExe = 'C:/path/to/gp.exe'
$d = 'verified_data/kurihara_length2_codex_audit/discovery'
foreach ($tag in 'D1','D3','H139','H149') { python -B "$d/run_gp.py" $tag $gpExe }
foreach ($tag in 'D2a','D2b','D2c') { & "$d/composite.ps1" $tag $gpExe }
~~~

Each GP probe and the full composite-cusp processes have the deadlines stated in their plans. The D2 startup and stack-warning retries are documented in the diagnostic. The row outputs use the unit convention described above. [Higher-precision test](../precision/outcomes.md) · [Four-class localization](../selmer4/result.json)
