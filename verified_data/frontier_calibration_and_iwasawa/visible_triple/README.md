# The rank-three visibility partner at conductor 44671

For \(F\colon y^2+xy=x^3-x^2+234x+256\) (196794bj1), the full-period signed Kurihara integer at \(11\cdot31\cdot131=44671\) is **12067**, giving **2 modulo 5**. The Tate-weighted determinant on the recorded rational generators is 1. The quotient therefore equals the predicted odd-rank value \(-8\bmod5\), where 8 is the Tamagawa product. On its rank-one visibility partner 196794cd1 the independently evaluated signed integer is 44452, also 2 modulo 5. Their residue ratio is 1. Each curve uses its own real Néron period. [Registered prediction](plan.md) · [Integer grids](result.json) · [Partner computation](../rank1/fourier.json)

| Support | Full signed integer on \(F\) | Residue modulo 5 |
|---|---:|---:|
| 11 | −10 | 0 |
| 31 | 20 | 0 |
| 131 | 55 | 0 |
| 11, 31 | 95 | 0 |
| 11, 131 | −845 | 0 |
| 31, 131 | −320 | 0 |
| 11, 31, 131 | 12067 | 2 |

The least primitive roots are 2, 3 and 2. On the ordered generators \((2,26),(-1,5),(29,161)\), PARI independently gave localization determinant 1, product of the three Tate weights 1 and weighted square 1, all modulo 5. The local group orders are 15, 40 and 120. PARI confirmed rank bounds \([3,3]\), sign \(-1\), trivial torsion and Tamagawa product 8. The published curve database records rank three, these same generators and analytic Sha quotient one. [PARI controls](controls.json) · [Pinned Cremona data](sources.json)

## Certification

The calculation uses the rank-one [Fricke Fourier implementation](../rank1/triple.py) with the partner's own curve, Fourier coefficients, period and integrality proof. The direct trace calculation on \(F\) took 150 bounded GP jobs covering all 6,841,648 primes through 120 million. The Hecke recurrence builds the coefficients from those prime traces. The first thousand match PARI's separately generated coefficient vector. At the triple, 120 million terms enter the Fourier sum, and the recorded absolute coefficient weight is less than 1497. Exponential tail, binary64 accumulation and fixed-point CRT Fourier-transform bounds in the shared [error analysis](../rank1/README.md) give an absolute error less than \(5\cdot10^{-7}\) per real Fourier primitive. The stored interval for the full real period has width \(10^{-35}\) and contains the independent GP period. [Trace hashes](traces.json) · [Period and bounds](result.json)

The discriminant of \(F\) is negative, so the positive real period is the full period \(\Omega_F\). At a pair of opposite cusps the full-period symbol is \(2(R(a)-R(b))/\Omega_F\), with \(b=-(196794a)^{-1}\bmod n\). The rank-one partner has two real components, so its analogous denominator in the paired difference is its connected period. The period conversion on \(F\) was applied before integer recognition.

For every \(n\) above, the cusp of denominator \(n\) is equivalent to 0 on \(X_0(196794)\), and the integral at 0 vanishes by the functional equation. Under the modular parametrization the remaining integral lies in the period lattice after multiplication by its Manin constant \(c\). Twice the real part of any period belongs to \(\Omega_F\mathbf Z\). The curve is the optimal member of its two-curve isogeny class because it has the smaller modular degree, 172800, while the other member has degree 518400. The conductor \(2\cdot3^2\cdot13\cdot29^2\) is cube-free. Thus \(c\mid172800\), and the normalized *paired* symbol lies on \((1/172800)\mathbf Z\). Every individual interval contained exactly one grid point, and in every case it was an integer. This bound uses the full modular degree and requires no Manin-constant-one assumption. There were 19,500 such paired symbols at the largest conductor. Separate direct GP Fourier computations reproduce all three signed singleton sums. [Manin constant and modular degree, Theorem 1.2](https://ems.press/journals/jems/articles/12390825) · [Degree records](sources.json) · [Integral recognition](compute.py)

With the ratio fixed at the observed top digit, a subsequent [registered test](comparison-plan.md) compared all log-bin sums. Every one of the 125 bins on the triple and all 90 bins on the six proper nonempty supports agree modulo 5 between the two curves. This is a finite congruence of the period-normalized modular elements. It gives no comparison of their independently defined global Cassels–Tate volume on all conductors. [Per-support comparison](comparison.json)

## Reproduction

Set BSD_GP to the installed PARI/GP executable. The Fourier calculation also uses the same NumPy and Numba dependencies as the partner computation. Trace and coefficient caches are untracked and can be regenerated. Each GP process has a 70-second timeout. The offline comparison needs only Python and the versioned receipts.

~~~powershell
$dir = 'verified_data/frontier_calibration_and_iwasawa/visible_triple'
python -B "$dir/build_traces.py" $env:BSD_GP
python -B "$dir/compute.py" --gp $env:BSD_GP
python -B "$dir/verify.py"
~~~
