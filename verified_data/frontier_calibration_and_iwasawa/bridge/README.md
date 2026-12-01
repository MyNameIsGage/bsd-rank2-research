# Comparing horizontal and cyclotomic derivatives

For 389a1 take the full real Néron period, the ordered points \((0,0),(1,0)\), and \(\chi_{\rm cyc}(\gamma)=1+q\). Write \(c_i=[T^i]L_q(E,T)\), \(R_\gamma=\mathrm{Reg}_q/\log_q(1+q)^2\), \(\epsilon=(1-\alpha^{-1})^2\). For a tame pair use positive discrete logs to the least primitive roots and \(D=b_\ell b_m\det(U)^2\), using the reduced Tate pairing at each prime. Each of the eleven selected pairs is transverse. The raw \(c_2\) differs from the horizontal scalar at all eleven primes. The normalized vertical quotient agrees with it modulo \(q\). At every one of these primes the stronger vertical identity \(c_2/(\epsilon R_\gamma)=1\bmod q^2\) holds. [All arithmetic rows](summary.json) · [Preregistered comparisons](plan.md)

| \(q\) | Auxiliary pair | \(\bar\delta=D\bmod q\) | \(\kappa\bmod q\) | \(c_2\bmod q\) | \(c_2\bmod q^2\) | \(R_\gamma\bmod q^2\) | \(\epsilon\bmod q^2\) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 5 | 41, 61 | 2 | 1 | 4 | 24 | 16 | 14 |
| 7 | 113, 673 | 1 | 1 | 5 | 33 | 48 | 16 |
| 11 | 397, 991 | 6 | 1 | 9 | 42 | 4 | 71 |
| 13 | 131, 911 | 3 | 1 | 3 | 81 | 113 | 74 |
| 17 | 1667, 5237 | 2 | 1 | 13 | 200 | 208 | 101 |
| 19 | 2243, 3877 | 2 | 1 | 8 | 255 | 155 | 351 |
| 23 | 1289, 3727 | 20 | 1 | 5 | 511 | 431 | 486 |
| 29 | 12007, 18329 | 17 | 1 | 5 | 701 | 676 | 587 |
| 31 | 2791, 9859 | 1 | 1 | 18 | 111 | 559 | 638 |
| 37 | 15541, 17539 | 36 | 1 | 10 | 898 | 1101 | 1335 |
| 41 | 11399, 16319 | 22 | 1 | 31 | 564 | 225 | 1168 |

The first nine pairs are fixed by the earlier data. The last two are the previous strict-layer pairs. We recomputed all eleven signed analytic sums and local Tate weights. A change of rational coordinates \(B\mapsto BM\) sends \(R_\gamma\) and \(D\) to \(\det(M)^2\) times their values. Consequently both \(\kappa\) and the normalized vertical quotient transform by \(\det(M)^{-2}\). Changing the cyclotomic generator to \(\gamma^u\) rescales each of \(c_2,R_\gamma\) by \(u^{-2}\) in rank two. These transformation laws identify a meaningful proposed comparison. An equality of Iwasawa characteristic ideals alone fixes neither normalized analytic unit. [Previous determinant calculations](../../../synthesis/equal_slope_determinant_analysis.md) · [Two later fixed pairs](../../selmer_determinant_and_sw49k/discovery/strict_pairs/README.md)

## Second horizontal digit and Tamagawa defect

A tame index with both \(q^2\mid\ell-1\) and \(q^2\mid\#E(\mathbf F_\ell)\) at its primes supports logarithms and weights over \(\mathbf Z/q^2\). All the groups below have cyclic \(q\)-Sylow subgroups. Choosing a point with order-\(q^2\) projection, we recomputed the coordinates of both rational points, the actual order-\(q^2\) reduced Tate pairing, and the complete signed mixed integer. A unit determinant fixes \(\kappa\bmod q^2\) from this higher-level measurement. [Registered lift](second-digit-plan.md) · [Registered Tamagawa prediction](tamagawa-plan.md)

| Curve | Ring | Auxiliary pair | Full integer | \(D\) | \(\delta\) | \(\kappa\) |
|---|---:|---|---:|---:|---:|---:|
| 389a1 | 25 | 5351, 10651 | 980036 | 11 | 11 | 1 |
| 389a1 | 25 | 10651, 13151 | 4917650 | 0 | 0 | undetermined |
| 389a1 | 49 | 9311, 24697 | 6563002 | 40 | 40 | 1 |
| 1141a1 | 25 | 3701, 5501 | 162205 | 11 | 5 | 5 |
| 1141a1 | 25 | 7151, 7451 | 374920 | 4 | 20 | 5 |

On 1141a1, the rational coordinates are \(P=(9,20), Q=(23,97)\). The Tamagawa product is 5, torsion is trivial and \(\Sha[5^\infty]=0\). The mod-5 control at 71 and 311 reproduces the mixed integer 1955 and a zero digit. Two independent full-rank supports at modulus 25 give a common scalar 5, the predicted first nonzero digit of the Tamagawa defect. The normalized vertical quotient on this same ordered pair agrees. Six full layers and two height precisions give \(c_2=2875\bmod3125,\ R_\gamma=2050\bmod3125,\ \epsilon=14\bmod125\), hence \(c_2/(\epsilon R_\gamma)=5\bmod125\). Dividing by \(5^2\) limits the vertical quotient to three digits. The two horizontal measurements see it through two digits. They describe this basis and curve. [First pair](tam-first.json) · [Held-out pair](tam-holdout.json) · [Vertical computation](tam-vertical.json) · [Underlying 5-primary proof](../../selmer_determinant_and_sw49k/discovery/README.md)

## Two irregular ordinary primes

At \(q=16231\) on 389a1 a fresh traversal of 263,429,130 unit disks in parent order gives \((c_0,\ldots,c_4)=(0,0,0,0,12954)\bmod q\). Every one of the 8,115 paired parents satisfied its exact Hecke relation. Every integer log bin agrees with the archived numerator-ordered computation and with its Fricke reflection \(j\mapsto-11702-j\). The independent existing certificate gives \(c_2/q=9534\bmod q\), \(R_\gamma/q=1930\bmod q\), \(\epsilon=10820\bmod q\), and \(9534=1930\cdot10820\bmod q\). These imply a unit normalized quotient even though the two residual leading quantities vanish. The previously known analytic \((\mu,\lambda)=(0,4)\) is reproduced. [Independent integer bins](irregular.json) · [Original description](../../../synthesis/prime16231_certificate.md)

An independent curve realizes the same obstruction **and** an explicit horizontal unit at one coefficient prime. On 433a1 (\([1,0,0,0,1]\), \(P=(0,1),Q=(-1,1)\)) the first transverse 13-pair selected from local data is 2081 and 3433. Its full signed integer is \(-191656\equiv3\bmod13\). Its Tate weights are 12,4 and its determinant is 3, giving \(D=3\) and \(\kappa=1\). Independently \(c_2=39\bmod169,\ R_\gamma=1196\bmod2197,\ \epsilon=705\bmod2197\). The first nonzero residual coefficient is \(c_4=12\bmod13\). Thus \(c_2\) vanishes in the field, \(c_2/(\epsilon R_\gamma)\equiv1\bmod13\), and there exists a transverse horizontal unit. [Preregistered secondary test](followup-plan.md) · [GP and integer sum](row-433-13.json)

For both curves, the rank is two, both points form a \(q\)-saturated lattice, \(q\) is nonanomalous and ordinary, the Tamagawa product and torsion are units and the \(q\)-adic representation is surjective. The archived geometric certificates give these hypotheses. Let \(f\) be a characteristic series. The ordinary algebraic leading-term theorem and Kato's divisibility give \(\operatorname{ord}_{T=0} f\ge2\) and \(L_q=f\,d\) with \(d\in\mathbf Z_q[[T]]\). A nonzero quadratic coefficient in \(\mathbf Z_q\) forces \(\operatorname{ord}_{T=0} f=2\) and finiteness of the individual primary part. The theorem then gives \(v_q([T^2]f)=v_q(\epsilon R_\gamma)+v_q(\#\Sha[q^\infty])\). Since \(v_q(c_2)=v_q(\epsilon R_\gamma)=1\), we obtain both \(\Sha[q^\infty]=0\) and \(v_q(d(0))=0\). The multiplier \(d\) is a unit of the Iwasawa algebra, so the measured \((\mu_{\rm an},\lambda_{\rm an})=(0,4)\) implies **\((\mu_{\rm alg},\lambda_{\rm alg})=(0,4)\)** at both primes. Ordinary order of vanishing at the origin is two in each case. Higher twists cannot certify \(\lambda_{\rm alg}=2\) for these examples. [Curve hypotheses](../../sw_exclusions/arithmetic.json) · [Regulator and fixed-prime bounds](../../sw_exclusions/certificate.json) · [Stein–Wuthrich, Theorems 6.1 and 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20)

More generally a rank-two horizontal unit under the appropriate injectivity hypotheses, with trivial rational \(q\)-torsion, establishes zero \(q\)-primary Sha. A unit \(\epsilon R_\gamma\) and unit Tamagawa factors then force an algebraic quadratic unit by the ordinary leading-term theorem. Conversely if \(\mu_{\rm alg}=0\), a positive algebraic leading valuation forces \(\lambda_{\rm alg}>2\). Zero analytic quadratic residue alone does not decide which case holds. Uniform control of the regulator, Selmer dimension or horizontal nonvanishing is additional arithmetic as \(q\) varies.

## Reproduction

For the horizontal calculations, the 390 integral Manin symbols of 389a1, the 434 rational symbols on 433a1 and the \(8\cdot164\) rational symbols on squarefree level 1141 come directly from PARI. At level 1141 the code indexes \(\mathbf P^1(\mathbf F_7)\times\mathbf P^1(\mathbf F_{163})\). Chinese remaindering gives a primitive denominator pair \((c,d)\) for each class. A Bézout relation \(uc+vd=1\) represents its oriented Manin path from \(v/c\) to \(-u/d\). Simultaneous sign reversal of the cusps preserves the plus symbol. The native evaluator sums all units by continued fractions and compares fifteen fixed test cusps for each support to PARI. The receipts hold the full integer histograms, both local Tate data rows, the period conversions and the path controls.

At vertical precision \(q^{d-1}\) with \(d\ge2\), use all unit disks modulo \(q^d\). For \(\omega\) of order \(q-1\) and \(u=\omega^a(1+q)^j\), the weight on a disk is \(\binom ji\bmod q^{d-1}\) in degree \(i<q\). The mass in the full period is
\[
\frac{\alpha^{-d}s(u/q^d)-\alpha^{-(d+1)}s((u\bmod q^{d-1})/q^{d-1})}{c_\infty}.
\]
The GP computation uses direct modular symbols and enumerates the torsion and principal-unit factors separately. The independent Python verification instead enumerates increasing numerators, recovers the logarithm via \(u^{q-1}\), evaluates each symbol from the recorded Manin edges, and recomputes all available moments in both precisions. The normalized regulator is evaluated at two GP precisions and checked against the separate Cartier/sigma census for 389a1. Timings vary across machines. Each newly executed GP call and full horizontal or irregular worker has an 80-second limit. Set BSD_GP to the system PARI/GP binary and optionally BSD_CC to a clang C compiler on Windows or a compatible C compiler on Unix.

~~~powershell
$dir = 'verified_data/frontier_calibration_and_iwasawa/bridge'
python -B "$dir/run.py"
python -B "$dir/run.py" --irregular
python -B "$dir/run.py" --level 433
python -B "$dir/second_digit.py"
python -B "$dir/tamagawa.py"
python -B "$dir/verify.py"
~~~
