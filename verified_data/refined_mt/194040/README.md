# Split-prime calculation for 194040.cu1

30 November 2026. The positive-component-period symbol on the supplied minimal model gives $h/w^2=2\bmod5$ and $6\bmod7$ on the first twenty nonzero Kummer rows for each prime. The eight additional zero-determinant rows have zero quadratic digit. Both units represent $-8$. The analytic Sha input is 4. The finite Tamagawa product and the square of the rational torsion order are both 4. Both coefficient primes divide the conductor. The arithmetic calculation at the good auxiliary prime and the analytic Fourier calculation apply in this setting.

The minimal model is $[0,0,0,-456382227,-3752677112114]$. The basis is $(255990,129052966),(618065/16,385385049/64)$. There are two real components. We divide by the least positive real Néron period, half the full period in the archived interval. Cremona's entry 194040co6 gives optimality flag 0 and Manin constant 1 for this model. PARI's table-assisted calculation also returns 1. [Cremona's optimality and Manin data](https://raw.githubusercontent.com/JohnCremona/ecdata/master/opt_man/opt_man.190000-199999) · [Model, heights and period enclosure](../../nontrivial_sha/intervals/194040.cu1.json)

## Arithmetic and analytic inputs

The GP search enumerates primes $r=1\bmod q^2$ in order, counts points, checks both invariant factors and verifies that the complete division polynomial splits. A Weil-normalized basis and two reduced Tate pairings per rational point give the Kummer matrix as in the pinned audit. The file primes.jsonl includes every split row through the twentieth nonzero determinant.

Write $F(z)=\sum a_n e^{2\pi i n z}/n$, using the curve's exact Hecke coefficients. For $H=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\Gamma_0(N)$, the function $\Phi(H)=\operatorname{Re}(F(Hz)-F(z))/\Omega^+$ is an additive homomorphism. The difference is an integral around a closed modular path. The Manin constant 1 and rectangular Néron period lattice put $\Phi(H)$ in $\mathbf Z$. For $c>0$, substitute $z=(-d+i)/c$ to evaluate it from two Fourier values at height $1/c$. Upper triangular matrices have zero period. Factoring the transitions by integer matrix multiplication expresses every period for this curve in terms of matrices with $c=kN$, $1\le k\le12$. Inversion changes the period sign and multiplication by $-I$ preserves the period.

The coset script indexes $\Gamma_0(N)$ right cosets by projective bottom rows at the five prime powers. For each representative $G_i$ and $A=S,T$, write $G_i A=H G_j$. Since $T$ fixes infinity, the endpoint values $v_i=\operatorname{Re}F(G_i\infty)/\Omega^+$ satisfy $v_i-v_j=\Phi(H)$ on each $T$-orbit. Integrate these differences around each complete orbit, setting one constant to zero per cusp class. The $\infty$ and $0$ orbits use those same endpoints as origins. Their integrals at rank two are zero. For the oriented edge from $G_i\infty$ to $G_i0$, the adjusted value is $\Phi(G_i S G_j^{-1})+v_j-v_i$. The discarded cusp constants telescope on paths from infinity to $a/r$, since $\gcd(r,N)=1$ makes $a/r$ equivalent to 0. Average the adjusted cochain with its complex conjugate and store twice that cochain. The script checks every reversal and triangle relation. Intermediate adjusted edge values include the cusp coboundary.

## Numerical certificate

The rebuild generates exact $a_n$ with PARI up to $6(12N)=13,970,880$. For each $C=kN$ it groups the first $6C$ terms by $n\bmod C$ and uses an explicit mixed-radix discrete Fourier transform. The binary64 component-period constant is within $3\times10^{-18}$ of the archived period enclosure. The following bounds use IEEE binary64 round-to-nearest arithmetic. An absolute allowance of $10^{-285}$ in the final sums suffices for intermediate underflow.

- Deligne's bound and $d(n)\le2\sqrt n$ give $|a_n|/n\le2$, including bad factors. Each discarded Fourier tail is bounded by $2e^{-12\pi}/(1-e^{-2\pi/C})<4\times10^{-11}$.
- Complex roots of unity use integer quadrant reduction and Taylor polynomials of degrees 18 and 19 on $|x|\le\pi/4$. The truncation errors are bounded by $(\pi/4)^{20}/20!$. For binary64 unit roundoff $u=2^{-53}$ and $\gamma_s=su/(1-su)$, each component's Horner rounding error is bounded by $\gamma_{40}\exp(0.79)$, including rounded coefficients and $x^2$. Argument rounding adds less than $4u$. Complex absolute error is less than $2\times10^{-13}$.
- For damping, the degree-20 exponential on $|x|\le12\pi/64<0.59$ has truncation error below $0.59^{21}/21!$ and Horner error below $\gamma_{45}\exp(0.59)+4u$. Six squarings propagate relative error by a factor at most 64 to first order. Explicitly the final relative error is bounded by $(1+\delta)^{64}(1+u)^{63}-1$, where $\delta$ is the starting absolute error divided by $e^{-0.59}>0.55$. The resulting absolute error is below $2\times10^{-12}$. Division by $n$, multiplication and the six-entry accumulation add less than $20u$ times undamped coefficient mass.
- Each transform output traverses at most 22 stages with at most eleven inputs per butterfly. Against the incoming absolute coefficient mass, each stage adds at most $2\times10^{-13}+100u$ error per unit mass, allowing for complex multiplication and up to eleven additions. The product of the corresponding stability factors bounds total absolute error, including damping and binning, by $8\times10^{-12}$ per unit of undamped mass.
- Each computed undamped mass was below 1,428. Summing at most 13,970,880 nonnegative inputs introduces relative error below $\gamma_{13970882}<2\times10^{-9}$. Even using a mass bound of 50,001, two Fourier evaluations divided by $\Omega^+>0.0163$ have combined normalized error below 0.001. The period's own error contributes less than $2\times10^{-9}$ to this bound.

All computed transition periods were within $1.18\times10^{-12}$ of integers before the 0.001 allowance. The intervals therefore select unique integers independently of the proposed leading unit. Integer edges and bin sums then have zero residue error. The search and analytic routine share the curve, auxiliary prime and chosen primitive root. The arithmetic determinant enters only the final diagnostic ratio.

## Bin sums and controls

The C routine follows continued-fraction denominator pairs. The real cochain is even. The Fricke involution at level $N$ and root number $+1$ pair $a$ with $-(Na)^{-1}\bmod r$ with the same symbol. Each four-element sign/Fricke orbit, or two-element fixed orbit, is counted in its correct bins. The stored twice-edge accounts for both $a$ and $-a$. The bins sum all $r-1$ units. Weights $\binom{-j\bmod q}{k}$ give the three digits. The largest $r$ is below seven million, the maximum absolute twice-edge is 1,120 and a Euclidean expansion has at most $2\lceil\log_2 r\rceil+1$ terms. The signed 64-bit accumulators have ample range.

The direct-control script independently brackets each of 46 ordinary symbols of denominators 13, 17 and 19 using Fricke continuation at height $1/(r\sqrt N)$, rational trigonometric and exponential enclosures, and the archived Néron period. All intervals select the integer read from the coset computation. The implementations share the model, PARI Hecke coefficients, Fricke identity and Néron normalization. The controls bypass the coset construction, transition-period DFT and continued-fraction summation. [Wuthrich's numerical integration method](https://www.maths.nottingham.ac.uk/plp/pmzcw/download/modsym.pdf)

## Replay

Run from the repository root. The build used PARI/GP 2.19.1, Python 3.13.16 and NumPy 2.5.5. The bin evaluator uses the project's native C compiler helper. On the original PC the NumPy-enabled Python was in the existing OpenBB virtual environment.

~~~sh
gp -fq verified_data/refined_mt/194040/search.gp > verified_data/refined_mt/194040/primes.jsonl
python -B verified_data/refined_mt/194040/rebuild.py --gp gp --edges /tmp/194040-edges.i16 --receipt /tmp/194040-edge-receipt.json
python -B verified_data/refined_mt/194040/sum.py --edges /tmp/194040-edges.i16
python -B verified_data/refined_mt/194040/direct_control.py --gp gp
~~~

For a bins-only replay use the archived edges.i16.zlib as the edges argument. This is a zlib-compressed array of little-endian signed 16-bit integers. The uncompressed SHA-256 appears in bins.json. A second arithmetic search and an archived-edge replay each reproduced their complete receipts.

On the original Windows host, these PowerShell commands perform the full replay and compare the packed-edge and rebuilt-edge bin receipts.

~~~powershell
$d = 'verified_data/refined_mt/194040'
$gp = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
$npPython = 'C:/Users/BanyAI/openbb-terminal/openbb-terminal/.venv/Scripts/python.exe'
& $gp -fq "$d/search.gp" | Set-Content -Encoding ascii "$d/primes.jsonl"
& $npPython -B "$d/rebuild.py" --gp $gp --edges "$env:TEMP/194040-edges.i16" --receipt "$env:TEMP/194040-edge-receipt.json"
python -B "$d/sum.py" --edges "$env:TEMP/194040-edges.i16" --output "$env:TEMP/194040-rebuilt-bins.json"
python -B "$d/sum.py" --edges "$d/edges.i16.zlib" --output "$d/bins.json"
if ((Get-FileHash "$env:TEMP/194040-rebuilt-bins.json").Hash -ne (Get-FileHash "$d/bins.json").Hash) { throw 'Bin receipts differ' }
python -B "$d/direct_control.py" --gp $gp
~~~
