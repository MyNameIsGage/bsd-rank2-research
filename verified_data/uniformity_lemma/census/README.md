# Cartier and sigma census to one million

30 November 2026. The sieve covers every prime from 5 to 1,000,000 inclusive. The 78,496 prime labels consist of 78,423 good ordinary primes, 72 supersingular primes and the split multiplicative prime 389. The normalized scalar regulator on the good ordinary locus has valuation zero at 78,396 primes, valuation −2 at all 26 anomalous primes, and valuation one only at 16,231. The extension above 200,000 adds 60,482 ordinary primes. None has positive valuation. [Per-prime data](regulators.csv) · [Counts and exceptional digits](summary.json) · [Independent checks](checks.json)

## Exact inputs and output precision

Use the minimal model \(y^2+y=x^3+x^2-2x\), differential \(dx/(2y+1)\), and ordered rational basis \(P=(0,0), Q=(1,0)\), with \(P+Q=(-2,-1)\). Put \(L=\log_q(1+q)\) and divide each Stein–Wuthrich height by \(L\) before forming the Gram determinant \(R_\gamma\). The columns `scale_exponent` and `modulus_exponent` give \(e,k\) in the exact congruence \(q^eR_\gamma\equiv\texttt{R_scaled}\pmod{q^k}\). Empty regulator cells mark reductions outside the ordinary scalar definition. [Height derivation and period conventions](../../../synthesis/uniformity_wall_assault.md)

For \(f=x^3+x^2-2x+1/4\) and \(j=(q-1)/2\), [the original Cartier recurrence](../../uniformity_wall/cartier.c) computes \(A=[x^{q-1}]f^j\) and \(B=[x^{q-2}]f^j\) mod \(q\). Its implementation also covers the larger interval. The largest coefficient products and the three-term sum have magnitude below \(4(q+1)^2\) after the displayed intermediate modular reductions, less than \(4.1\times10^{12}\) throughout this interval. At \(q\ge17\), Hasse's bound \(2\sqrt q<q/2\) determines the unique lift \(a_q\equiv A\bmod q\). For 5, 7, 11 and 13 the script counts points on the completed-square equation. It verifies the traces independently at every prime using PARI's Fourier coefficient vector. The curve has conductor 389 and that prime is classified separately.

At each ordinary prime the program computes \(E_2\equiv4+12B/A\pmod q\). For \(q\nmid m=q+1-a_q\), division polynomials supply the coordinates of \(mP,mQ,m(P+Q)\) modulo \(q^3\). Truncating \(\log(d/\sigma_q(t))\) modulo \(q^3\) gives each normalized height mod \(q^2\) after division by \(L\). The `height_P`, `height_Q` and `height_PplusQ` columns contain these three residues. Each first digit also passes the global numerator Fermat-quotient check in the shared sigma implementation. [Division polynomials and formal expansion](../../uniformity_wall/sigma.py) · [Release driver](scan.py)

For the 26 anomalous primes, \(m=q\). Work with \(q^2H_P,q^2H_Q,q^2H_{P+Q}\), where \(H\) denotes the normalized height. Coordinates modulo \(q^4\) and the cubic sigma expansion determine each scaled height modulo \(q^3\) once the next Katz digit is fixed. Replacing the representative \(E_2=e\) by \(e+jq\) changes each scaled height affinely in \(j\) by a multiple of \(q^2\), by the term \(-(8+E_2)t^2/24\) in the logarithm before division by \(L\). Thus the determinant varies affinely in \(j\) mod \(q^3\). The determinants for \(j=0,1\) agree in each case. This proves their independence of the unknown next digit. The two representative Gram triples are recorded separately, with the physical height columns left empty in the census. Every common residue \(q^4R_\gamma\bmod q^3\) is nonzero of exact valuation two. [Two-lift arithmetic](../../uniformity_wall/sigma_controls.py) · [All anomalous controls](anomalous.json)

## Verification

The verification compared the full overlapping census with the previous 17,982 rows through 200,000. PARI/GP independently supplied all 78,496 traces via `ellan` and checked three projected heights and the determinant at all 78,423 ordinary primes. Its elliptic-curve vector height matrices \(F,G\) give \(D=t(F-sG)/L\) with \(s=(4-E_2)/12\), taking \(t=1\) in the nonanomalous case and \(t=q^2\) otherwise. The two methods share the curve, generators, model, normalization and first Cartier splitting digit. The check bounds both coefficients of the determinant perturbation as \(s\) varies by \(q\mathbf Z_q\) at the stated precision. The code additionally screens the entire ordinary locus without any Katz input. For all integral splittings the two correction terms relative to the determinant of \(tF/L\) vanish modulo \(q\) at nonanomalous primes and modulo \(q^3\) at anomalous primes. This checks the positive-prime list independently of the Cartier slope. The comparisons through the full two digits at nonanomalous primes use the chosen slope lift, and include the matrix diagonals. The positive row receives a separate `ellpadicregulator` check with PARI's own Frobenius slope, independent of the Cartier computation. It gives \(v_q(R_\gamma)=1\), \(R_\gamma/q\equiv64617541\bmod q^2\), and \(E_2\equiv12085\bmod q\) at \(q=16231\). The first two regulator digits are \(31325830\bmod q^2\). [PARI code](controls.gp) · [Comparison driver](check.py) · [Checks and digest](checks.json)

## Replay

Use Python 3.13, Clang and PARI/GP. Set `BSD_CC` and `BSD_GP` to the executables if they are outside PATH. From the repository root, the following commands write the census and checks to the specified directory. Omitting `--outdir` writes the release files in place.

~~~powershell
$replay = Join-Path $env:TEMP 'bsd-regulator-million'
python -B verified_data/uniformity_lemma/census/scan.py --workers 11 --outdir $replay
python -B verified_data/uniformity_lemma/census/check.py --workers 8 --outdir $replay
~~~

The extension is a finite computation. The output carries no uniform nondegeneracy or Sha conclusion as \(q\) varies.
