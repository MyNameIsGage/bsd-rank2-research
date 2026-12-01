# Three ordinary primes on 389a1

For each prime \(p\) in the table, \(\Sha(389\mathrm a1/\mathbb Q)[p^\infty]=0\). The first column enumerates the first three primes above 48,869. All three have good ordinary, nonanomalous reduction. Stein–Wuthrich's published Theorem 12.3 covers good ordinary primes strictly below 48,859, with an exception at 16,231. [Selection transcript](selection.json) · [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32)

| \(p\) | \(a_p\) | \(c_2\) | \(R_\gamma\) | \(\epsilon\) | \(c_2/(\epsilon R_\gamma)\) | \(c_3\) |
|---:|---:|---:|---:|---:|---:|---:|
| [48,871](result-48871.json) | 203 | 2,073 | 33,029 | 19,117 | 1 | 41,106 |
| [48,883](result-48883.json) | −178 | 8,140 | 15,261 | 47,929 | 1 | 41,331 |
| [48,889](result-48889.json) | −237 | 11,365 | 46,193 | 17,495 | 1 | 27,410 |

The trace is an integer. All other entries are residues modulo the prime in the first column. Write \(c_i=[T^i]L_p(E,T)\) for the trivial cyclotomic branch, with full real Néron period and generator \(1+p\). Let \(\alpha\) be the ordinary unit root, \(\epsilon=(1-\alpha^{-1})^2\), and \(R_\gamma=\operatorname{Reg}_p/\log_p(1+p)^2\). Two PARI input precisions gave \(R_\gamma\bmod p^2=154856357,1984176231,962230602\), respectively. The higher precision required a routine PARI stack increase. [PARI regulator convention](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator)

## Arithmetic and proof

For a residue \(u\bmod p^2\) prime to \(p\), its cyclotomic log digit is \(j(u)=-(u^{p-1}-1)/p\bmod p\). The stabilized modular-symbol mass modulo \(p\) is
\[
\big(a_p^{-2}s(u/p^2)-a_p^{-3}s((u\bmod p)/p)\big)/2 .
\]
Here \(s(x)\) is the plus symbol on the path \(\infty\to x\), normalized by the connected-component period. The denominator 2 converts to the full real period. The weights \(\binom{j(u)}{i}\) are constant on these discs modulo \(p\) for \(i<p\). The integral 390-entry Manin table and ordinary unit root justify integration to this accuracy. For every parent \(t\) up to sign we verified the integer distribution identity \(\sum_{k=0}^{p-1}s((t+kp)/p^2)=a_p s(t/p)\), using \(s(0)=0\). The full three computations represent 7,167,910,008 unit discs. Direct PARI checks covered 30 cusps per large prime and all 19,182 discs at 139. [48,871 sums](moments-48871.json) · [48,883 sums](moments-48883.json) · [48,889 sums](moments-48889.json) · [Direct calibration](direct-139.json) · [Measure and normalization](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=6)

The curve has rank two, minimal discriminant and conductor 389, trivial torsion and Tamagawa product one. Its Mordell–Weil basis is \(P=(0,0),Q=(1,0)\). At each target prime, two finite reductions independently certify \(p\)-saturation. At each auxiliary \(r\) the finite group order is \(kp\) with \(p\nmid k\). Multiplication by \(k\) gives a quotient of order \(p\), and the discrete log of \(kQ\) to base \(kP\) gives the recorded row. The two determinants modulo \(p\) are nonzero in each case, namely 19979, 15850 and 33827 in prime order. Hence the measured valuation is the intrinsic regulator valuation even using only the rank and the finite reductions. [MW basis](https://www.lmfdb.org/EllipticCurve/Q/389/a/1) · [48,871 reductions](saturation-48871.json) · [48,883 reductions](saturation-48883.json) · [48,889 reductions](saturation-48889.json)

The residual Frobenius discriminants are nonsquares at \(2,2,19\), respectively, proving irreducibility. Multiplicative reduction of type \(I_1\) at 389 supplies a transvection. A conjugate with a different fixed line gives the other elementary unipotent subgroup over the prime field. Together these generate \(\mathrm{SL}_2(\mathbb F_p)\), and the surjective cyclotomic determinant gives the full residual image. Proposition 7.2 upgrades this to surjectivity of the \(p\)-adic representation. [Stein–Wuthrich, §§6–7](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20)

The same authors' Theorems 6.1 and 7.3 give \(\operatorname{ord}_T f_E\ge2\) and \(L_p=f_Ed\) with \(d\in\mathbb Z_p[[T]]\). Each measured \(c_2\) is a unit, forcing both orders at \(T=0\) to be exactly two. The equality case of Theorem 6.1 gives finiteness of the individual \(p\)-primary group, and the arithmetic leading-term formula yields
\[
0\le v_p(\#\Sha[p^\infty])\le v_p(c_2)-v_p(\epsilon R_\gamma)=0.
\]
Only valuations enter this argument. The three equalities of unit residues \(c_2/(\epsilon R_\gamma)=1\) are additional observations at the specified primes. [Published divisibility and order bound](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=28)

## Cubic coefficient and Fricke reflection

A second C implementation visited numerators in increasing order, accumulated each full integer histogram \(H(j)=\sum_{u:\,j(u)=j}s(u/p^2)\), and reproduced the first implementation's three signed fine sums exactly. For the large primes the sums in degree two use weights reduced modulo \(p\). The stored histogram also recovers unreduced binomial sums of any degree. All 146,643 large-prime bins and all 139 calibration bins satisfied
\[
H(j)=H(-J-j),\qquad J=j(389).
\]
The three large-prime values of \(J\) are 16508, 25174 and 2058. The separately preregistered cubic formula \(c_3=-(1+J/2)c_2\bmod p\) gives the values in the first table. [Prediction](cubic-plan.md) · [Calibration](cubic-direct-139.json) · [48,871](cubic-48871.json) · [48,883](cubic-48883.json) · [48,889](cubic-48889.json)

For \(N=389,m=p^2\), choose \(b,d\) with \(-md-Nub=1\). The matrix with rows \((-m,b),(Nu,d)\) is in \(\Gamma_0(N)\). It sends \(\infty\) to \(-m/(Nu)\), while its inverse sends \(0\) to \(b/m\). Thus \(W_N\) carries \([\infty,u/m]\) to a path equivalent to \([b/m,\infty]\). [Direct PARI matrix multiplication](fricke.json) gives the Fricke eigenvalue \(-1\), so \(s(u/m)=s(b/m)\). From \(b\equiv-(Nu)^{-1}\pmod m\) we get \(j(b)=-J-j(u)\). This proves the exact reflection. Each parent contributes once to every logarithm bin, and their sum vanishes by the parent mass check. If \(F(1+T)\) denotes the resulting scaled bin polynomial over \(\mathbb F_p\), the reflection gives \(F(1+T)=(1+T)^{-J}F((1+T)^{-1})\bmod T^p\). Comparing cubic terms using \(c_0=c_1=0\) proves the stated formula. It supplies an exact internal consistency check for this normalization.

## Reproduction

Python 3 imports the shared [parent-ordered kernel and PARI wrapper](../../kurihara_length2_codex_audit/large_q/) and the separate [numerator-ordered kernel](../../prime16231/finite_layer.c). The repository's existing compiler helper supports `BSD_CC` and the PARI wrapper supports `BSD_GP`. Run from the worktree root.

~~~powershell
$dir = 'verified_data/length4_and_sw_extension/large_q'
python -B "$dir/run.py" --select
python -B "$dir/run.py" --control
python -B "$dir/cubic.py" 139
foreach ($q in 48871,48883,48889) {
    python -B "$dir/run.py" --geometry $q
    python -B "$dir/run.py" --prime $q
    python -B "$dir/cubic.py" $q
}
python -B "$dir/verify.py"
~~~

The parent-ordered run uses 65-second timeouts for GP and for each native worker subprocess. Its slowest observed large block took 1.856 seconds. The independent histogram sweep's slowest block took 1.416 seconds. The three compressed files and the 139 control use signed 32-bit little-endian integers ordered by \(j=0,\ldots,p-1\), with SHA-256 on their uncompressed bytes recorded in the corresponding cubic receipts.
