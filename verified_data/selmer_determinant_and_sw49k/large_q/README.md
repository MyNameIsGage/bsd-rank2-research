# Seven consecutive ordinary primes on 389a1

The full \(p\)-primary group \(\Sha(389\mathrm a1/\mathbf Q)[p^\infty]\) is trivial at each prime in the table. These are all the primes in the interval \(48889<p\le49003\). In particular, 49003 is the first good ordinary prime above 49000. The proof uses the ordinary leading-term inequality at each individual prime. Stein–Wuthrich’s published Theorem 12.3 for this curve covers \(p<48859\), with a stated exception at 16231. [Enumeration](selection.json) · [Seven certificates](summary.json) · [Stein–Wuthrich, Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=32)

| \(p\) | \(a_p\) | \([T^2]L_p\bmod p\) | \(R_\gamma\bmod p\) | \((1-\alpha^{-1})^2\bmod p\) | Unit ratio |
|---:|---:|---:|---:|---:|---:|
| [48907](result-48907.json) | −226 | 9368 | 42779 | 26112 | 1 |
| [48947](result-48947.json) | −135 | 38129 | 4303 | 34464 | 1 |
| [48953](result-48953.json) | 90 | 32182 | 9882 | 3887 | 1 |
| [48973](result-48973.json) | 119 | 11833 | 16561 | 11569 | 1 |
| [48989](result-48989.json) | 322 | 30518 | 15729 | 45839 | 1 |
| [48991](result-48991.json) | −226 | 37080 | 16911 | 24250 | 1 |
| [49003](result-49003.json) | −207 | 5142 | 35971 | 40858 | 1 |

## The analytic and height computations

Choose the trivial character branch and generator \(1+p\). Write \(s(x)\) for the component-period plus symbol from infinity to \(x\), \(a=a_p\), and \(\alpha\) for the ordinary unit root. The real locus has two components. At each unit \(u\bmod p^2\), the full-real stabilized mass reduces to \((a^{-2}s(u/p^2)-a^{-3}s((u\bmod p)/p))/2\). Its log digit is \(j(u)=-(u^{p-1}-1)/p\bmod p\), with the modular power evaluated modulo \(p^2\) before division. The quadratic coefficient uses the weight \(\binom{j(u)}2\bmod p\). Both the disc masses and measure are integral at the primes in this interval. Over the seven primes the computation exhausts **16,783,445,844** unit discs, checking the weight-two distribution relation at each parent and comparing 210 selected cusps to direct PARI modular symbols. The separate numerator-order kernel reconstructs every integer log bin and tests the Fricke reflection \(j\mapsto-j(389)-j\). All files named moments, symbols and cubic carry their prime in the filename. [Representation and derivation](../../length4_and_sw_extension/large_q/README.md) · [Full arithmetic replay](verify.py)

For each \(p\), two PARI height precisions on \(P=(0,0), Q=(1,0)\) gave the same \(R_\gamma=\operatorname{Reg}_p/\log_p(1+p)^2\bmod p^2\). The verifier separately reconstructs the determinant from the three Cartier/sigma heights archived in the million-prime census. These agree modulo \(p^2\) at all seven primes. The two rational points are \(p\)-saturated in the rank-two Mordell–Weil group. For this, two finite reductions at each \(p\) have orders \(kp\) with \(p\nmid k\). The recorded discrete-log rows have nonzero determinant modulo \(p\). The verifier recomputes \([k]P,[k]Q\), checks their relations and \(p\)-torsion with independent affine point arithmetic, and proves the finite-group order from the existence of \(p\)-torsion and the unique multiple of \(p\) in the Hasse interval. [PARI geometry and saturation scripts](run.py) · [Cartier/sigma census](../../uniformity_lemma/census/README.md)

## Deduction for Sha

The curve has rank two, conductor and minimal discriminant 389, and trivial torsion and Tamagawa factors. Every listed prime has nonanomalous ordinary reduction. At each \(p\), a recorded Frobenius discriminant is a nonsquare. This gives residual irreducibility. Inertia at the type \(I_1\) fibre at 389 supplies a transvection, and an irreducible conjugate moves the fixed line. Powers of these transvections give both elementary unipotent subgroups, so the residual image contains \(\mathrm{SL}_2(\mathbf F_p)\). The cyclotomic determinant and Proposition 7.2 then give full \(p\)-adic image. [Stein–Wuthrich, Proposition 7.2](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22)

Theorems 6.1 and 7.3 of Stein–Wuthrich yield \(\operatorname{ord}_T f_E\ge2\) and \(L_p=f_Ed\) with \(d\in\mathbf Z_p[[T]]\). Each measured quadratic unit forces both series to have exact order two. Theorem 6.1 now gives finiteness of the individual primary part. With \(\epsilon=(1-\alpha^{-1})^2\), the leading-term inequality becomes
\[
 0\le v_p\!\left(\#\Sha[p^\infty]\right)
 \le v_p([T^2]L_p)-v_p(\epsilon R_\gamma)=0.
\]
This proves the seven exclusions without assuming finiteness of the full group. The measured unit ratio \( [T^2]L_p/(\epsilon R_\gamma)\equiv1\bmod p\) is stronger than the valuation comparison needed for this conclusion. [Stein–Wuthrich, Theorem 6.1](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20) · [Theorem 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22)

## Replay

The archived arithmetic can be checked from the repository root with Python assertions enabled. It reads the versioned receipts and uses only the Python standard library.

~~~powershell
$dir = 'verified_data/selmer_determinant_and_sw49k/large_q'
python -B "$dir/verify.py"
~~~

To regenerate the receipts, set BSD_GP and BSD_CC to the installed PARI/GP and C compiler executables. The example uses commands on PATH. On Windows, use Clang with the x86_64-w64-windows-gnu target and LLD. On Unix, a compatible cc also works. Each PARI job and every parent-order worker subprocess has a 65-second limit. Run the geometric checks sequentially to limit concurrent large PARI stacks.

~~~powershell
$dir = 'verified_data/selmer_determinant_and_sw49k/large_q'
$env:BSD_GP = (Get-Command gp -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
$env:BSD_CC = (Get-Command clang -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
python -B "$dir/run.py" --select
foreach ($p in 48907,48947,48953,48973,48989,48991,49003) {
    python -B "$dir/run.py" --geometry $p
    python -B "$dir/run.py" --prime $p
    python -B "$dir/run.py" --histogram $p
}
python -B "$dir/verify.py"
~~~

The last command checks the committed receipts without GP or a C compiler. [Registered test](plan.md)
