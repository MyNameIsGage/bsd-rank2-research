# Fixed-prime calculation on 389a1 above 48,859

The full-real-period coefficient is [T²]L₄₈₈₆₉ = 7270 mod 48869. Its residue equals the product of the normalized regulator (17402) and ordinary Euler multiplier (35300) modulo 48869. Stein–Wuthrich's one-sided bound therefore gives **Sha(389a1/Q)[48869∞] = 0**. [Certificate](result.json)

The 2,388,130,292 unit discs gave full component-period fine sums 0, −1826039054 and −1198520970 using the weight representatives 1, j and binomial(j,2) mod q. All three parent sums were zero. All 24,434 parent checks up to sign passed, as did the 30 direct PARI cusp and Fermat-digit controls, including three numerators above signed 32-bit range. The 48 bounded chunks took at most 1.600 seconds each and 17.014 seconds elapsed in total for the large sweep. The independent small-prime PARI run gave the same unreduced quadratic sum 1,095,344 and digit 50 as the native evaluator. [Large-prime moments](moments-48869.json) · [Direct small-prime control](direct-139.json)

The first selected prime was 48,869. This lies outside the published range of Stein–Wuthrich Theorem 12.3. The precision-4 PARI regulator call initially emitted a stack-growth warning after increasing its stack to 1,024,000,000 bytes. The first wrapper treated the warning as failure despite GP exit status zero and complete numeric output. The wrapper now accepts that specific warning. The independent precision-3 calculation agreed modulo q², giving Reg_γ = 455476482 mod q², or 17402 mod q. [Selection](selection.json) · [Geometric inputs](curve.json)

## Quadratic moment

Let s(x) be PARI's component-period plus modular symbol oriented from infinity to x. The real locus has two connected components, so the full-period symbol is s/2. Use the cyclotomic generator 1+q and the Teichmüller projection. On each unit center u modulo q² its log digit is j(u) = −(u^(q−1)−1)/q modulo q. In particular j(t+kq) = j(t)+k/t modulo q. The constant, linear, and quadratic weights are respectively 1, j and binomial(j,2). They are constant modulo q on each unit residue disc at depth two. Every one of the 390 component-period Manin entries is integral and the ordinary unit root α is a unit. Hence every stabilized disc mass is q-integral and this quadrature gives the true coefficients modulo q. The unit root satisfies α = a_q modulo q. [Stein–Wuthrich, §3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=6) · [PARI modular symbols](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

For weight w the full-period coefficient modulo q is

    (sum_u w(j(u)) s(u/q²) / a_q² − sum_u w(j(u)) s((u mod q)/q) / a_q³) / 2.

The sums run over all q(q−1) units. For each parent 1 ≤ t ≤ (q−1)/2 the program enumerates all q children t+kq and doubles their moments by evenness. The parent also passes the integer Hecke check sum_k s((t+kq)/q²) = a_q s(t/q), since s(0)=0. The dual parent contributes the same sums. The native code uses unsigned 32-bit Euclidean arguments, unsigned 64-bit intermediate convergent arithmetic, and signed 64-bit block moment totals. Cusp denominators fit in an unsigned 32-bit word throughout the declared search interval. Each weighted value uses the least representative modulo q at the target prime. The 139 comparison retains the full unreduced binomial weight to match the PARI control's exact integer.

## Selmer bound

PARI verified the conductor and discriminant 389, rank two, Tamagawa product one, trivial rational torsion and trace a_q = −400. The Mordell–Weil basis is (0,0), (1,0). Frobenius at 3 has trace −2 and discriminant −8, a quadratic nonsquare modulo 48,869. This makes the residual representation irreducible. At the multiplicative I₁ prime 389 the Tate parameter has valuation 1, giving an inertia transvection. Irreducibility gives a conjugate with another fixed line, and their powers generate the elementary subgroups of SL₂ over the prime field. The cyclotomic determinant is onto, proving surjectivity. [Curve and basis](https://www.lmfdb.org/EllipticCurve/Q/389/a/1) · [Stein–Wuthrich, §§6–7](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20)

Write f for the algebraic characteristic series. The rank lower bound and Kato's divisibility give ord_T f ≥ 2 and f dividing L_q in the integral Iwasawa algebra, so both lower analytic coefficients vanish exactly. A nonzero quadratic digit then forces ord_T f=2 and finiteness of Sha[q∞]. Its order satisfies v_q(#Sha[q∞]) ≤ v_q([T²]L_q)−v_q(ε_q Reg_γ), where ε_q=(1−α^(−1))². The measured regulator and the nonanomalous Euler factor are units. [Stein–Wuthrich, Algorithm 11.1 and Theorem 12.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=27)

## Replay

From the root of the Codex worktree with Python 3, PARI/GP and Clang installed, set BSD_GP and BSD_CC if their paths differ from the defaults in the source. The standalone GP wrapper writes transcripts for the chosen prime. The driver recreates the small-prime control, builds the C library in a temporary directory under this folder, checks both sets of sampled cusps and computes the full two moments.

~~~powershell
$dir = 'verified_data/kurihara_length2_codex_audit/large_q'
python -B "$dir/gp_run.py" select.gp selection
python -B "$dir/gp_run.py" curve.gp curve --q 48869
python -B "$dir/gp_run.py" symbols.gp symbols-139 --q 139
python -B "$dir/gp_run.py" symbols.gp symbols-48869 --q 48869
python -B "$dir/run.py"
~~~
