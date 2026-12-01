# 194040.cu1 and two-prime Kurihara digits

The model is \([0,0,0,-456382227,-3752677112114]\), with the ordered Mordell--Weil basis \(P=(255990,129052966)\), \(Q=(618065/16,385385049/64)\) from the [curve computation](../../refined_mt/194040/README.md). Both coefficient primes \(q=13,17\) are good. PARI checked the conductor and curve equations. Each S1--S5 plan precedes its experimental process. Corresponding stdout and JSON checkpoints report numeric output, exit status and elapsed time.

## Arithmetic

At each good auxiliary prime \(\ell=1\bmod q\) with cyclic, nontrivial \(q\)-Sylow subgroup and \(m_\ell=\#E(\mathbf F_\ell)/q\), multiplication by \(m_\ell\) induces an isomorphism \(E(\mathbf F_\ell)/q\to E(\mathbf F_\ell)[q]\). If possible, choose the first \(M\) of \(P,Q\) with \(T=[m_\ell]M\ne0\). The row \(v_\ell=(x,y)\) gives the coefficients of \([m_\ell]P,[m_\ell]Q\) relative to \(T\). A zero row has no slope. For \(g_\ell\) the PARI primitive root and \(\zeta_\ell=g_\ell^{(\ell-1)/q}\), take

\[
 \tau_\ell=\log_{\zeta_\ell}\left(t_q(T,\overline M)^{(\ell-1)/q}\right)
 \quad\in\mathbf F_q.
\]

Here \(t_q\) is PARI's unreduced Tate pairing. The local form on the two global generators has matrix \(B_\ell=\tau_\ell v_\ell^{\,t}v_\ell\). For a zero global evaluation its matrix vanishes by bilinearity. Under replacement \(M\mapsto aM\) modulo \(q\), the scalar changes by \(a^2\) and the evaluation row scales by \(a^{-1}\). The coefficient of \(XY\) in \(\det(XB_\ell+YB_r)\) is
\(\tau_\ell\tau_r\det(v_\ell,v_r)^2\); it vanishes when either local matrix is zero.

## Modular symbols

For \(n=\ell r\), write \(M^+(a/n)=\operatorname{Re}(2\pi i\int_{i\infty}^{a/n}f(z)\,dz)/\Omega_0\), where \(\Omega_0\) is the least positive real Néron period. The archived continued-fraction cochain computes \(2M^+(a/n)\). Its SHA-256 and the 46 small-denominator controls agree with the archived [bin certificate](../../refined_mt/194040/bins.json). We sum this doubled value against \([\log_{g_\ell}(a)]_q[\log_{g_r}(a)]_q\) on the half-interval \(1\le a\le(n-1)/2\) of units. Evenness and \(\log(-1)=0\bmod q\) give the unhalved component-period sum over all units. The inverse-Artin logarithms give the same mixed residue because both factors change sign. Division by \(c_\infty=2\) gives the full-period residue. The C evaluator handles the exact signed integer sum with a 64-bit accumulator; even the bound \(1120(2\lceil\log_2 n\rceil+1)(q-1)^2 n/2\) fits for all tested products.

## Checkpoints

| Probe | Bounded question and outcome |
|---|---|
| S1 | First 18 rows with \(v_q(\#E)=1\) in increasing prime order yield 10 distinct lines at 13 and 14 at 17. Every row has a slope in these samples. |
| S2 | At \(q=17\) all three transverse pairs have component digit divided by weighted square determinant \(+8\), hence full-period ratio \(+4\). |
| S3 | At \(q=13\) all five transverse pairs have ratios \(+8,+4\) in the two periods. Two equal, nonzero evaluations produce zero digits. |
| S4 | Found two nonzero evaluations with \(v_q(\#E)=2\) and one zero evaluation at each \(q\). The first zero rows occur at \(\ell=388363\) for \(q=13\) and \(\ell=27847\) for \(q=17\). Their groups have invariants \([194480,2]\) and \([27744]\). |
| S5 | At \(q=17\), pairing 647 with 27847 gives zero. The pairs \((647,122027),(647,127331)\) with cyclic \(17^2\)-Sylow at the second place give full-period residues 11 and 6 and ratios \(+4\) again. |

All 13 computed pairs satisfy the identity
\[
 \bar\delta_{\ell r}^{\,\mathrm{full}}
   =4\,[XY]\det(XB_\ell+YB_r).
\]
Ten pairs are transverse, two have equal nonzero evaluation lines and one includes a zero evaluation. The observed factor \(4\) is the curve's analytic Sha order times its finite Tamagawa product divided by its squared torsion order. The analytic Sha order enters this interpretation only. Neither local nor modular-symbol calculation uses it. The digit computations reuse archived edge data and supply finite evidence for the global factor.

## Replay

From this directory, execute the GP files with a working PARI/GP, and run the Python commands below with the retained local arithmetic checkpoints. The Python evaluator uses the repository's native C compiler helper. A direct replay writes its outputs to the terminal and preserves the original receipts. In a fresh copy without run receipts, the original command arguments recorded in each result can also be supplied to run.py with the corresponding S tag.

~~~sh
gp -fq slopes.gp
gp -fq edgecases.gp
python -B mixed.py 17 647,4999 647,5407 647,6563
python -B mixed.py 13 3407,5903 3407,7411 3407,9127 5903,7411 5903,9127 7411,9127 9127,10427
python -B mixed.py 17 647,27847 647,122027 647,127331
~~~
