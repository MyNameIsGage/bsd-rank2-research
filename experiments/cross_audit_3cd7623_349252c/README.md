# Reproduction of the cross-audit

**[CITED]** The source commits are `3cd762391c12aaa2105a29fe72f5a25160d75298` and `349252c683f6302f84d1397a442898ee2d5ddc5a`. The preregistration has Git blob `55457f22928622c821ab9f65f8f3fa16d992c655`. The [registration](registration.md) precedes the calculations. The [audit](../../synthesis/cross_audit_3cd7623_349252c_codex.md) gives the verdicts.

**[VERIFIED NUMERICALLY]** The calculations used PARI/GP 2.19.1, Python 3.13.16, NumPy 2.5.5 and Numba 0.68.1. Run from this directory with GP on PATH or `BSD_GP` set to its executable. Each GP invocation has an 84-second limit. The last command checks saved files alone and requires only the Python standard library. Use Python with assertions enabled.

```powershell
python -B run.py heights roots cyclotomic pari_fe
python -B run.py ray7 ray7b ray5 ray5b
python -B run.py determinants lifting controls supersingular split analytic_inputs
python -B layer433.py
python -B verify.py
```

## Numerical methods

**[VERIFIED NUMERICALLY]** For `heights.gp` the third point comes from the minimal twist. With \(m=\#E(\mathbf F_p)\) and \(z=\log_E(mX)\), the local quadratic form is \((\log_p g-2\log_p\sigma(z))/m^2\), where \(g\) generates the denominator ideal of \(x(mX)\). Both embeddings use the twice-integrated regular part of \(-x(z)-s_2\) for \(\log(\sigma(z)/z)\), with rational series computed to working length 42. The ideal, formal-group and rational-block tests are recorded in the script and receipt. Only the displayed low digits of the report are used.

**[VERIFIED NUMERICALLY]** In `ray.gp`, put \(\omega=(1+\sqrt{-d})/2\), reduced to 19 modulo 49 or 21 modulo 25. For a generator \(u\) prime to the chosen place, its character exponent is \((1-u^{p-1})/p\bmod p\). Enumeration uses \(a^2+ab+(1+d)b^2/4\), one half-plane, and division by half the unit count. For \(b_j=\sum_{NI=j}\chi(I)\) and \(F=571dp^2\), the coefficients used are
\[
 c_n=\sum_{m^2 j=n,\ (m,F)=1}m\left(\frac{-d}{m}\right)\psi(m)\,a_j(E)b_j .
\]
The square correction removes the extra numerator in the product of the two local generating series. The completion uses \(\Gamma(s)^2(F/4\pi^2)^s\). The conductor is \(F^2\). The ray class group calculation in `roots.gp` checks the Artin root \(W_\chi\) separately from \(-\psi(571)W_\chi^2\).

**[PROVED]** For \(y=4\pi\sqrt{nt/F}\), integrating the Mellin kernel \(K_0(y)\) gives the central weight \(V=yK_1(y)\). Differentiating the split integrals introduces \(2K_0(y)\) in the logarithmic moment, since \(\int_y^\infty K_1(u)\,du=K_0(y)\). For \(y=c\sqrt n\) one has \(nV''(n)=c^2V(n)/4\). This gives the Taylor recurrence in `kernel`.

**[VERIFIED NUMERICALLY]** The main runs use \(t=1\), 128-bit working precision and truncations 2,400,000 and 5,600,000 at 7 and 5. The suffix `b` denotes \(t=11/10\), 96 bits and truncations 1,300,000 and 4,000,000. The discrepancy compares the predicted root with the ratio of the two conjugate theta sums after scaling by \(t^2\). `pari_fe.gp` uses PARI's own kernel with the same coefficients. Residuals are empirical. `analytic_inputs.gp` estimates the BSD quotient separately using real regulators and analytic derivatives.

**[FALSIFIED]** An initial trial with a Bessel argument linear in \(n/F\) failed the functional equation at \(p=7\) with discrepancy above 0.4. The square-root argument passes both checks. An unrestricted integer-relation search at the shorter truncation returned large coefficients. The retained `lindep` calls use 15 decimal digits and test the resulting relation on all embeddings at both precisions.

## Exact arithmetic and finite-precision comparisons

**[CITED]** The models and points follow [Cremona's allgens](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999). The [PARI modular-symbol convention](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Modular_symbols.html#msfromell) uses the connected period. The [height convention](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadicheightmatrix) fixes the order of the two de Rham components.

**[VERIFIED NUMERICALLY]** `cyclotomic.gp` sums the plus symbols against \(x^{\operatorname{ind}_{1+p}a}\). For the twist it sums the minus symbols at \(a/p^2+j/d\) against \((-d/j)\) and the same powers of \(x\). The twist discriminant ratio is \(d^6\). At 7 direct twist plus symbols agree at all 42 unit cusps. The sole numerical recognition input, \(A_*\), is explicitly passed to the comparison. No complex value is rounded to a modular symbol.

**[VERIFIED NUMERICALLY]** `tame.gp` enumerates images by repeated addition and tests smooth reduction of differences at the bad primes. First collisions yield a triangular kernel basis subsequently reduced with positive orientation. For each entry two regular translations give the same discrete logarithm of \(D(Z+P)D(Z+B)/(D(Z)D(Z+P+B))\), with \(D^2\) the reduced denominator of the abscissa. `lifting.gp` solves a linear congruence for membership in each power of the augmentation ideal. The bound \(2m\) follows from \(I^m\subset qI\) modulo \(q^2\) for a cyclic group of order \(m=q^e\). The symbol `inf` denotes zero in the specified finite ring.

**[VERIFIED NUMERICALLY]** In `supersingular.gp` the raw binomial moment of degree two at conductor \(p^{n+1}\) is divided by \(1,p,p\) for \(n=1,2,3\). The comparisons use \(-H_1,H_2,H_1\) with
\[
 H=\begin{pmatrix}p-1&2p\\2&1-p\end{pmatrix}R/\log_p(1+p)^2 .
\]
The moments are rational. The regulators and `split.gp` Tate data have finite \(p\)-adic precision. `layer433.py` uses the 434 doubled Manin values and continued fractions. Exact integer moments use unbounded Python integers after summation into bounded signed 64-bit bins.
