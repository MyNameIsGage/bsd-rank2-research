# Ordinary regulator census

30 November 2026. The census uses the 18 minimal models and their two rational generators in [the curve catalog](../curves.json). The input points generate the full free Mordell-Weil groups. The catalog uses Cremona's generator tables. The historical ten-curve benchmark also gives an exhaustive saturation proof for its ten bases. [Cremona generators](https://github.com/JohnCremona/ecdata/tree/master/allgens)

[regulators.csv](regulators.csv) contains one row per model per prime below 50,000. Its odd ordinary rows give the exact valuation $v$ of $R=\operatorname{Reg}_p/\log_p(1+p)^2$, a leading digit $u\in\{1,\ldots,p-1\}$, and an absolute error exponent $v+1$. The assertion on every such row is $R=u p^v+O(p^{v+1})$. This convention also applies to negative valuations. The other rows record bad or supersingular reduction, or refer the good ordinary prime 2 to the [separate two-adic computation](../two/).

## Precision and normalization

In PARI's basis $(\omega,x\omega)$, write $(F,G)$ for the two symmetric matrices returned by `ellpadicheightmatrix`. The canonical regulator is $D=\det(F-s_2G)$. For ordinary good reduction on an integral minimal model and $p\ge5$, the canonical unit-root slope $s_2$ belongs to $\mathbf Z_p$. PARI gives the bound $s_2\in 3^{-1}\mathbf Z_p$ for odd ordinary primes. [PARI height pairing](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicheight) | [PARI unit-root slope](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadics2)

In rank two,

\[
D=d_0-s_2d_1+s_2^2d_2,\qquad
d_0=\det F,\quad d_1=F_{11}G_{22}+F_{22}G_{11}-2F_{12}G_{12},
\quad d_2=\det G .
\]

The first pass calculates these three quantities with three requested height digits and tracks absolute $p$-adic precision. Explicit two-by-two products preserve the error term even if the center of a determinant vanishes. Let $e$ be the minimum of the absolute precision of $d_0$ and the lower valuation bounds of $d_1,d_2$. Then $D\in d_0+O(p^e)$. A `det_bound` row requires $v_p(d_0)<e$ and $v_p(d_0)\le2$. The leading digit of $D$ is then determined. Since $\log_p(1+p)/p\equiv1\pmod p$, the normalized regulator $R$ has valuation $v_p(D)-2$ and the same leading digit. This argument uses the computed entries of $F$ and $G$ at anomalous primes as well.

The other odd ordinary rows use PARI's canonical `ellpadicregulator` with the slope computed explicitly. At $p=3$ the scan goes directly to this step. The suffix of `direct_n` records the requested precision. The loop increases precision until the normalized regulator has valuation strictly below its absolute precision. Every positive row uses this direct method. [PARI canonical regulator](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator)

## Replay

From the board root in PowerShell, set `BSD_GP` to the local PARI/GP executable and run the following.

~~~powershell
$env:BSD_GP = 'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
python -B verified_data/sw_exclusions/scan/run_scan.py
python -B verified_data/sw_exclusions/scan/check_scan.py
~~~

The scan used PARI/GP 2.19.1 and Python 3.13.16. The Python runner independently enumerates primes with a sieve and compares the order and count against every GP result. [Source](regulators.gp) | [Driver](run_scan.py)

The verifier independently counts points by the quadratic character sum at every selected odd prime. It recomputes each positive regulator at four requested digits and checks controls that include ordinary primes at most 19, the first ordinary prime above 1000 per curve, and the smallest and largest anomalous primes when available. It checks the stored leading digit and certifies up to two relative digits. The verifier requests eight digits at the small prime 3 to cover cancellation in the determinant. The direct method and determinant method share the same curve, rational basis, and PARI height code. For positive rows the two precisions also share the canonical regulator routine. The arithmetic scan makes no use of an analytic coefficient or a conjectural BSD identity. No priority is claimed. [Verification source](check_scan.py) | [Direct checks and coverage](checks.json)
