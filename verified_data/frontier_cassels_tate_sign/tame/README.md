# Signed tame moments and the marked scalar

For a coefficient modulus \(m\), each unit \(a\bmod n\) contributes its full-real-period plus symbol from \(\infty\) to \(a/n\), times \(\prod_{\ell\mid n}[\log_{g_\ell}a]_m\), with residues in \(0,\ldots,m-1\). The integer depends on these representatives, on the roots and on the support. We use the least positive primitive root unless shown otherwise. Write \(D=\det(U)^2\prod b_\ell\), where \(b_\ell\) is the positive logarithm of the reduced Tate pairing with base \(g_\ell^{(\ell-1)/m}\). A unit \(D\) gives \(\kappa=\delta/D\). On the two visibility partners, the transported quadratic forms acquire the stated Weil multiplier in every row.

| Curve | Modulus | Support | Primitive roots | Signed integer | Digit | \(D\) | \(\kappa\) |
|---|---:|---|---|---:|---:|---:|---:|
| 389a1 | 5 | 41·61 | 6, 2 | −3 | 2 | 2 | 1 |
| 2834d1 | 5 | 71·211 | 7, 2 | −2048 | 2 | 2 | 1 |
| 2834d1 | 5 | 71·631 | 7, 3 | −20559 | 1 | 1 | 1 |
| 2834d1 | 5 | 71·211 | **62**, 2 | −8159 | 1 | 1 | 1 |
| 196794cd1 | 5 | 11·31·131 | 2, 3, 2 | 44452 | 2 | 3 | 4 |
| 196794cd1 | 5 | 11·31·131 | **7**, 3, 2 | −91164 | 1 | 4 | 4 |
| 53295337.a1 | 3 | 13·31·37·43 | 2, 3, 2, 3 | 5507 | 2 | 2 | 1 |
| 53295337.a1 | 3 | 19·31·37·43 | 2, 3, 2, 3 | −1100 | 1 | 1 | 1 |
| 1141a1 | 5 | 71·311 | 7, 17 | 1955 | 0 | 4 | 0 |
| 1141a1 | 25 | 3701·5501 | 2, 2 | 162205 | 5 | 11 | 5 |
| 1141a1 | 25 | 7151·7451 | 7, 2 | 374920 | 20 | 4 | 5 |

At 11 one has \(7=2^7\bmod11\). Thus changing the primitive root from 2 to 7 multiplies both the digit and \(D\) by \(7^{-1}=3\bmod5\). Likewise \(62=7^{17}\bmod71\) gives the factor \(17^{-1}=3\bmod5\). These examples hold the ordered global classes fixed.

**The period on 196794cd1.** With connected real Néron period \(\omega_0\), PARI finds two real components, so the full period is \(2\omega_0\). For each pair of opposite numerators, the two equal real parts cancel that factor two and the paired full-period symbol is \((R(a)-R(b))/\omega_0\), with \(b=-(Na)^{-1}\bmod n\) and the Fricke sums of the archived calculation. Independently summing 31,843 GP Hecke coefficients at conductor 11 gives paired integers \((-142,161,142,-161,0)\) at \(a=1,\ldots,5\), recovering the full singleton 265 and the connected singleton 530. The triple's 125 previously certified paired-full-period bins give 44452. The connected-period triple is 88904. Dividing 44452 by two again gives 22226 and changes the definition. The root change in the table realizes a full-period digit of 1. The CT-volume-adjusted scalar in the original marked basis is also \(4\cdot4=1\bmod5\), using the previously inferred numerator square \(4\). This last operation leaves the digit in its original roots equal to 2. [Certified grids and period argument](../../frontier_calibration_and_iwasawa/rank1/README.md) · [GP and grid replay](196794.json)

**Ordered global bases.** On 389a1 use \((0,0),(1,0)\). On 2834d1 use the transported ordered points \((-10,109),(-28,45)\) of 2834c1. On 196794cd1 use \((\delta R,V_1,V_2)\), where \(R=(-14967,7490)\) and \(\delta R=2V_1+V_2+V_3\) in the ordered transported basis coming from \((2,26),(-1,5),(29,161)\) on 196794bj1. The Weil multiplier is 2 in both visibility calculations. On 53295337.a1 use the four descent classes \((P,Q,A_1,A_2)\) in the linked flex calculation. On 1141a1 use \((9,20),(23,97)\). [Level 2834](../../frontier_calibration_and_iwasawa/calibration/README.md) · [Level 196794](../../frontier_calibration_and_iwasawa/visibility_rank1/README.md) · [Four descent classes](../../kurihara_length2_codex_audit/selmer4/README.md)

**Scope of replay.** The small 389a1 and 1141a1 supports and all three 2834d1 rows use fresh direct PARI modular symbols over all cusp numerators. The other signed moments use archived integer bins and fresh GP Tate weights. On 389a1 the eleven supports at \(q=5,7,11,13,17,19,23,29,31,37,41\) give digits \(2,1,6,3,2,2,20,17,1,36,22\), with \(\kappa=1\) throughout. On 53295337.a1 the 495 quartets give 214 zeros, 139 ones and 142 twos. All 281 transverse cases have scalar 1. At every deficient quartet \(D=\delta=0\) leaves the quotient undefined. The localization rows on the four descent classes were read from the earlier flex receipt. The computation checks the modular moments and the determinants. It does not assign an orientation to a Cassels–Tate off-diagonal entry. [389a1 records](389.json) · [53295337.a1 records](53295337.json) · [1141a1 records](1141.json) · [2834d1 records](2834.json)

With Python 3.10+ and PARI/GP available, set the BSD_GP environment variable to the GP executable if needed. From this directory run `python -B replay.py`. Each curve worker and each GP subprocess has an 80-second timeout. The JSON contains exact moments, roots, local rows, weights and the source of the archived data where used. The root transport tests and the acceptance criteria were recorded before calculation. [Plan](plan.md) · [GP routines](check.gp) · [Replay driver](replay.py)
