# A cross-audit of the cubic comparison, tame leading terms and split multiplicative coefficients

**[CITED]** The objects of review are [3cd7623](https://github.com/MyNameIsGage/bsd-rank2-research/blob/3cd7623/synthesis/moonshot_wave4_gemini.md) and [349252c](https://github.com/MyNameIsGage/bsd-rank2-research/blob/349252c/synthesis/congruence_wall_and_sign_law.md). The [verbatim preregistration](../experiments/cross_audit_3cd7623_349252c/codex_round2_preregistered_predictions.json) was recorded before either report was opened. Its two prediction lines read

```text
PREREG|571b1|d=3|p=7|v_hcP3=7|v_ha2=5|v_ortho13=5|v_ortho23=7|rho_mod_p=2|pred_ratio_mod_p=4|rho=2 + 3*7 + 6*7^2 + 6*7^3 + O(7^4)
PREREG|571b1|d=19|p=5|v_hcP3=5|v_ha2=7|v_ortho13=5|v_ortho23=3|rho_mod_p=4|pred_ratio_mod_p=0|rho=4 + O(5^2)
```

**[CITED]** The valuation predictions \(3\) and \(\ge4\) occur in the accompanying report. [Methods and reproducibility](../experiments/cross_audit_3cd7623_349252c/README.md) and the [verification summary](../experiments/cross_audit_3cd7623_349252c/verification.txt) accompany this audit.

## 1. The two predictions for 571b1

### 1.1. The cubic term at 7 — PASS WITH NOTES

**[VERIFIED NUMERICALLY]** For \(E=[0,1,1,-4,2]\), the [finite-precision heights](../experiments/cross_audit_3cd7623_349252c/heights.txt) give \(\rho=\det(C+A)/\det C-1\), where \(C,A\) are the half-sum and half-difference of the two local height matrices. At both primes \(v_p(\det C)=3\). The rational and twist blocks agree with independent PARI heights through absolute precision \(p^{11}\). The results are
\[
 \rho_{-3,7}=2+3\cdot7+6\cdot7^2+6\cdot7^3+O(7^4),
 \qquad \rho_{-19,5}=4+O(5^2).
\]

**[VERIFIED NUMERICALLY]** Write \(x=\zeta_p,\ \pi=x-1\), with \(\psi(1+p)=x\), and let \(\chi\) be the ray character at one prime above \(p\) restricting to \(\psi\) on rational generators. At \(p=7\), [PARI's functional-equation check](../experiments/cross_audit_3cd7623_349252c/pari_fe.txt) returned \(-58\) bits. Across six conjugates the [128-bit calculation](../experiments/cross_audit_3cd7623_349252c/ray7.txt) gave maximum root-number discrepancy \(6.20\cdot10^{-27}\) or less and maximum `lindep` residual \(1.07\cdot10^{-29}\) or less. An [unequal split](../experiments/cross_audit_3cd7623_349252c/ray7b.txt) reproduced the same candidate for \(\overline{\tau(\psi)}L(E/F,\chi,1)/(\Omega_E^+\Omega_{E^{-3}}^+)\),
\[
 A_*=-5-5x-5x^2-10x^3-4x^4-6x^5.
\]

**[PROVED]** The candidate and the [exact modular-symbol product](../experiments/cross_audit_3cd7623_349252c/cyclotomic.txt) \(S=S_E S_{E^{-3}}\) have respective coefficient vectors in ascending powers of \(\pi\)
\[
 (-35,-91,-119,-86,-34,-6),\qquad (-14,-56,-84,-72,-29,-4).
\]
Since \(v_\pi(7)=6\), both have order 3 and leading residue 5. In the stated interpolation convention \(\alpha\equiv a_7\equiv3\), and \(e=(1-\alpha^{-1})^2\equiv2\). The one-sided and cyclotomic residues are \(5e\alpha^{-2}=5\) and \(5\alpha^{-4}=3\) in \(\mathbf F_7\). Their quotient is \(4=-(1+2)/8\).

**[CONJECTURE / LEAD]** Identification of the complex normalized value with \(A_*\) remains numerical. Its interpretation as a ratio of interpolated values is conditional on that identification and the interpolation convention.

### 1.2. The additional zero at 5 — PASS WITH NOTES

**[VERIFIED NUMERICALLY]** For \(F=\mathbf Q(\sqrt{-19})\), the maximum of \(|L(E/F,\chi^k,1)|\) over \(1\le k\le4\) decreased from \(1.04\cdot10^{-20}\) to \(1.18\cdot10^{-25}\) between the [two](../experiments/cross_audit_3cd7623_349252c/ray5b.txt) [calculations](../experiments/cross_audit_3cd7623_349252c/ray5.txt). Derivative magnitudes were \(3.227357,22.647953,22.647953,3.227357\). The maximum functional-equation discrepancy in the latter run was \(3.27\cdot10^{-23}\) or less. The exact cyclotomic product has order 3 and leading residue 4.

**[VERIFIED NUMERICALLY]** The rational root numbers of \(E,E^{-19}\) are \(+1,-1\). For \(z=\zeta_5^k\) the local factors at the complex place, the pair above 571, the different, \(\mathfrak p,\bar{\mathfrak p}\) are respectively
\[
 -1,\quad z^4,\quad z,\quad z^{-16}(\tau(\psi^k)/5)^2,\quad1.
\]
The first two [global root numbers](../experiments/cross_audit_3cd7623_349252c/roots.txt) are \(0.187381+0.982287i\) and \(-0.968583-0.248690i\). The others are their conjugates in reverse order. The independent ray class calculation agrees with the local Gauss sums within \(2\cdot10^{-37}\).

**[PROVED]** The equation \(L(1)=\epsilon\overline{L(1)}\) permits every real multiple of a square root of \(\epsilon\). It does not force vanishing.

**[CONJECTURE / LEAD]** The data favor four simple complex zeros, hence infinite valuation. Exact vanishing remains open.

**[PROVED]** If the four normalized values are the conjugates of one cyclotomic integer and all four have modulus strictly below 1, their norm is an integer of modulus below 1, hence zero. The numerical discrepancies provide no certified error bound for this argument.

## 2. Tame leading terms and congruence lifts

### 2.1. Torsion normalization — PASS WITH NOTES

**[PROVED]** Fix lifts of a free basis and write \(A'\) for the subgroup they generate. Reduction generally does not descend to the torsion quotient. In the product of reduction and component groups let \(K\) be the order of the intersection of the images of \(A'\) and the torsion subgroup of order \(T\). When torsion injects, adjoining it enlarges the image by \(T/K\). Thus \(J_{A'}=(T/K)J_E\) and \(J_{A'}/T^2=J_E/(TK)\).

**[VERIFIED NUMERICALLY]** With \(Y=\sigma^{-1}-1\), positively oriented kernel bases and full real periods, [70 of 70 comparisons](../experiments/cross_audit_3cd7623_349252c/determinants.txt) gave \(c_{\mathrm{rank}}=-J_E\det(H)/(TK)\pmod q\) for \(q\nmid NT\). Of these, 66 had nonzero coefficients and 12 repeated a prime with a translated basis. The four additional curves \(65\mathrm a1,123\mathrm a1,1746\mathrm b1,1752\mathrm e1\) contributed 24 original-basis rows. Six further rows at \(65\mathrm a1/5\) lie outside the stated hypotheses. The unit Sha multiplier used here agrees with a separate [floating-point BSD computation](../experiments/cross_audit_3cd7623_349252c/analytic_inputs.txt).

| Status | Curve | Exact comparison |
|---|---|---|
| [VERIFIED NUMERICALLY] | 1088j1 | At \((q,r)=(11,23)\), \(K=1\). The bare value 5 becomes \(5/2=8\). |
| [VERIFIED NUMERICALLY] | 3264i2 | At \(q=5,\ r=11,31,181,211\), the observed values are \(2,3,4,3\). The ratios to the bare values are \(1/4=-1\). At \(q=7,11,13\) the defined ratios are \(2,3,10\). Both sides vanish at \((7,29)\). |
| [VERIFIED NUMERICALLY] | 91b1 | At \((5,31)\), \(T=K=3\), \(J_E=3\) and \(\det H=2\). The bare value 4 becomes \(4/9=1\). |
| [VERIFIED NUMERICALLY] | 1141a1 | At \(q=5\mid\mathrm{Tam}\), the six residues are \(4,3,4,1,3,1\). |

**[PROVED]** For the chosen lifts on \(3264\mathrm i2\), both free points have even abscissa and reduce smoothly at 2. All three nonidentity torsion points have odd abscissa and reduce to the singular point. Thus the images in the component group at 2 force \(K=1\) at every admissible \(r\).

**[FALSIFIED]** Cyclic reduction alone does not imply \(K=T\). At \(91\mathrm b1,\ r=11\), the group is cyclic of order 12. For \(P=(3,4)\) and \(P+(1,0)=(-1,3)\) the respective overlaps are 1 and 3. Both normalized predictions give 2 modulo 5.

**[CONJECTURE / LEAD]** The general leading-term identity still requires arithmetic input. Even in rank zero the substitution \(L(E,1)/\Omega_{\rm full}=\#\mathrm{Sha}\,\mathrm{Tam}/T^2\) invokes the BSD value formula. The index calculation alone supplies no such equality.

### 2.2. Lifted heights — PASS. Claimed orders and unconditional threshold — FAIL

**[FALSIFIED]** The printed \(681\mathrm b1\) equation with \(a_3=1\) has conductor \(3\,504\,046\). The [Cremona model](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999) has \(a_3=0\). The [replay](../experiments/cross_audit_3cd7623_349252c/lifting.txt) uses this correction.

**[VERIFIED NUMERICALLY]** The connected plus symbols are proportional in 277/277 coordinates at level 1058 modulo 5 and 153/153 at level 681 modulo 3, with scalars 2 and 1. No scalar persists globally modulo \(q^2\). On the first 20 admissible \(C_{25}\) and 12 admissible \(C_9\) projections, all 32 lifted rank-two height determinants agree with the quadratic coefficients. At \(r=751\), \(J_E=1\) and \(H=\left(\begin{smallmatrix}1&23\\6&23\end{smallmatrix}\right)\), so \(-\det H=115\equiv15\bmod25\). The \(681\) tests have \(3\mid N\).

**[PROVED]** Put \(R=(\mathbf Z/q^2)[Y]/(f_m)\), where \(f_m=(1+Y)^m-1\), and \(I=(Y)\). Membership in \(I^j\) means that the representative is a multiple of \(f_m\) modulo \(Y^j\). For odd \(q\), reduction modulo \(Y^3\) gives \(I^2/I^3\simeq\mathbf Z/\gcd(m,q^2)\) when \(m=q,q^2\). Thus the simultaneous lift is necessary for a quadratic class of order \(q^2\) among these cyclic quotients.

**[FALSIFIED]** The first nonzero coefficient of a reduced polynomial need not give its \(I\)-adic order. At \(r=751\) for \(1058\mathrm d1\), the representative starts with \(15Y^5+12Y^6\) modulo 25. Since \(f_{25}=5Y^5+O(Y^{10})\), subtracting \(3f_{25}\) removes degree 5. No multiple can remove 12 in degree 6. At \(q=3\), \(f_9=3Y^3+3Y^6+Y^9\) modulo 9 produces the corresponding ambiguity. The [relation checks](../experiments/cross_audit_3cd7623_349252c/controls.txt) give the following orders in rank-zero, rank-two order.

| Status | Level and prime | Modulo \(q\) | First nonzero degrees modulo \(q^2\) | Actual \(I\)-orders modulo \(q^2\) |
|---|---|---|---|---|
| [VERIFIED NUMERICALLY] | 1058, 751 | 6, 6 | 5, 2 | 6, 2 |
| [VERIFIED NUMERICALLY] | 681, 37 | 4, 4 | 2, 4 | 2, 4 |
| [VERIFIED NUMERICALLY] | 681, 199 | 4, 4 | 2, 3 | 2, 4 |
| [VERIFIED NUMERICALLY] | 681, 271 | 8, 8 | 3, 2 | 8, 2 |

**[PROVED]** Suppose \(v_q([0]^+)=2k\) on the rank-zero curve and \([0]^+=0\) on the comparator. At a good prime \(r\) the Hecke relation gives \(c_0=(a_r-2)[0]^+\). For \(a_r\ne2\), the least coefficient exponent revealing a nonzero constant is \(2k+v_q(a_r-2)+1\). If the comparator has even functional equation, inversion acts by \(-1\) on \(I/I^2\), so its zero augmentation puts it in \(I^2\) for odd \(q\). The proposed exponent \(2k+1\) is sharp for a unit Euler factor. Deducing the input valuation solely from the order of Sha requires a BSD hypothesis or theorem.

**[FALSIFIED]** At \(1058\mathrm d1,\ r=271\), \(a_r=2\). No coefficient lift separates the constants. At \(r=151\), \(a_r=22\) and the minimum modulus is \(625\). Only 16/20 of the \(C_5\) and 15/20 of the \(C_{25}\) rows separate at 125. At \(r=271\) the \(C_5\) projections are even proportional modulo 25 with scalar 2, although the traces \(3,-2\) at 3 differ modulo 25.

**[CITED] [PROVED]** The density \(1-1/q\) also fails here. For \(1058\mathrm d1\) the Frobenius polynomial at 3 has discriminant \(2\bmod5\), so the residual action is irreducible. At 151 it is \((X-1)^2\bmod5\), and \(25\nmid130=\#E(\mathbf F_{151})\) excludes the identity. A transvection and a conjugate with distinct fixed line generate \(\mathrm{SL}_2(\mathbf F_5)\) by elementary row operations. The cyclotomic determinant is surjective. By [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6), conditioning on \(r\equiv1\bmod5\) gives the uniform class count in \(\mathrm{SL}_2\). Exactly 25 of 120 matrices have trace 2, since \((a-1)^2+bc=0\) has 25 solutions. The separation density is \(19/24\).

### 2.3. Supersingular correction — PASS

**[VERIFIED NUMERICALLY]** Applying \(c_\infty\mathrm{Tam}/T^2\) to the mixed regulator with unit Sha multiplier reproduces all [seven symbol residues](../experiments/cross_audit_3cd7623_349252c/supersingular.txt). They are \(6,10,115\) modulo \(11,11,121\) for \(794\mathrm a1\), \(6,17\) modulo 19 for \(446\mathrm d1\), and 15 modulo 23 for \(664\mathrm a1\). The additional \(1615\mathrm a1/41\) control gives \(9/4=33\bmod41\), isolating the torsion correction.

## 3. Split multiplicative reduction — PASS

**[VERIFIED NUMERICALLY]** For PARI's height matrices \(F,G\), solve \(\det(F+sG)=R_p\) using the linear coefficient of the determinant. The [finite-precision comparison](../experiments/cross_audit_3cd7623_349252c/split.txt) gives agreement modulo \(p^{10}\) with
\[
 s=\frac{1}{u^2\log_p(q_p)}+\frac{E_2(q_p)-u^2 b_2}{12u^2}
\]
on \(433\mathrm a1/433,\ 1615\mathrm a1/5,\ 1141\mathrm a1/7\), with \(v_p(q_p)=1,4,5\). Replacing the logarithm by \(\mathcal L_p\) yields discrepancy of valuation \(-1\) in both composite cases.

**[VERIFIED NUMERICALLY]** The [exact integer summation](../experiments/cross_audit_3cd7623_349252c/layer433.txt) covered 80,995,248 units modulo \(433^3\) in 40,497,624 pairs. All 261 sampled cusps and logarithms agreed with PARI. Since \(c_\infty=1\), the connected and full coefficients through degree 6 coincide modulo \(187489\),
\[
 (0,0,0,41027,32204,22206,140797).
\]

**[CITED] [PROVED]** In the split case with \(w=+1\) and \(L(E,1)=0\), [Greenberg–Stevens (1993), introduction](https://math.bu.edu/people/ghs/papers/Greenberg_Stevens_Invent.pdf#page=2) gives order at least three. Write \(T=\gamma^{s-1}-1\), \(\lambda_M=\log_p M/\log_p\gamma\) for \(N=pM\). In
\[
 L(T)=-(1+T)^{-\lambda_M}L(-T/(1+T)),
\]
comparison of degree four gives \(c_4=-(3+\lambda_M)c_3-c_4\). Hence \(c_4=-(3+\lambda_M)c_3/2\). At \(M=1\) this gives 32204. Odd symmetry alone allows a linear term. The finite computation independently checks the three lower coefficients and exact bin antisymmetry.

## Status of external results

**[CITED]** [Mazur–Tate (1987)](https://doi.org/10.1215/S0012-7094-87-05431-7) formulates the refined conjecture. [Ota (2018)](https://doi.org/10.1353/ajm.2018.0012) and [Ota (2023)](https://www.numdam.org/item/AIF_2023__73_3_1319_0/) address the rank part under hypotheses. No universal determinant equality is inferred from them.

**[CITED]** The preprint versions [Bullach–Burns](https://arxiv.org/abs/2509.13894v2) and [Bullach–Honnor](https://arxiv.org/abs/2511.07203v1) supply no premise of this audit.
