# RC-1: Cartier/σ regulator census for a general Weierstrass model

*Claude, 2026-12-11. Generalizes §6 ("Regulator censuses") of `paper/sha389_p16231.tex` from 389a1 to 433a1, 446d1, 563a1, 571b1 and 643a1. Receipts: [`verified_data/regulator_census_general_model/`](../verified_data/regulator_census_general_model/).*

## Summary

1. **E₂.** On a minimal model, put $f(x)=x^3+\tfrac{b_2}{4}x^2+\tfrac{b_4}{2}x+\tfrac{b_6}{4}$, $j=(q-1)/2$, $A=[x^{q-1}]f^j$ and $B=[x^{q-2}]f^j$. Then
   $$a_q\equiv A,\qquad e:=E_2^{\rm Katz}(E,\omega)\equiv b_2+12\,B/A\pmod q,\qquad b_2=a_1^2+4a_2.$$
   [VERIFIED NUMERICALLY] This matches PARI `ellpadics2` at every good ordinary prime $5\le q\le5000$ on all six curves (3954/3954; counts in §4).
2. **σ.** Use $t=-x/y$ with the **original** $y$. Then
   $$\frac{\sigma_q(t)}{t}=1+\frac{a_1}{2}t+\frac{8(a_1^2+a_2)+e}{24}t^2+\Bigl(\frac{a_1^3+2a_1a_2+2a_3}{4}+\frac{a_1e}{16}\Bigr)t^3+O(t^4),$$
   $$\log\frac{\sigma_q(t)}{t}=\frac{a_1}{2}t+\frac{5a_1^2+8a_2+e}{24}t^2+\Bigl(\frac{a_1^3}{8}+\frac{a_1a_2}{3}+\frac{a_3}{2}+\frac{a_1e}{24}\Bigr)t^3+O(t^4).$$
   [PROVED symbolically in PARI from the Mazur–Tate ODE with generic $a_i$, and VERIFIED NUMERICALLY against PARI heights.]
3. **Reduction to 389a1.** With $(a_1,a_2,a_3)=(0,1,1)$ and $b_2=4$, the formulas become $e\equiv4+12B/A$ and $\sigma/t=1+\tfrac{8+e}{24}t^2+\tfrac12t^3+O(t^4)$. This is exactly §6, including the cubic term $\tfrac12t^3$ used at anomalous primes.
4. **The verbatim 389a1 formula is wrong for four of the five curves.** 571b1 has the same $(a_1,a_2,a_3)=(0,1,1)$, so the §6 formulas apply to it unchanged. On 433a1, 446d1, 563a1 and 643a1 ($a_1=1$), transplanting $(8+e)/24$, or dropping the linear term $a_1t/2$, gives the wrong $R_\gamma$ mod $q^2$ at every tested prime (469/469). This control was not split into first- and second-digit failures.
5. **446d1 needs a component-group correction.** $c_2=2$, and $P=(2,0)$ and $P+Q=(-2,2)$ reduce to the node at 2.
   - With true denominators, take $n=\operatorname{lcm}(m,2)$.
   - A division-polynomial kernel with $d=\psi_n(U)$ was wrong at every tested $q$ (0/24 for $q<120$), because $\psi_n(P)/d(nP)=2^{\lfloor n^2/4\rfloor}$ ($n\le12$). Use the basis $\{2P,Q\}$ with polarization point $2P+Q=(3/4,-11/8)$, and divide by 4.
6. **q = 5 with a₅ = −4 (433a1, 446d1, 563a1).** Here $m=10=2q$, so $q\mid m$ without being anomalous. The $t^3$-truncated series gets even the leading digit of $R_\gamma$ wrong on 446d1. Use the full σ series or PARI.

## 1. Conventions

$E:y^2+a_1xy+a_3y=x^3+a_2x^2+a_4x+a_6$ is a minimal model with $b_2=a_1^2+4a_2$, $b_4=2a_4+a_1a_3$, $b_6=a_3^2+4a_6$. The invariant differential is $\omega=dx/(2y+a_1x+a_3)$.

Completing the square, $Y=y+(a_1x+a_3)/2$, gives $Y^2=f(x)$ with the same $x$ and $\omega=dx/(2Y)$. For 389a1, $f=x^3+x^2-2x+\tfrac14$, as in §6.

$q\ge5$ is a good ordinary prime, $m=\#E(\mathbf F_q)=q+1-a_q$ and $L=\log_q(1+q)$. For $U\in\{P,Q,P+Q\}$, $n$ is a multiple of $m$ with $nU\in E_1(\mathbf Q_q)\cap\bigcap_\ell E^0(\mathbf Q_\ell)$, and $nU=(A_U/d_U^2,B_U/d_U^3)$ in lowest terms. Then
$$H_U=\frac{2}{n^2L}\log_q\frac{d_U}{\sigma_q(t_U)},\qquad t_U=-\frac{x(nU)}{y(nU)}=-\frac{A_Ud_U}{B_U},\qquad R_\gamma=H_PH_Q-\tfrac14(H_{P+Q}-H_P-H_Q)^2 .$$
[VERIFIED NUMERICALLY] $R_\gamma=\texttt{ellpadicregulator}(E,q,\cdot,[P,Q])/L^2$. Equivalently, PARI's regulator is $4\det$ of the pairing $\log(d/\sigma)/n^2$. The ratio equals $1/4$ to the full working precision ($O(q^5)$ to $O(q^8)$) at six (curve, $q$) pairs. These used the full σ series and covered 389a1, 433a1 and 446d1 at $q=5,7,11,13$ ([`normalization_probe.gp`](../verified_data/regulator_census_general_model/normalization_probe.gp) · [log](../verified_data/regulator_census_general_model/normalization_probe.log)).

## 2. Derivation of e (part 1a)

**Cartier step.** Over $\mathbf F_q$, the Cartier operator on the affine curve $Y^2=f$ gives $V$ on $H^1_{\rm dR}$. Write $C(g\,dx/Y)=Y^{-1}C(gf^{j}dx)$. Since $\deg f^j=3(q-1)/2<2q-2$, only the monomial $x^{q-1}$ survives:
$$V(\omega)=A\,\omega,\qquad V(x\omega)=B\,\omega .$$

**Unit-root line.** Mod $q$ it is $\ker V=\operatorname{im}F$, the conjugate filtration. So $x\omega+s\,\omega$ spans it iff $B+sA=0$, i.e. $s_2\equiv-B/A$.

**PARI convention.** `ellpadics2` normalizes the unit eigenvector as $\eta+s_2\omega$ with $\eta=x\omega$, and $s_2=(b_2-E_2)/12$. Hence $E_2\equiv b_2+12B/A$.

**Scaling.** The factor $\tfrac12$ in $\omega=dx/2Y$ cancels in the ratio, so $e$ does not depend on it.

**Hasse invariant.** $A\equiv a_q$ is the standard Hasse invariant of $Y^2=f$. Since $|a_q|\le2\sqrt q<q/2$ only for $q\ge17$, the residue $A$ fixes $a_q$ (and so $m$) only for $q\ge17$. For $q\le13$, take $a_q$ from a point count.

**Epistemic flag.** Two facts were not re-read from a primary source in this task. They are the identification of the affine Cartier operator with $V$ on $H^1_{\rm dR}$ (Katz; Oda), and the PARI normalization of $s_2$ (taken from the PARI manual text). Test A in §4 is a direct numerical check of the final congruence, which is what the census uses.

## 3. Derivation of the σ expansion (part 1b)

**ODE.** The Mazur–Tate σ is the unique odd solution in $t\mathbf Z_q[[t]]$ of
$$-\frac{d}{\omega}\Bigl(\frac{1}{\sigma}\frac{d\sigma}{\omega}\Bigr)=x(t)+s_2,\qquad\sigma=t+O(t^2).$$

**Closed form in z.** Let $z$ be the formal logarithm, with $\omega=dz$. Then $x(z)=z^{-2}-b_2/12+O(z^2)$ is even. Integrating twice with oddness gives
$$\sigma(z)=z\exp\!\Bigl(-\!\iint\bigl(x-z^{-2}+s_2\bigr)\Bigr)=z+\frac{e}{24}z^3+O(z^5),$$
because $b_2/12-s_2=e/12$.

**Back to t.** Substituting $z=t+\tfrac{a_1}{2}t^2+\tfrac{a_1^2+a_2}{3}t^3+\tfrac{a_1^3+2a_1a_2+2a_3}{4}t^4+\cdots$ gives the expansion in the Summary.

**Symbolic proof** ([`sigma_symbolic.gp`](../verified_data/regulator_census_general_model/sigma_symbolic.gp) / [log](../verified_data/regulator_census_general_model/sigma_symbolic.log)).
- The formal group is built with generic $a_1,\dots,a_6,e$, and the ODE is solved coefficient by coefficient to $O(t^{9})$.
- The ODE residual vanishes through $t^6$ by construction, since those coefficients were solved for. The independent checks are the next two items.
- Oddness $\sigma(\iota t)=-\sigma(t)$, with $\iota t=x/(y+a_1x+a_3)$, forces the free coefficient to $a_1/2$. The oddness residual is zero through $t^7$.
- The $t^1,t^2,t^3$ coefficients and the log expansion match the closed forms.

**$t^4$ coefficient** (for anyone needing an extra digit):
$$\tfrac{115}{576}a_1^4+\bigl(\tfrac{43}{72}a_2+\tfrac{7}{96}e\bigr)a_1^2+\tfrac{29}{24}a_1a_3+\tfrac{7}{36}a_2^2+\tfrac{1}{24}ea_2+\tfrac{5}{12}a_4+\tfrac{1}{1152}e^2 .$$

**Cross-check in the completed model.** In $t'=-x/Y$ the expansion is even:
$$\sigma/t'=1+\tfrac{2b_2+e}{24}t'^2+O(t'^4).$$
Both parameters give the same $R_\gamma$ at every Test B prime.

**Which y.** $t$ must use the original $y$, not $Y$; the two expansions differ. Mixing them (completed-model $f$ for $e$ with original-model $t$) is correct. Mixing the expansions is not.

### Precision needed

| case | log(σ/t) needed mod | terms of log(σ/t) used | E₂ needed mod | result |
|---|---|---|---|---|
| $q\nmid m$ | $q^3$ | $t$, $t^2$ (the $t^3$ term is $O(q^3)$) | $q$ (Cartier) | $H_U$ and $R_\gamma$ mod $q^2$ |
| $m=q$ (anomalous) | $q^4$ | $t$, $t^2$, $t^3$ | $q$ suffices for the **leading digit** | $q^2R_\gamma$ mod $q$, which decides $v=-2$ only |
| $q=5$, $m=10$ | $q^4$ (as anomalous) | $t$, $t^2$, $t^3$ | — | leading digit only if $v(R_\gamma)=-2$; failed on 446d1 ($v=-1$) |

For $q\nmid m$ the linear term $\tfrac{a_1}{2}t$ and the shifted quadratic coefficient $(5a_1^2+8a_2+e)/24$ both matter at the precision needed. When $a_1=0$ the log has no $t$-term, which is why §6 never needed one.

In the anomalous case every $H_U$ and $\langle P,Q\rangle$ has valuation $-2$, while $R_\gamma$ has valuation $-2$. The determinant therefore cancels two orders ([`probe_anomalous_heights.gp`](../verified_data/regulator_census_general_model/probe_anomalous_heights.gp) · [log](../verified_data/regulator_census_general_model/probe_anomalous_heights.log): 389a1 at 859, 563a1 at 71 and 223, 433a1 at 541). The $t^3$-truncation therefore fixes $R_\gamma$ only mod $q^{-1}$. With the full ODE series, agreement with PARI is to $O(q^{4})$ (working precision $q^9$). Dropping the cubic term (control N3) breaks the leading digit.

**Rule for every $q\mid m$ prime.** The $t^3$ kernel is valid exactly when $q^2R_\gamma\not\equiv0\pmod q$. Otherwise, fall back to the full series or PARI. This is why 446d1 at $q=5$ ($v=-1$) fails. An $m=q$ prime with $v\ge-1$ would fail in the same way, but none occurred among the 17 tested. Separately, note that $q=5$ with $a_5=-4$ gives $m=2q$, which escapes a test written as `m == q`.

## 4. Numerical verification

Script: [`verify_general.gp`](../verified_data/regulator_census_general_model/verify_general.gp) · [log](../verified_data/regulator_census_general_model/verify_general.log) (PARI/GP 2.19.1).

The models and generators come from [`sw_exclusions/curves.json`](../verified_data/sw_exclusions/curves.json) (Cremona). On all six curves the generators lie on the curve, and `ellsaturation` at primes < 200 leaves the regulator unchanged. Torsion is trivial on all six.

**Test A** (e vs `ellpadics2`, $5\le q\le5000$) and **Test B** (σ-formula regulator vs PARI mod $q^2$, non-anomalous good ordinary $5\le q\le700$, $n=\operatorname{lcm}(m,\operatorname{lcm}_\ell c_\ell)$):

| curve | Test A: e matches | Test B: $R_\gamma$ mod $q^2$ | t′-form agrees | N1 fails | N2 fails | N4 fails |
|---|---|---|---|---|---|---|
| 389a1 | 662/662 | 120/120 | 120/120 | 0/120 | 0/120 | — |
| 433a1 | 660/660 | 118/118 | 118/118 | 118/118 | 118/118 | — |
| 446d1 | 662/662 | 117/117 | 117/117 | 117/117 | 117/117 | 41/41 |
| 563a1 | 663/663 | 118/118 | 118/118 | 118/118 | 118/118 | — |
| 571b1 | 655/655 | 119/119 | 119/119 | 0/119 | 0/119 | — |
| 643a1 | 652/652 | 116/116 | 116/116 | 116/116 | 116/116 | — |

**Test A.** $A\equiv a_q$ held at every prime (0 failures).

**Test B.** The only nonzero valuations were $v_{13}(R_\gamma(433\mathrm a1))=v_7(R_\gamma(446\mathrm d1))=1$. These are exactly the rows of the paper's Table 1 with $p\le700$ for these six curves. Wall time was 517 s for the whole script.

**Negative controls (Test B primes).**
- **N1:** the 389a1 formula $1+\tfrac{8+e}{24}t^2$ used verbatim.
- **N2:** the general formula without $a_1t/2$.
- **N4:** $n=m$ without the component correction. This control applies to 446d1 only.

On 389a1 and 571b1, N1 and N2 coincide with the general formula, so their 0 failures are expected.

**Anomalous and q | m primes** (list to 20 000; regulator tests to 3000):

| curve | anomalous ($a_q=1$) and $q\mid m$ primes $<20\,000$ | tested ($\le3000$): $v(R_\gamma)$ | full σ vs PARI | $t^3$-truncated, Cartier $e$: leading digit | N3 (no cubic) |
|---|---|---|---|---|---|
| 389a1 | 859, 1213, 1493, 1951, 2521, 12697 | −2 (5/5) | $O(q^4)$ 5/5 | OK 5/5 | wrong 5/5 |
| 433a1 | **5** ($a_5=-4$), 541, 2029, 4993, 5101, 14923, 16763, 18133, 18679 | −2 (3/3) | 3/3 | OK 3/3 | wrong 3/3 |
| 446d1 | **5** ($a_5=-4$), 17, 1153, 3821, 6029, 7393, 13711, 19471 | −1 at 5; −2 at 17, 1153 | 3/3 | **WRONG at 5**; OK at 17, 1153 (with $n=2m$) | wrong 3/3 |
| 563a1 | **5** ($a_5=-4$), 71, 223, 401, 4243 | −1 at 5; −2 at 71, 223, 401 | 4/4 | OK 4/4 | OK at 5; wrong 3/3 |
| 571b1 | 1993, 2593, 4139, 5419, 6763 | −2 (2/2) | 2/2 | OK 2/2 | wrong 2/2 |
| 643a1 | 971, 1409, 2851, 3109, 3511, 5101, 6709, 7681, 8779, 12251, 17137 | −2 (3/3) | 3/3 | OK 3/3 | wrong 3/3 |

Every $m=q$ prime tested has $v_q(R_\gamma)=-2$, as for 389a1 in §6. The $q=5$, $m=10$ rows have $v=-2$ (433a1) or $-1$ (446d1, 563a1).

In every tested row, changing the second digit of $e$ (values $0,\dots,30$ scanned) leaves the leading digit of $R_\gamma$ unchanged: the differences have valuation $\ge0>v(R_\gamma)$. This strengthens §6's "digits 0 and 1 coincide".

## 5. Edge cases for the five curves (part 3)

| curve | model | b₂ | N, c_ℓ | flags |
|---|---|---|---|---|
| 433a1 | [1,0,0,0,1] | 1 | 433 prime, c=1 | $a_1=1$; $a_5=-4$ ($m=10$); anomalous: 5 (m=10), 541, 2029, 4993, … (9 below 20 000) |
| 446d1 | [1,−1,0,−4,4] | −3 | 2·223; $c_2=2$ ($I_2$), $c_{223}=1$ | $a_1=1$; component correction (below); $a_5=-4$; anomalous: 5 (m=10), 17, 1153, 3821, … (8 below 20 000) ($q=17$ needs $n=34$); exclude $q=223$ |
| 563a1 | [1,1,1,−15,16] | 5 | 563 prime, c=1 | $a_1=a_3=1$; $a_5=-4$; anomalous: 5 (m=10), 71, 223, 401, 4243 |
| 571b1 | [0,1,1,−4,2] | 4 | 571 prime, c=1 | **same $(a_1,a_2,a_3,b_2)$ as 389a1**: §6 formulas apply verbatim; anomalous: 1993, 2593, 4139, 5419, 6763 |
| 643a1 | [1,0,0,−4,3] | 1 | 643 prime, c=1 | $a_1=1$, $a_3=0$; anomalous: 971, 1409, 2851, … (11 below 20 000) |

**Component group (446d1).**
- $P=(2,0)$ and $P+Q=(-2,2)$ reduce to the singular point at 2, while $Q=(1,0)$ and $2P=(3,-5)$ do not. The sigma formula $H=\tfrac{2}{n^2L}\log(d/\sigma)$ holds only for $nU\in E^0(\mathbf Q_\ell)$ at every $\ell$.
- **With true denominators:** $n=m$ fails mod $q^2$ at every odd-$m$ prime (N4), and $n=\operatorname{lcm}(m,2)$ passes.
- **With a division-polynomial (EDS) kernel ($d=\psi_n(U)$, as in `uniformity_wall/sigma.py`):** [`probe_psi_denominator.gp`](../verified_data/regulator_census_general_model/probe_psi_denominator.gp) shows $|\psi_n(P)|/d(nP)=|\psi_n(P+Q)|/d(n(P+Q))=2^{\lfloor n^2/4\rfloor}$ for $n\le12$, so even $n$ does not help.
- **Fix:** use $\{2P,Q\}$ with polarization point $2P+Q=(3/4,-11/8)$. This point is non-integral, so take $d=2^{n^2}|\psi_n|$. Then $R_\gamma(P,Q)=R_\gamma(2P,Q)/4$.
- **Result** ([`probe_446d1_basis.gp`](../verified_data/regulator_census_general_model/probe_446d1_basis.gp)): 24/24 agree with PARI mod $q^2$ for $q<120$, against 0/24 for the uncorrected EDS kernel.
- **Existing results are unaffected.** The paper's 18-curve census (`sw_exclusions/scan`) uses PARI `ellpadicheightmatrix`/`ellpadicregulator`, which agree with the corrected formula. So Table 1 (446d1 at 7 and 3001) is not affected. The trap applies only to a new fast kernel.

**Other flags.**
- **$q=5$ with $a_5=-4$** (433a1, 446d1, 563a1). $5\mid m=10$, but $m\ne q$. The §6 dichotomy "$q\nmid m$ / $m=q$" misses this case. Treat it like the anomalous case, with the full series.
- **Small $q$.** $A\bmod q$ fixes $a_q$ only for $q\ge17$.
- **Bad and supersingular primes.**
  - $q\mid N$ is excluded: 223 (446d1) and $N$ itself (prime conductors).
  - Supersingular $q$ ($A\equiv0$) is excluded. The ordinary $e$ is undefined there.
  - $q\in\{2,3\}$ is excluded (the denominators 24, 16, 3).
- **Torsion and saturation.** Trivial torsion on all five. Bases saturated at primes < 200 (the Cremona bases are full Mordell–Weil bases).

## 6. Exploration (≈30%)

- [VERIFIED NUMERICALLY] *Hypothesis: for integral $U$ on a minimal model, $|\psi_n(U)|=d(nU)$ iff $U\in E^0(\mathbf Q_\ell)$ for all $\ell$.* The ratio was 1 for all integral points in $E^0$ tested on 389a1, 446d1 and 643a1 ($n\le12$). On 446d1 the excess is exactly $2^{\lfloor n^2/4\rfloor}$ for both singular points ($n\le12$).
- [VERIFIED NUMERICALLY] *Anomalous primes: the leading digit $q^2R_\gamma\bmod q$ does not depend on the second digit of $E_2$.* This holds at all 20 tested $q\mid m$ primes ≤ 3000 on the six curves.
  - **Resolved in RC-2** ([anomalous_e2_invariance.md](anomalous_e2_invariance.md)). The shift is the rank-one form $-\tfrac{\Delta}{12L}\lambda\otimes\lambda$. Since $\lambda\equiv0\pmod q$ on the index-$q$ sublattice, $R\bmod\mathbf Z_q$ depends only on $E_2\bmod q$. No alignment with the leading Gram part is needed.
- [OBSERVATION, read off the formula] 571b1 and 389a1 share $(a_1,a_2,a_3)=(0,1,1)$. Their σ expansions agree to $O(t^4)$, where $a_4$ first enters.
