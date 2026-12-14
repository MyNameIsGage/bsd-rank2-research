# The order-ten calculation at 5

Use the [first-column lemma and its notation](proof.md) at $p=5$, with $m=10$. Let $d=25R_\gamma$ in the original basis and let $c_6$ be its minimal model's invariant. We show
$$
E(\mathbf Q_5)[5]\ne0\iff 25\mid c_6,\qquad
\kappa\equiv (2c_6/5)d\pmod5,
$$
and the latter congruence holds **modulo 25 whenever its right side is zero modulo 5**. Thus
$$
\min(2,v_5(\kappa))=\min(2,v_5(d)+v_5(c_6)-1).
$$
Take $v_5(0)=+\infty$. No assertion of exact equality beyond this truncation is intended.

## A normalized lift

Complete the square and remove the quadratic term over $\mathbf Z_5$. Over $\mathbf F_5$, a curve $y^2=x^3+a x+b$ with ten points has one zero and four nonzero squares among the five cubic values. For $f=x^3+ax+b$, summing $f^2$ and $f^3=f$ on the field gives $4=-2a$ and $0=-6ab$ by the power sums. Hence $a=-2$ and $b=0$. Since 4 is invertible, scaling by a unique fourth root $u\equiv1\bmod5$ of $a_{\rm lift}/(-2)$ makes the new short equation
$$
Y^2=X^3-2X+B,\qquad B=-c_6/(864u^6)\in5\mathbf Z_5,\qquad x=u^2 X+r_0.
$$
This change preserves the formal log up to the factor $u^{-1}$, from the invariant differential. The point $(1,2)$ has order five, by doubling twice to get $(4,1)$ and $(1,3)$. Multiply the pivot by an integer prime to five so that $U=M f_1$ reduces to $(1,2)$ in short coordinates. This basis change multiplies $d$ and the contraction by the same unit square, which cancels from the congruences. In particular we may work throughout with the ratio factor $\chi$ in the first-column identity without dividing by $d$.

For $T=-\bar U=(1,3)$ the three Miller slopes are $1,2,1$. The normalized parameter agrees to first order modulo 5 with the original one. Hence $c=1/M\bmod5$.

## First digit

We use the usual division polynomials ([Kohel, Chapter 2](https://www.i2m.univ-amu.fr/perso/david.kohel/pub/thesis.pdf#page=17)), with $X([n]U)=\phi_n/\psi_n^2$ and $Y([n]U)=\omega_n/\psi_n^3$. On the normalized short model put
$$
\begin{aligned}
f&=X^3-2X+B,\\
g&=3X^4-12X^2+12BX-4,\\
h&=X^6-10X^4+20BX^3-20X^2+8BX-8B^2+8.
\end{aligned}
$$
Then $\psi_2=2Y$, $\psi_3=g$, $\psi_4=4Yh$ and $\psi_5=32f^2h-g^3$. At $(X,B)=(1,0)$ the value and the $X,B$ derivatives of $\psi_5$ are $1525,5060,-3844$. Hence $\psi_5(U)\equiv B\bmod25$. At the reduced point $(1,2)$,
$$
(\psi_2,\psi_3,\psi_4,\psi_5,\psi_6,\psi_7)=(4,2,2,0,3,3).
$$
Indeed $\psi_6=(\psi_3/\psi_2)(\psi_5\psi_2^2-\psi_4^2)$ and $\psi_7=\psi_5\psi_3^3-\psi_2\psi_4^3$. Thus $\phi_5=X\psi_5^2-\psi_4\psi_6\equiv4$ and $\omega_5=(\psi_7\psi_4^2-\psi_3\psi_6^2)/(2\psi_2)\equiv3\bmod5$. The short parameter $-\phi_5\psi_5/\omega_5$ of $5U$ is $2B\bmod25$. Its formal log agrees to this precision. As $u\equiv1\bmod5$,
$$
M w_1=\lambda_E(U)\equiv 2B/5\equiv 2c_6/5\bmod5.
$$
The local criterion follows. Also $\chi\equiv w_1/c\equiv2c_6/5\bmod5$, proving the first digit and, when $5\mid d$, the claimed congruence modulo 25 by $\kappa\equiv d\chi\bmod25$.

## Split case with unit determinant

It remains to treat $25\mid c_6$ with $5\nmid d$. As in the [numerator check](proof.md#independent-numerator-check), change $f_1$ by a multiple of a kernel basis element to arrange $\lambda_E(f_1)\in25\mathbf Z_5$. This preserves the reduction of $U=M f_1$ since $M$ kills the prime-to-five part. Write $X(U)=1+5t$ and $B=25b$. Now $W=5U$ has formal parameter in $125\mathbf Z_5$, hence $\psi_5(U)\equiv0\bmod125$. From the displayed polynomial, $\partial_X^2\psi_5(1,0)\equiv0\bmod5$ and
$$
0\equiv\psi_5(U)/25\equiv1+2t+b\bmod5,\qquad t\equiv2(1+b)\bmod5.
$$

Let $a_W$ be the numerator of the original rational $x(W)$. Since $U$ is nonsingular at every bad prime, the denominator multiplication identity gives $d_W=\pm d_U^{25}\psi_{5,\rm old}(U)$ ([Balakrishnan–Çiperiani–Stein, Proposition 5.2](https://wstein.org/papers/Heights/heegner_padic_height.pdf#page=14)). Here $\psi_{5,\rm old}=u^{24}\psi_5$ by the division divisor and leading term $5x^{12}$. Therefore
$$
a_W=d_U^{50}\big(u^{50}\phi_5(U)+r_0 u^{48}\psi_5(U)^2\big).
$$
Both $u$ and $d_U$ are 5-adic units. Their fiftieth powers contribute zero to the log modulo 125, and the second summand vanishes modulo 125. This step accounts for the global denominator even though the short model is only local.

Modulo 125 the recurrences for $\psi_5,\psi_6$ now give $\psi_4\equiv(\psi_3/\psi_2)^3$ and $\phi_5\equiv(\psi_3/\psi_2)^{10}$. Put $q=g^2/(4f)$. Substitution gives
$$
q\equiv-(19+5t)/4\equiv-1-15b\bmod25,\qquad
\phi_5\equiv q^5\equiv-1-75b\bmod125.
$$
It follows that $\log_5(a_W)\equiv75b\bmod125$ and $M^2 A_{11}\equiv\log_5(a_W)/L\equiv15b\bmod25$ in this adjusted basis. Since $w_1\equiv0\bmod25$ and $c^{-1}\equiv M\bmod5$,
$$
\chi\equiv-15b\equiv 2c_6/5\bmod25 .
$$
This completes the proof. As a separate algebra check, [order10.gp](order10.gp) exhausts all 625 choices of $X\equiv1$, $B\equiv0\bmod5$ modulo 125, including 125 split and 25 adjusted choices, using PARI's division polynomials.

For $5077\mathrm a1$, $c_6=-5400$, $v_5(c_6)=2$, and $d\equiv1\bmod25$ on the recorded basis. The predicted $\kappa\equiv15\bmod25$ explains its exact valuation one despite $v_5(R_\gamma)=-2$. For $446\mathrm d1$ and $563\mathrm a1$, $v_5(c_6)=1$ and $v_5(d)=1$, so it is the determinant that supplies the single factor of five.
