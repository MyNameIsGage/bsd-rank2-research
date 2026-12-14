# Depth reduction for binomial weights of arbitrary degree

We follow §2 and Lemma 3.1 of the v2 manuscript at commit cca8ef9. The lemma there already allows general integral polynomial weights and §3 starts with $1\le r<p$. Here we spell out the uniform computation, its exact precision boundary and a continuation past that boundary. The coefficient degree $r$ need not be the Mordell–Weil rank for depth reduction.

## Setting and formula for $1\le r<p$

Use an odd good ordinary prime $p$ (the manuscript takes $p\ge5$). Assume that the connected-period plus symbol $s$ is $p$-integral, even and periodic of period one. Let $c_\infty=\#\pi_0(E(\mathbf R))$, $\gamma=1+p$, $L=\log_p\gamma$, $\eta(x)=\log_p(x)/L$ on units, and $\alpha$ the unit root of $X^2-a_p X+p$. Write
$$
\mu_k(b)=\frac{\alpha^{-k}s(b/p^k)-\alpha^{-k-1}s(b/p^{k-1})}{c_\infty},
\qquad
A(T)=\int(1+T)^{\eta(x)}\,d\mu_E(x)=\sum_{r\ge0}c_rT^r .
$$
The domain is $\mathbf Z_p^\times$ and $\mu_k(b)$ is the mass of $b+p^k\mathbf Z_p$. Additivity follows from $\sum_{t=0}^{p-1}s((x+t)/p)=a_p s(x)-s(px)$ and $\alpha^2-a_p\alpha+p=0$. This gives an integral bounded measure. Put
$$
F_r(y)=\binom yr,\qquad
S_{b,d}=\sum_{t=0}^{p-1}t\,s((b+p^dt)/p^{d+1}).
$$

**Theorem.** If $1\le r<p$ and $y=\eta(b)$ with $p\nmid b$, then
$$
\int_{b+p^2\mathbf Z_p} F_r(\eta)\,d\mu_E
\equiv F_r(y)\mu_2(b)+
\frac{p\alpha^{-3}}{c_\infty b}F'_r(y)S_{b,2}\pmod{p^2}.
$$
Summing over $1\le b<p^2/2$ prime to $p$ and doubling gives $c_r$.

**Proof.** The logarithm sends multiplication by $1+p^k\mathbf Z_p$ to increments in $p^{k-1}\mathbf Z_p$ in the $\eta$ coordinate. Thus $\eta\bmod p^2$ is constant at depth three. On the $t$th child at depth three,
$$
\eta(b+p^2t+p^3z)=y+pt/b+O(p^2)
$$
since $L/p\equiv1\bmod p$. All Taylor coefficients of $F_r$ lie in $\mathbf Z_p[y]$ because $r!$ is a unit. The constant and linear terms alone survive. Additivity gives the constant term. In $\sum_t t\mu_3(b+p^2t)$ the old symbol is independent of $t$, and $\sum t=p(p-1)/2\equiv0\bmod p$. The remaining term gives the asserted correction. Finally $\eta(-b)=\eta(b)$ and $S_{-b,2}\equiv-S_{b,2}\bmod p$ by reindexing. Replacing $b$ by $b+k p^2$ increases $y$ by $kp/b\bmod p^2$ and changes $S_{b,2}$ by $-k(a_p s(b/p^2)-s(b/p))\bmod p$. These changes cancel.

Compute $F_r,F_r'$ without dividing by a possibly zero $y-j$. Start at $(u,v)=(1,0)$ and for $0\le j<r$ replace this pair simultaneously by $((y-j)u,(y-j)v+u)$. Divide both by $r!$. The constant needs two digits and the derivative only one. For rank four,
$$
F_4(y)=(y^4-6y^3+11y^2-6y)/24,\qquad
F'_4(y)=(4y^3-18y^2+22y-6)/24.
$$

## The same Hecke rows for every degree

Decompose the path $\infty\to b/p^d$ into Farey edges $gD_0$ with $D_0=\{\infty\to0\}$. For a lift $v$ of the bottom-row coset put $B_u(v)=s(\gamma_u v D_0)$, where $\gamma_u x=(x+u)/p$ for finite $u$ and $\gamma_\infty x=px$. For
$gv^{-1}=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\in\Gamma_0(N)$, the label is
$u=(B+tD)/(A+tC)$ in $\mathbf P^1(\mathbf F_p)$. Indeed $\gamma_tgv^{-1}\gamma_u^{-1}$ has integral entries, determinant one and lower left entry divisible by $N$, also for the pole since $p\nmid N$. Hence the weighted sum on each edge is the first moment of a permuted row. Let $U=\sum_u B_u=a_p s(vD_0)$ include infinity, $J=\sum_{u<p}uB_u$ and $H_x=\sum_{u<p,u\ne x}B_u/(u-x)$.
Solving for $t$ gives
$$
\sum_{t<p} t\,s(\gamma_tgD_0)\equiv
\begin{cases}
(AJ-B(U-B_\infty))/D,& C=0,\\
-(A/C)(U-B_{D/C})-H_{D/C}/C^2,& C\ne0
\end{cases}
\quad\text{in }\mathbf F_p.
$$
In the second case $t=-A/C-1/(C^2(u-D/C))$, with $u=D/C$ missing and $t=-A/C$ at infinity. Summing the edge moments gives $S_{b,d}$. Neither $r$ nor $d$ enters row construction.

## Raw moments and the vanishing test

Use $M_j=\int\eta^j\,d\mu_0$ with $\mu_0=c_\infty\mu_E$. Define signed first-kind Stirling numbers by $y^{\underline r}=\sum_j s(r,j)y^j$ and second-kind numbers by $y^j=\sum_i {j\brace i}y^{\underline i}$. These polynomial identities give **exactly** in $\mathbf Q_p$
$$
c_r=\frac{1}{c_\infty r!}\sum_{j=1}^r s(r,j)M_j\quad(r\ge1),
\qquad M_j=c_\infty\sum_{i=0}^j {j\brace i}i!\,c_i .
$$
In particular $M_0=c_\infty c_0$. For $r<p$ both changes of coordinates through degree $r$ are invertible modulo $p^2$. Each monomial of any degree admits the depth-two formula with weights $y^j,jy^{j-1}$ (derivative zero at $j=0$). In particular
$$
c_4=(M_4-6M_3+11M_2-6M_1)/(24c_\infty).
$$

If $A\in T^r\mathbf Z_p[[T]]$, then $M_0=\cdots=M_{r-1}=0$ exactly and $M_r=c_\infty r!c_r$. For an elliptic curve the order assumption follows under the hypotheses of v2 Proposition 2.1, using the Kato divisibility and Stein–Wuthrich bound cited there. Rank alone is not used to infer this for arbitrary measures. The audit computes all lower entries before the comparison. At $r\ge p$, moments known only modulo $p^2$ generally lose information when divided by $r!$. Precision $2+v_p(r!)$ on the numerator suffices.

## What breaks at $p\le r$

The size of a logarithm increment matters even for integer-valued weights. Write $m=\lfloor\log_p r\rfloor$. Binomial translation gives
$$
F_r(y+h)-F_r(y)=\sum_{j=1}^r \binom hj F_{r-j}(y),\qquad
F'_r(y)=\sum_{j=1}^r\frac{(-1)^{j-1}}j F_{r-j}(y).
$$
For $v_p(h)=s$, the identity $\binom hj=(h/j)\binom{h-1}{j-1}$ bounds its valuation below by $s-v_p(j)$. For $s\ge m+1$,
$$
\binom hj=\frac{(-1)^{j-1}h}{j}\prod_{i=1}^{j-1}(1-h/i),
\qquad
F_r(y+h)-F_r(y)-hF'_r(y)\in p^{2(s-m)}\mathbf Z_p.
$$
Indeed every factor differs from 1 by a multiple of $p^{s-m}$. We also have $p^m F'_r(y)\in\mathbf Z_p$ and
$$
p^mF'_r(y)\equiv
\sum_{a=1}^{\lfloor r/p^m\rfloor}(-1)^{a-1}a^{-1}F_{r-ap^m}(y)\pmod p.
$$

* **Freezing fails.** At the old depth three take $h=p^2$. The coefficient of $F_{r-p}$ in the difference is $\binom{p^2}p$, of valuation one. Divisibility of an integer-valued polynomial at every integer forces its binomial coefficients to be divisible too, by successive forward differences at zero. Thus some value fails for every $r\ge p$.
* **At $r=p$ the exact-shift Taylor remainder is still zero modulo $p^2$ for $h\in p\mathbf Z_p$.** Only $j=p$ is delicate. Its product is $1-h\sum_{i=1}^{p-1}1/i\equiv1\bmod p^2$ by pairing $i,p-i$. But $pF'_p\equiv1\bmod p$, so replacing the actual $h$ by $pt/b+O(p^2)$ loses a digit.
* **From $r=p+1$ the Taylor remainder itself can fail.** At $h=p$ its $F_{r-p-1}$ coefficient is $\binom p{p+1}+p/(p+1)=p/(p+1)$ for odd $p$. Again forward differences rule out uniform divisibility.

**Shifted-depth theorem.** Take $d=m+2$. The weights are constant modulo $p^2$ at depth $d+1$, and
$$
\int_{b+p^d\mathbf Z_p} F_r(\eta)\,d\mu_E
\equiv F_r(y)\mu_d(b)+
\frac{p\alpha^{-(d+1)}}{c_\infty b}\big(p^m F'_r(y)\big)S_{b,d}\pmod{p^2}.
$$
Indeed the increment to a child is $p^{m+1}t/b\bmod p^{m+2}$. Apply the bounds above and the same measure summation. The freezing depth is sharp uniformly: at one level less the coefficient $\binom{p^{m+1}}{p^m}$ has valuation one by the product formula. Any such logarithm shift is realized by multiplication by $\gamma^{p^{m+1}}$. The constant weight needs $y\bmod p^{m+2}$. Use the binomial polynomial on an integer representative, with the factorial division performed before reduction.

## A second option when lower coefficients vanish

There is an aggregate correction retaining depth three at the cost of more precise masses. Put $Q=p^2$, $\omega=(1+T)^Q-1$, and let $C=\sum_{i=0}^{Q-1}\nu_i(1+T)^i$ use the masses for $\eta\equiv i\bmod Q$. Thus $C$ is the projection using canonical logarithm representatives. In $\mathbf Z_p[[T]]$, $C-A\in(\omega)$ because the natural map to the cyclic group ring of order $Q$ sends $1+T$ to its generator. Its kernel is $(\omega)$ by division by this monic distinguished polynomial, and reduction of the integral follows first on point masses, then by continuity.

Let $L_Q=QT/\omega\in\mathbf Q_p[[T]]$. Then $L_Q(C-A)\in p^2 T\mathbf Z_p[[T]]$. If $A\in T^r\mathbf Z_p[[T]]$, the constant term of $L_Q$ is 1, giving
$$
c_r\equiv [T^r]\bigl(L_Q C\bigr)\pmod{p^2}.
$$
If lower coefficients are known, subtract $\sum_{i<r}c_i[T^{r-i}]L_Q$ with enough precision. This uses additional mass digits, even though $C$ has the same support.

With $c_0=0$ exact, $2+\lfloor(r-1)/(p-1)\rfloor$ mass digits suffice for the leading coefficient. In fact $[T^i]L_Q^{-1}=\binom{Q-1}{i}/(i+1)$ has valuation at least $-i/(p-1)$, so inversion gives the same bound for $L_Q$. The constant coefficient of $C$ is set to zero exactly. The degree-$i$ terms of $L_Q$ required then have $i\le r-1$.

This precision is sharp for general integral measures. For $r<p$ the transform $pT^r$ already shows one mass digit is insufficient. For $t=\lfloor(r-1)/(p-1)\rfloor\ge1$, $k=t(p-1)$, write $l_i=[T^i]L_Q$. Only $i=p-1$ attains the inverse-series slope among positive degrees of $L_Q^{-1}$, since $p^a-1>a(p-1)$ for $a>1$ and $\binom{Q-1}{p-1}$ is a unit. Thus $v_p(l_k)=-t$ by geometric inversion. The polynomial
$$
p^{t+1}T^{r-k}-\omega p^{t-1}T^{r-k-1}\sum_{i<k}l_iT^i
$$
is integral, its projection vanishes modulo $p^{t+1}$, and factoring out $\omega p^{t-1}T^{r-k-1}$ shows it starts in degree $r$ with coefficient $p^{t+1}l_k$ of valuation one. Such polynomials are transforms of linear combinations of atoms at integer log coordinates.

For a short concrete failure of the uncorrected sum take $r=p$ and $A=(1+T)^{Q-p}T^p$. Only the final exponent $Q$ wraps to 0. Thus $[T^p]C=1-\binom Qp\not\equiv1\bmod p^2$ despite exact lower vanishing. [boundary.py](boundary.py) checks this and other finite measures, plus six higher coefficients on the actual curve. These algebraic arguments introduce no preprint hypotheses.
