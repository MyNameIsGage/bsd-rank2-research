# Modulo $p^3$ reduction for ordinary Hecke rows

## Setting and result

Take an odd good ordinary prime $p$, level $N$, and an even, period-one, $p$-integral connected-period plus symbol $s(x)$ on the path $\infty\to x$. Assume the weight-two Hecke relation
$$
\sum_{t=0}^{p-1}s((x+t)/p)=a_p s(x)-s(px).
$$
Write $\alpha$ for the unit root of $X^2-a_pX+p$, $c_\infty$ for the real component count, $s_d(b)=s(b/p^d)$, and
$$
m_d(b)=\alpha^{-d}s_d(b)-\alpha^{-d-1}s_{d-1}(b),\qquad
\mu_d(b)=m_d(b)/c_\infty .
$$
Only unit discs $b+p^d\mathbf Z_p$ with $d\ge1$ are used. Summing the child masses gives $m_d$ because $\alpha^{-d-1}a_p-p\alpha^{-d-2}=\alpha^{-d}$. Hence they define bounded measures $\mu_0^{\rm conn}=c_\infty\mu$ and $\mu$ on $\mathbf Z_p^\times$. Write
$$
\gamma=1+p,\quad L=\log_p(\gamma),\quad U=p/L,\quad
\eta(x)=\log_p(x)/L,\quad F_r(y)=\binom yr,\quad
c_r=[T^r]\int(1+T)^\eta\,d\mu=\int F_r(\eta)\,d\mu.
$$
Here $\log_p$ kills the Teichmüller part. The first result needs no rank, BSD or order-of-vanishing hypothesis.

**Theorem.** For $r\ge1$ let $m=\lfloor\log_p r\rfloor$. The sharp uniform depth for pointwise constancy of $F_r(\eta)\bmod p^3$ is $m+4$. For $r<p$, evaluate at depth two with two successive row moments as follows. Fix any unit lift $b$ of a depth-two disc, let $y=\eta(b)$, and choose a complete set $I$ of integer digits modulo $p$. Put
$$
T_j=\sum_{t\in I}t^j,\qquad S_{j,d}(b)=\sum_{t\in I}t^j s_{d+1}(b+p^dt),\qquad
D_d(b)=\sum_{t\in I} S_{1,d+1}(b+p^dt).
$$
The inner digit for $D$ can always be $0,\ldots,p-1$ since only its residue modulo $p$ matters. Define
$$
X_d=\alpha^{-d-1} S_{1,d}-\alpha^{-d-2}s_d(b)T_1,\quad
Y_d=\alpha^{-d-1} S_{2,d}-\alpha^{-d-2}s_d(b)T_2,\quad
Z_d=\alpha^{-d-2} D_d.
$$
For $d=2$ the parent contribution, multiplied by $c_\infty$, is
$$
\boxed{\displaystyle
c_\infty\int_{b+p^d\mathbf Z_p} F_r(\eta)\,d\mu
\equiv m_d(b)F_r(y)
+\left(\frac{pU}{b}X_d+\frac{p^2}{b} Z_d\right)F'_r(y)
+\frac{p^2}{b^2}Y_d\frac{F''_r(y)}{2}
\pmod {p^3}.}
\tag{1}
$$
Sum over $b\bmod p^2$ prime to $p$ and divide by $c_\infty$. The required precision is three digits for the constant, two for $U,X_d,F'_r$, and one for $Y_d,Z_d,F''_r/2$. The formula also holds for any polynomial over $\mathbf Z_p$, including monomials of arbitrary degree.

**Shifted version.** For arbitrary $r$ use $d=m+2$ in (1) and replace $F'_r,F''_r/2$ by $p^mF'_r,p^{2m}F''_r/2$ respectively. Use $y$ modulo $p^{m+3}$. One further option, a single step from depth four to depth three for $r<p$, is
$$
c_\infty\int_{a+p^3\mathbf Z_p} F_r(\eta)\,d\mu
\equiv m_3(a)F_r(\eta(a))+
\frac{p^2\alpha^{-4}}a F'_r(\eta(a))S_{1,3}(a)\pmod{p^3}.
\tag{2}
$$

## Sharpness and Taylor precision

The odd-prime logarithm identifies $1+p^k\mathbf Z_p$ with $p^k\mathbf Z_p$ for $k\ge1$. This follows from the convergent log and exponential series, inverse on those groups, with leading term preserving valuation. Thus increments at depth $k$ run through $p^{k-1}\mathbf Z_p$ in the $\eta$ coordinate. For $h\in p^{m+3}\mathbf Z_p$, Vandermonde gives
$$
F_r(y+h)-F_r(y)=\sum_{j=1}^r\binom hj F_{r-j}(y),\qquad
\binom hj=\frac hj\binom{h-1}{j-1}\in p^3\mathbf Z_p.
$$
The binomial polynomials are integer-valued on $\mathbf Z_p$ by density. At the preceding depth use $h=p^{m+2}$. The coefficient of $F_{r-p^m}$ has valuation exactly two by
$$
\binom hj=\frac{(-1)^{j-1}h}{j}\prod_{i=1}^{j-1}(1-h/i)
$$
at $j=p^m$. All factors in the product are units. If the difference were divisible by $p^3$ at every nonnegative integer, so would be every forward difference at zero, which extracts each binomial-basis coefficient. This is a contradiction. A witnessing $y$ and $y+h$ are realized by $\gamma^y,\gamma^{y+h}$. This proves sharpness for pointwise freezing. Special measures can have accidental cancellations.

For $h=p^m H$, the same product shows that each coefficient of $\binom{p^m H}j$ in $H$ is integral for $j\le r$, since $p^m/i$ and $p^m/j$ are integral. Consequently $F_r(y+p^mH)$ is a polynomial in $H$ over $\mathbf Z_p$. Its first three coefficients are $F_r(y),p^mF'_r(y),p^{2m}F''_r(y)/2$. For $H\in p\mathbf Z_p$ the rest vanishes modulo $p^3$. Translating this integral polynomial by $p^3 z$ also justifies using any representative of $y\bmod p^{m+3}$.

For $d=m+2$ and $x=b+p^d(t+pz)+p^{d+2}w$ one has
$$
H=\frac{\eta(x)-y}{p^m}
\equiv\frac{pU}b t+\frac{p^2}b z\pmod{p^3},\qquad
H^2\equiv\frac{p^2}{b^2}t^2\pmod{p^3}.
$$
In the log series the $n$th term for $n\ge2$ has scaled valuation at least $nd-v_p(n)-1-m\ge3$, using $v_p(n)\le n-2$ for odd $p$. Also $U\equiv1\bmod p$. To two digits, $U\equiv1+p/2\bmod p^2$ for $p\ge5$. At $3$, the cubic term in $L/p$ contributes $p^2/3$ and $U\equiv4\bmod9$. The $p=2$ logarithm and generator require a different setup.

Sum over $(t,z)$ with masses $m_{d+2}$. Additivity gives the constant term and turns $t,t^2$ into $X_d,Y_d$. In the $z$ term the old symbol has a factor $\sum z\equiv0\bmod p$, so only $Z_d$ survives. This proves (1) and its extension. At depth three for $r<p$ the increment is simply $p^2z/a\bmod p^3$, which proves (2). The nested term uses next-layer information. In fact the even atomic measures $(\delta_1+\delta_{-1})/2$ and $(\delta_{1+p^3}+\delta_{-1-p^3})/2$ have identical depth-three masses. Their $F_2$ integrals differ by $-p^2/2\bmod p^3$ since $\eta(1+p^3)\equiv p^2\bmod p^3$. Thus evenness and additivity alone cannot recover the third digit from depth-three masses.

For $r<p$ the integrator starts at $(f,g,h)=(1,0,0)$ and for $j=0,\dots,r-1$ replaces the triple by
$$
\frac1{j+1}\big((y-j)f,\ (y-j)g+f,\ (y-j)h+g\big).
$$
These are $F_{j+1},F'_{j+1},F''_{j+1}/2$. No division by $y-j$ occurs. Above the cutoff compute the falling factorial triple over the integers before scaling and dividing by $r!$.

## What cancels

* With digits $0,\ldots,p-1$, $T_1=p(p-1)/2$ only has valuation one. Dropping the old symbol in $X_d$ can lose the third digit. With centered digits $-(p-1)/2,\ldots,(p-1)/2$, $T_1=0$ exactly. The inner sum $D_d$ must use the corresponding child lifts.
* $T_2\equiv0\bmod p$ for $p\ge5$ by the sum of squares formula, while $T_2\equiv2\bmod3$ at $3$. Thus the **unweighted** old square term drops out for $p\ge5$. The weighted $S_{2,d}$ need not vanish. At $3$ and $r=2$, $b^{-2}\equiv1\bmod3$ and $F''_2/2=1/2$. If $s(0)=0$, the old square contribution does vanish in the total because $\sum_{b\bmod p^2}^*s_2(b)=(a_p(a_p-2)-(p-1))s(0)$. Indeed the unit sum at depth one is $(a_p-2)s(0)$ and the Hecke trace gives the next sum. This cancellation need not hold on individual discs.
* For centered $t,z$, negating $b,t,z$ preserves all symbol values and $\eta$. Both $S_{1,d}$ and $D_d$ change sign, as does $1/b$. Both $S_{2,d}$ and $b^{-2}$ are even. Thus the paired contribution doubles. With arbitrary digits the same conclusion for the complete expression follows by reflection of the integral. One can double the contributions for $0<b<p^d/2$.
* More explicitly, replacing $a$ by $a+k p^{d+1}$ changes $S_{1,d+1}(a)$ modulo $p$ by $-k(a_p s_{d+1}(a)-s_d(a))$, by translating the inner digit. This correction is essential when reducing a negative child to its least representative. Replacing an outer digit $t$ by $t+kp$ changes $X_d$ by $kp\,m_{d+1}(a)$ and leaves $Y_d\bmod p$ unchanged. The change in $Z_d$ is $-k\,m_{d+1}(a)\bmod p$ by $\alpha\equiv a_p\bmod p$. The two changes cancel in (1). Parent lift invariance also follows directly from equality to the integral on that disc.

For a concrete counterexample to either proposed weighted cancellation, on 709a1 at 7 the paired contributions to $c_2$ in the order constant, first new, first old, nested, square new, square old are $(336,154,49,294,294,0)$ modulo 343 with standard digits. Each of the last two nonzero terms matters. Centering gives $(336,301,0,196,294,0)$, with the same total 98. See [the GP receipts](results.json).

## How to obtain the nested term from Hecke rows

Use the same [first-moment rows](../arbitrary_rank_reduction/proof.md) as at two digits. Decompose the path to $a/p^{d+1}$ by continued fractions into edges $gD_0$, where $D_0=\{\infty\to0\}$ and $g\in\mathrm{SL}_2(\mathbf Z)$. Write $g=Gv$ with $v$ the stored bottom-row coset representative and
$G=\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)\in\Gamma_0(N)$. Put $\gamma_t x=(x+t)/p$, $\gamma_\infty x=px$ and let $B_u$ denote the plus symbol on $\gamma_u vD_0$. For each finite $t$ the label is
$$
u=\frac{B+tD}{A+tC}\quad\text{in }\mathbf P^1(\mathbf F_p).
$$
Indeed for finite $u$ the upper right entry of $\gamma_tG\gamma_u^{-1}$ is $(B+tD-u(A+tC))/p$, and the lower left entry is $pC$. At the pole the first column is $((A+tC)/p,C)^{\mathsf T}$. Both matrices are in $\Gamma_0(N)$, so the symbols agree.

Store $V=\sum_u B_u$ including infinity, $J=\sum_{u<p}u B_u$, and $H_x=\sum_{u<p,\,u\ne x} B_u/(u-x)$ modulo $p$. The translated first moment on the edge is
$$
\sum_{t<p}t\,s(\gamma_t gD_0)\equiv
\begin{cases}
(AJ-B(V-B_\infty))/D,& C=0\bmod p,\\
-(A/C)(V-B_{D/C})-H_{D/C}/C^2,& C\ne0\bmod p.
\end{cases}
$$
This follows by solving for $t$. In the second case $t=-A/C-1/(C^2(u-D/C))$ for finite $u\ne D/C$, and $t=-A/C$ at infinity. Sum over the edges to get $S_{1,d+1}(a)\bmod p$.

The prototype visits $p$ depth-three children of each retained depth-two parent. Each path yields the ordinary symbol exactly and its translated first moment modulo $p$. Accumulate $S_{1,2}$ with the actual integer digit $t$ to two digits, $S_{2,2}$ to one digit and $D_2$ to one digit. In particular there is no invalid lift of a mod-$p$ row permutation to mod $p^2$. For a fixed degree, after setup this takes $O(p^3\log p)$ edge operations, with no enumeration of all depth-four units. The simple prime-level setup uses $N+1$ rows, $O(Np)$ symbol evaluations and storage, and $O(Np^2)$ arithmetic for the tables $H_x$.

## Raw moments and self-tests

Let $M_j=\int\eta^j\,d\mu_0^{\rm conn}$. Define signed first-kind numbers $s(r,j)$ by $y^{\underline r}=\sum_j s(r,j)y^j$ and second-kind numbers $S(j,i)$ by $y^j=\sum_i S(j,i)y^{\underline i}$. Multiplying by $y-r$ or $y$ gives their respective triangular recurrences. Integration gives the exact identities in $\mathbf Q_p$
$$
c_\infty r!c_r=\sum_{j=0}^r s(r,j)M_j,\qquad
M_j=c_\infty\sum_{i=0}^j S(j,i)i!\,c_i .
$$
Here $M_0=c_\infty c_0$ and $2c_\infty c_2=M_2-M_1$. Through degree $r<p$ these are inverse changes of coordinates modulo $p^3$. Therefore
$$
M_0=\cdots=M_{r-1}=0\pmod{p^3}
\iff c_0=\cdots=c_{r-1}=0\pmod{p^3},
$$
and then $M_r\equiv c_\infty r!c_r\bmod p^3$. Exact order at least $r$ implies the corresponding exact vanishings. No rank assumption is used to set any lower entry to zero. The raw path applies (2) to $y^j$ with derivative $jy^{j-1}$, zero at $j=0$. It sums all depth-three discs without pairing.

At $r\ge p$ the numerator needs $3+v_p(r!)$ digits in general. For example the integral atomic measure on logarithm coordinates with transform $p^2 T^r$ has masses $p^2(-1)^{r-i}\binom ri$ at $i=0,\ldots,r$. All its lower moments vanish, $M_r=p^2 r!$ in connected normalization, yet the connected coefficient is $p^2$. Precision three on these raw moments loses that coefficient.

These polynomial and measure arguments have no external preprint dependency. The analytic comparison and its assumptions are separate in the [benchmark report](README.md).
