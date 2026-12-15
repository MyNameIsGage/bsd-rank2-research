# Mathematical specification and audit notes

## Two precisions, one coefficient engine

Let $s(a/m)$ be the even plus symbol from infinity in units of the connected Néron period, $c_\infty$ the real component count, $p$ odd and good ordinary, and $\alpha$ the unit root of $X^2-a_pX+p$. Only $p$-integral symbols are used. For a unit $a$ put
$$
s_d(a)=s(a/p^d),\quad w_d(a)=\alpha^{-d}s_d(a)-\alpha^{-d-1}s_{d-1}(a),
\quad H_d(a)=\sum_{t=0}^{p-1}t\,s_{d+1}(a+p^dt)\pmod p.
$$
The Hecke relation $\sum_t s_{d+1}(a+p^dt)=a_ps_d(a)-s_{d-1}(a)$ gives additive masses $w_d$ by the unit root equation. Divide the resulting measure by $c_\infty$ for full-period coefficients. All integration denominators are powers of $p$, hence coprime to $N$.

Write $k=2,3$, $m=\lfloor\log_p r\rfloor$ (zero for $r=0$), $h=p^m$, $d=m+2$, $n=m+k$. Let $y=\log_p(b)/\log_p(1+p)$. The program solves $b^{p-1}=(1+p)^{(p-1)y}\bmod p^{n+1}$ digit by digit. For each $0\le j\le r$, the polynomial
$$
\binom{y+hX}j=f_j+g_j X+e_j X^2+\cdots
$$
has integral coefficients for $y\in\mathbf Z_p$. Indeed Vandermonde reduces this to $\binom{hX}i$ for $1\le i\le j$, whose product expansion uses only $h/i$ and $h/l$ for $1\le l<i$, all integral. Thus the weights freeze modulo $p^k$ at depth $n+1$, and increments divisible by $p$ in the scaled variable need only the first $k$ terms. The implementation builds falling factorials and divides after scaling.

At two digits the connected contribution of $b+p^d\mathbf Z_p$ is
$$
w_d(b) f_j + p\,b^{-1}\alpha^{-d-1}H_d(b)g_j.
$$
At three digits write $a_t=b+p^dt$, $U=p/\log_p(1+p)$, $X_i=\sum_t t^i w_{d+1}(a_t)$, $D=\sum_t H_{d+1}(a_t)$. The contribution is
$$
w_d(b) f_j+
b^{-1}\big(pU X_1+p^2\alpha^{-d-2}D\big)g_j+
p^2 b^{-2}X_2 e_j.
$$
Indeed the scaled log increment on $b+p^d(t+pz)$ is $pUt/b+p^2z/b\bmod p^3$. Higher log terms have valuation at least $2d-1-m\ge3$ after scaling, using $v_p(i)\le i-2$ for $i\ge2$. The old symbol of the innermost first moment drops out because $\sum z=0\bmod p$. Keeping the two outer sums as actual masses retains their old-symbol terms, including the square at 3. Here $U=1+p/2\bmod p^2$ for $p\ge5$ and $U=4\bmod9$ at 3. Reflect the complete parent and double its contribution. No separate centering or negative-child lift is needed.

### Independent raw powers

The second pass visits every unit at depth $n$, with no pairing. On a disc it applies the functional
$$
J_a(P)=w_n(a)P(y_a)+p^{n-1}\big(\alpha^{-n-1}H_n(a)/a\bmod p\big)P'(y_a)
$$
to powers of $y$. For any choice of integer representatives of the displayed mass modulo $p^k$ and bracket modulo $p$, its value on each binomial through degree $r$ is correct modulo $p^k$. The scaled log increment is $p^{k-1}z/a\bmod p^k$ and its square vanishes. The scaled first derivative is integral. This proves the assertion also at $r\ge p$.

All monomials use the **same** representatives. Write $\widehat M_i=\sum_a J_a(y^i)$ and keep these values modulo $p^{k+v_p(r!)}$. The signed Stirling relation computes
$$
c_j=\frac{\sum_i s(j,i)\widehat M_i}{c_\infty j!}\bmod p^k.
$$
This division is valid by linearity over the rationals before reduction and the proved binomial accuracy of $J_a$. Extra digits are for this common functional only. They do not assert higher precision of the actual moments. Conversely, modulo $p^k$ check $\widehat M_j=c_\infty\sum_i S(j,i)i!c_i$ using second-kind numbers. Both lower vectors are tested separately since the triangular map need not be invertible at $r\ge p$.

## General-level exact rows

[PARI msfromell](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell) supplies the connected-period plus symbol. Store one visited Farey edge $v$ per projective class of bottom rows. Over each $\ell^e\Vert N$ use $d/c$ if $c$ is a unit, else $c/d$ with a separate tag. Primitivity ensures the other entry is a unit. Agreement in these charts is equivalent to proportionality by a unit at every prime power, hence to $gv^{-1}\in\Gamma_0(N)$ by CRT. Intermediate edge endpoints can have arbitrary denominators. This route imposes no squarefree assumption.

For finite $t$ use $\gamma_t x=(x+t)/p$, and $\gamma_\infty x=px$. On the oriented edge from infinity to zero let $B_u$ be its symbol after $v$ then $\gamma_u$. GP evaluates both signs of every path, checks rational equality, checks $\sum_u B_u=a_p s(v)$ and checks denominators before reduction. Write $gv^{-1}=(A,B;C,D)$ in row order. The translated label is $(B+tD)/(A+tC)$ over the projective line modulo $p$, since $\gamma_tgv^{-1}\gamma_u^{-1}\in\Gamma_0(N)$ for that label. Its inverse for $C\ne0$ is $-A/C-1/(C^2(u-D/C))$. This gives the cached Cauchy sum over finite labels except $D/C$, with $-A/C$ at infinity. If $C=0$, use $(Au-B)/D$ directly. Sum edge contributions along the continued fraction to get $H_n$. The direct control constructs the plus space separately and enumerates all Teichmüller lifts times powers of $1+p$ at depth $n+1$.

## Fricke path and rounding

For squarefree $N$, all requested cusps $a/M$ have $\gcd(M,N)=1$. Put $u=(Na)^{-1}\bmod M$ and $\delta=2\pi/(M\sqrt N)$. For $M=1$ take $u=0$. Splitting at $a/M+i/(M\sqrt N)$ gives
$$
\Omega^+ s(a/M)=F(a)+w(E)F(u),\qquad
F(j)=\sum_{l\ge1}\frac{a_l}{l}e^{-l\delta}\cos(2\pi jl/M).
$$
The global sign $w(E)$ is the negative of the Fricke eigenvalue. The formula follows by the unitary-cusp transformation of [Wuthrich, §§2–4](https://arxiv.org/pdf/1608.06423). We bucket PARI's integer Fourier coefficients by residue before the cosine sums.

**Denominator.** Let $D$ be the least common multiple of the degree matrix from [ellisomat](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellisomat). The optimal quotient at squarefree conductor has Manin constant one by [Česnavičius](https://www.cambridge.org/core/journals/compositio-mathematica/article/abs/manin-constant-in-the-semistable-case/42D5D9E3E5F758E35C12E5FB5BA1781E). Compose its parametrization with a rational isogeny to the given curve of degree dividing $D$. On minimal Néron differentials the isogeny multiplier divides its degree, since both it and the dual have integral multipliers and their product is the degree. Each unitary cusp maps to rational torsion by Manin–Drinfeld and rationality of the cusp. Multiplying the path by the torsion order makes its integral a period up to the differential multiplier. Twice a period's real part is an integer multiple of $\Omega^+$. Hence the safe grid denominator is $2D\cdot\#E(\mathbf Q)_{\rm tors}$. The implementation checks it is prime to $p$. The $D$ factor matters, for instance the symbol at 0 on 11a3 is $1/25$ with torsion order 5.

**Real period.** Use $t=4x$, $P(t)=t^3+b_2t^2+8b_4t+16b_6$, and largest root $e$. The period is $2\int_e^\infty dt/\sqrt{P(t)}$. Put $A=3e+b_2$, $B=P'(e)$. Substituting $t=e+v^2$ and then $v-\sqrt B/v$ gives
$$
\Omega^+=2\pi/\operatorname{AGM}(B^{1/4},\sqrt{A+2\sqrt B}/2).
$$
[fricke.py](fricke.py) brackets the root by bisection past the last turning point for positive discriminant, or across the sole real root otherwise. Integer square roots round the lower and upper endpoints outwards. Both means are increasing in both inputs. Iterate the lower endpoint pair with both means rounded down and the upper pair with both rounded up. At every step the smaller lower iterate and larger upper iterate bracket the AGM. Taking the reciprocal reverses these bounds.

**Error check.** Use scale $S=2^{104}$ and $T=4M(\lfloor\sqrt N\rfloor+1)$. Machin's identity with alternating bounds encloses $\pi$ within one scale unit. The Euler factors and Hasse give $|a_l|\le d(l)\sqrt l\le2l$. The tail of one sum is at most $2e^{-T\delta}/\delta<2T/2^{36}$. All trigonometric arguments are reduced to $[0,\pi]$, and $0<\delta<2$. Forming each argument costs at most four scale units. The Taylor recurrence floors each positive term once. A local error propagates by factors at most $4/j$ at step $j$, so its total amplification is at most $e^4$. Seventy steps cost less than $2^{13}$ units per function, including argument and truncation errors. Stopping on a zero fixed-point term is equivalent to continuing with zeros. The checked decay ratio is in $(0,1)$, so the error in its $l$th power is at most $l(2^{13}+1)$ units. Summing with $|a_l/l|\le2$, the cosine errors, the bucket floors and the final division gives less than $2^{20}(T+1)^2/S$ per series. The program requires the period interval, both series errors and the residual to fit strictly within half a grid step. Only then are Hecke and evenness identities tested as integer equalities.

## Sha conclusion

Under the certificate hypotheses an auxiliary multiplicative prime with discriminant exponent prime to $p$ gives a transvection by Tate uniformization. A nonsquare Frobenius discriminant at a good auxiliary prime rules out a common invariant line. Two conjugate transvections with distinct fixed lines generate $\mathrm{SL}_2(\mathbf F_p)$ by elementary row operations, and the cyclotomic determinant gives the full image. The auxiliary Frobenius search stops at 5000. Failure to find a witness does not disprove surjectivity.

Use [Stein–Wuthrich, Theorem 6.1, Proposition 7.2 and Theorem 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf) and [Kato, Theorem 17.4](https://www.numdam.org/article/AST_2004__295__117_0.pdf). At a good ordinary prime $p\ge5$ this image lifts and the algebraic characteristic series divides the analytic series integrally. Its order is at least the rank $r$. Nonzero $c_r$ forces both orders to equal $r$, giving finiteness and the algebraic leading-term valuation. With $\epsilon=(1-\alpha^{-1})^2$ and $R_\gamma=\operatorname{Reg}_p/\log_p(1+p)^r$, the upper bound on $v_p(\#\mathrm{Sha}[p^\infty])$ is
$$
v_p(c_r)-v_p(\epsilon)-v_p(R_\gamma)-v_p(\mathrm{Tam}_{\rm fin})+2v_p(\#E(\mathbf Q)_{\rm tors}).
$$
The CLI uses [ellrank and ellsaturation](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellsaturation) at bound $\max(16,p+1)$, and checks [ellpadicregulator](https://pari.math.u-bordeaux.fr/dochtml/html/Elliptic_curves.html#ellpadicregulator) against the projected height determinant at two precisions. A prime-to-$p$ index leaves the regulator valuation unchanged. The independent numerical prediction multiplies the algebraic factors by the rounded real BSD quotient $L^{(r)}(1)/(r!\,\mathrm{ellbsd}(E)\det H_\infty)$ when it is within $10^{-30}$ of a positive integer square. Its agreement alone supplies no Sha bound. Certificates rely on the cited theorems and PARI arithmetic and are intended for replay and independent audit.
