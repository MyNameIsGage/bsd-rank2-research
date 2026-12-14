# Arithmetic certificate for 234446a1 at 157

For the ordinary, trivial-character series with the full real period, $\gamma=1+p$, $T=[\gamma]-1$ and $c_j=[T^j]L_p(E,T)$, **$v_{157}(c_4)=1$ suffices to prove $\Sha(E/\mathbf Q)[157^\infty]=0$**. The analytic computation supplies this input separately. The [arithmetic script](arithmetic.gp) reads no modular symbols or $L$-values. Run `gp -q -f -s 128M arithmetic.gp` here to reproduce the [receipt](arithmetic.txt) with PARI/GP 2.19.1.

## Curve and Galois image

For $E:y^2+xy=x^3-x^2-79x+289$ the minimal discriminant is $2^2\cdot117223$, the conductor is $2\cdot117223$, and the bad traces are $-1,1$ with Tamagawa numbers $2,1$, respectively. Thus $E$ is semistable. At $p=157$, $a_p=9$ and $\#E(\mathbf F_p)=149$, so reduction is good ordinary and nonanomalous.

At $117223$ the Tate parameter has valuation one. Its $p$th root generates ramification of degree $p$ over the maximal unramified extension, which already contains $\mu_p$. Thus inertia on $E[p]$ contains a transvection. At 11 the Frobenius polynomial $X^2+6X+11$ has discriminant $-8$ nonsquare modulo 157. This Frobenius moves the fixed line of the transvection. Using the two lines as axes, powers of the transvection and of its conjugate give every upper and lower elementary matrix. They generate $\mathrm{SL}_2(\mathbf F_p)$, and the cyclotomic determinant gives all of $\mathrm{GL}_2(\mathbf F_p)$.

There is also a check on the period lattice. [Mazur, Theorem 4](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf#page=3) gives residual surjectivity for every prime $r\ge11$ on a semistable curve over $\mathbf Q$. For $r=2,3,5,7$ the Frobenius polynomials at $3,5,3,5$ respectively are irreducible modulo $r$. Hence no rational isogeny of prime degree exists, and rational torsion is trivial. Any isogeny of minimal degree to a different curve in this class would have a kernel containing a stable line or all of $E[r]$ for some prime $r$. The latter allows factoring out $[r]$, contradicting minimality. So $E$ is optimal. Its Manin constant is $\pm1$ by [Česnavičius, Theorem 1.2](https://arxiv.org/pdf/1703.02951#page=2). Squarefree level gives rational cusps, whose differences map to torsion by Manin–Drinfeld, hence to zero here. The period lattice is rectangular since $\Delta>0$, giving integral connected-period plus symbols and $\Omega_E=2\Omega^+$. See also [Wuthrich, §2](https://arxiv.org/pdf/1608.06423#page=4). These arguments use no individual printed symbol values.

## Rank and index

Use $P=((6,-1),(4,3),(5,-2),(8,7))$. For $q=1429,1867,1901,2467$, put $m_q=\#E(\mathbf F_q)$, with $v_p(m_q)=1$. The map $Q\mapsto[m_q/p]\bar Q$ kills $pE(\mathbf Q)$. Taking $[m_q/p]\bar P_1$ as generator in each image gives the rows
$$
\begin{pmatrix}
1&144&5&139\\
1&24&153&37\\
1&51&53&72\\
1&7&14&77
\end{pmatrix},\qquad \det\equiv92\pmod{157}.
$$
The script checks every multiplication. Thus the points are independent modulo $p$, and therefore independent over $\mathbf Z$ by torsion-freeness. Once rank four is known they have index prime to $p$. The regulator scales by the square of this index, so its valuation requires no other saturation. The exact unit comparison below uses the displayed points. The descent bounds $[4,4]$ are an extra check.

## Two-digit regulator from rational coordinates

Write $L=\log_p(1+p)$, $M=\mathrm{lcm}(149,2)=298$ and $W=[M]Q$. Then $W$ is formal at $p$ and in every bad identity component. For $x(W)=a/d^2$ in lowest terms, the normalized quadratic height is $2\log_p(d/\sigma(W))/(M^2L)$ by [Stein–Wuthrich (4.1)](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=14) and [§4.4](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=18).

Take the integral parameter $u=x^{-1/2}\sim -x/y$ at infinity. Then $\omega=w\,du$ with
$$
w=F^{-1/2},\qquad F=1-3u^2/4-79u^4+289u^6.
$$
By [Mazur–Stein–Tate, Theorem 1.3](https://www.wstein.org/papers/pheight/pheight.pdf#page=4), the canonical odd integral sigma function satisfies $d((d\sigma/\omega)/\sigma)=-(u^{-2}+s)\omega$. The coefficient of $u^{p-1}du$ in this derivative is divisible by $p$. Through degree $p+1$, $w\equiv F^{(p-1)/2}\bmod p$ since $F^{-p/2}\equiv1+O(u^{2p})\pmod p$. Thus
$$
s\equiv-\frac{[u^{p+1}]w}{[u^{p-1}]w}\equiv-22/9\equiv15\pmod p.
$$
Writing $w=1+h u^2+\cdots$, $\sigma=u+b u^3+\cdots$ in the equation gives $2b-h=-s-h$. Consequently $\sigma^2/u^2=1-su^2+O(u^4)$. Since $u(W)^2=d^2/a\in p^2\mathbf Z_p$,
$$
H(Q)\equiv\frac{\log_p(a)+s\,d^2/a}{M^2 L}\pmod{p^2}.
$$
For $z=a^{p-1}-1$ the script computes $\log_p(a)\equiv(z-z^2/2)/(p-1)$ and $L\equiv p-p^2/2$ modulo $p^3$. Use Gram entries $(H(P_i+P_j)-H(P_i)-H(P_j))/2$. Taking the integer determinant of representatives gives
$$
R_\gamma(P)=\operatorname{Reg}_p(P)/L^4\equiv19939=127p\pmod{p^2}.
$$
All Gram entries agree with PARI's [ordinary projection](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadics2) at precisions 9 and 14, as does the determinant with [ellpadicregulator](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Elliptic_curves.html#ellpadicregulator). Controls at 7 and 11 give determinants 42 and 104 modulo their respective prime squares.

The unit root of $X^2-9X+157$ is $\alpha\equiv19163\bmod p^2$. Thus $\varepsilon_p=(1-\alpha^{-1})^2\equiv19525$ is a unit and $2\varepsilon_pR_\gamma(P)\equiv5338=34p\bmod p^2$. Here 2 is the finite Tamagawa product.

## Deduction from the analytic coefficient

[Stein–Wuthrich, Proposition 7.2 and Theorem 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22) lift surjectivity to $\mathrm{GL}_2(\mathbf Z_p)$ and give $L_p(E,T)=f_E(T)g(T)$ with **integral** $g$ for the ordinary cyclotomic Selmer characteristic series $f_E$. In [Kato, Theorem 17.4(1),(3) and §17.5](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=158), the lattice is $T_pE(-1)$. The Néron differential and primitive signed period generators provide the good choices, with the factor 2 in the real period a $p$-unit. The cyclotomic determinant implies that over $\mathbf Q(\mu_{p^\infty})$ the image is $\mathrm{SL}_2(\mathbf Z_p)$, unchanged by the twist, as required by [Kato (12.5.2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf#page=107).

By [Stein–Wuthrich, Theorem 6.1](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=20), if $c_4\ne0$ then
$$
4\le\operatorname{rank} E(\mathbf Q)\le\operatorname{ord}_T f_E
\le\operatorname{ord}_T L_p\le4.
$$
This proves exact vanishing of $c_0,\ldots,c_3$ independently of their finite residue checks. Equality gives finite $p$-primary Sha and the leading-term valuation formula. For a free basis the regulator differs from $R_\gamma(P)$ by a $p$-unit. Thus
$$
v_p([T^4]f_E)=v_p\left(\varepsilon_p R_\gamma(P)
\frac{\operatorname{Tam}(E)\,\#\Sha(E/\mathbf Q)[p^\infty]}{\#E(\mathbf Q)_{\rm tors}^2}\right).
$$
Now $c_4=([T^4]f_E)g(0)$ with $g(0)$ integral. Using the analytic input $v_p(c_4)=1$ gives
$$
1=v_p(c_4)=1+v_p(\#\Sha(E/\mathbf Q)[p^\infty])+v_p(g(0)).
$$
Both remaining valuations are nonnegative, forcing trivial $157$-primary Sha. The proof uses only the valuation of the analytic coefficient. Agreement of its unit digit with the displayed product is a separate normalization check.
