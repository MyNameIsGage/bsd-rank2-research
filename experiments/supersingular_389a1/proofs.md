# Signed normalization, Sha bound and the last digit

Use $E=[0,1,1,-2,0]$, $N=389$, $p=107$, the trivial Teichmüller branch, $\gamma=1+p$, $T=[\gamma]-1$ and $\Lambda=\mathbf Z_p[[T]]$. Write $\Omega_0$ for the least positive real period of the minimal differential. All unqualified coefficients below use Pollack's full real period.

## 1. Arithmetic and scale

The exact outputs are in [layers.txt](layers.txt) and [audit.txt](audit.txt). PARI finds rank bounds $[2,2]$, trivial rational torsion, Tamagawa product 1, isogeny class size one, root number $+1$, $\Delta=389$, $v_{389}(j)=-1$ and $a_{107}=0$.

**Image proof.** Frobenius at 2 has polynomial $X^2+2X+2$, whose discriminant $-4$ is a nonsquare modulo 107. Thus the residual image fixes no line. At 389 the Tate parameter has valuation 1. Over the maximal unramified extension the multiplicative reduction splits, the $p$-power roots of unity are present and adjoining a $p^m$-th root of the parameter has degree $p^m$ by valuation. Inertia therefore contains the entire upper unipotent group on the Tate module in a suitable basis. Conjugate it by Frobenius at 2. The two fixed primitive lines are transverse modulo $p$ and give a basis over $\mathbf Z_p$. In that basis we have both elementary unipotent groups with all parameters. They generate $\mathrm{SL}_2(\mathbf Z_p)$ by row reduction. The cyclotomic determinant is onto, giving $\mathrm{GL}_2(\mathbf Z_p)$ and exactly $\mathrm{SL}_2(\mathbf Z_p)$ over $\mathbf Q(\mu_{p^\infty})$. This verifies [Kato, Thm 12.5(4), (12.5.2)](https://www.numdam.org/article/AST_2004__295__117_0.pdf). Good reduction excludes (12.5.1).

**Scale proof.** The unique curve in the class is optimal. Its Manin constant has absolute value 1 by [Česnavičius, Thm 1.2](https://www.imo.universite-paris-saclay.fr/~kestutis.cesnavicius/Manin-semistable.pdf). Every cusp at prime level is rational and maps to zero under the parametrization based at infinity, by Manin–Drinfeld and trivial torsion. The period lattice is rectangular since $\Delta>0$. Thus the real parts of path integrals of $2\pi i f(z)\,dz$ between cusps, divided by $\Omega_0$, are integral. Their gcd is 1 because the optimal quotient has connected kernel, hence maps integral homology onto that of $E$, and Manin paths generate relative homology.

In the 65-dimensional symbol space, the exact joint equations $(T_2+2)v=0$, $(\mathrm{star}-1)v=0$ have rank 64. The PARI vector satisfies them and all 390 Manin values have content 1, so the only ambiguity is sign. For the positive quadratic discriminant 5 the exact symbol sum is $+8$. The corresponding sum for real integrals is $\sqrt5 L(E_5,1)/\Omega_0$ by the quadratic Gauss sum, using paths from infinity. This is positive. Indeed $E_5$ has sign $+1$ and conductor 9725, so Mellin splitting gives

$$
L(E_5,1)=2\sum_{n\ge1}a_n(E_5)q^n/n,\qquad q=e^{-2\pi/\sqrt{9725}}.
$$

With $x_l=6.28/99$, $x_u=(44/7)/98$, use $1-x_u<q<1-x_l+x_l^2/2=:u$. The first 150 terms, bounded in the unfavorable direction according to sign, less $4u^{151}/(1-u)$ give a lower bound greater than 8. The Hecke bound $|a_n|\le d(n)\sqrt n$ and elementary divisor pairing $d(n)\le2\sqrt n$ suffice. This argument fixes the sign without relying on rounding a floating ratio.

Consequently $s(x)=\mathrm{mseval}(M,S,[\infty,x])$ is the connected-period symbol. [Pollack §5.2.1](https://rpollack9974.github.io/web/Papers/On_the_padic_Lfunction_of_a_modular_form_at_a_ss_prime.pdf) uses $\Omega_E^+=2\Omega_0$ here, so $\lambda(x)=s(x)/2$. Both are 107-integral. The extra factor of two is absent for the connected real locus of 11a1.

## 2. Leading terms and finite layers

**Published inputs.** In [Pollack, Lemma 4.1, Theorems 5.1, 5.6 and 5.13](https://rpollack9974.github.io/web/Papers/On_the_padic_Lfunction_of_a_modular_form_at_a_ss_prime.pdf), put $\alpha^2=-p$, $\beta=-\alpha$, $P_i=\Phi_{p^i}(1+T)$. Then

$$
G^+=\frac{L_\alpha+L_\beta}{2},\quad G^-=\frac{L_\alpha-L_\beta}{2\alpha},
\quad L_\alpha=G^++\alpha G^-,\qquad L_p^\pm=G^\pm/\log_p^\pm\in\Lambda,
$$

$$
\log_p^+=p^{-1}\prod_{i\ge1,\ i\ {\rm even}}P_i/p,\qquad
\log_p^-=p^{-1}\prod_{i\ge1,\ i\ {\rm odd}}P_i/p.
$$

Both logs have constant $1/p$. Neither root gives a bounded ordinary measure. The distribution on $a+p^m\mathbf Z_p$ is $\alpha^{-m}\lambda(a/p^m)-\alpha^{-m-1}\lambda(a/p^{m-1})$. At the trivial character the Euler factor $(1-1/\alpha)^2$ gives $c_0^+=(p-1)\lambda(0)$ and $c_0^-=2\lambda(0)$. Both vanish since $s(0)=0$ exactly. The signed functional equations have the form $L(T)=(1+T)^b L((1+T)^{-1}-1)$ since the global root number is $+1$. Comparing linear terms gives $2c_1=bc_0$, hence exact vanishing for both signs.

**Finite-layer lemma.** Write $\omega_n=(1+T)^{p^n}-1$, $j_n(a)=\log_\gamma\langle a\rangle\bmod p^n$ in $[0,p^n)$ and

$$
\theta_n=\sum_{a\bmod p^{n+1}}^{*}\lambda(a/p^{n+1})(1+T)^{j_n(a)}.
$$

Let $D_n^+$ and $D_n^-$ be products of the $P_i$ for even and odd $1\le i\le n$ respectively, without a factor $T$. For $n\ge1$,

$$
\theta_{2k+1}\equiv(-1)^{k+1}D_{2k+1}^+ L_p^+\pmod{\omega_{2k+1}},\qquad
\theta_{2k}\equiv(-1)^{k+1}D_{2k}^- L_p^-\pmod{\omega_{2k}}.
$$

At each $T=\zeta-1$, $\zeta^{p^n}=1$, summing the distribution gives $\alpha^{-n-1}\theta_n-\alpha^{-n-2}P_n\theta_{n-1}$. Take the even part in $\alpha$ for odd $n$, or the odd part divided by $\alpha$ for even $n$. The second term disappears. In either case the remaining scalar is $(-p)^{-k-1}$ and the surviving log is $p^{-k-1}D_n^\pm$ since subsequent normalized factors equal 1. Weierstrass division in $\Lambda$ gives the congruence from the $p^n$ distinct roots. This avoids dividing arbitrary unbounded distributions in $\Lambda$.

Let $S_{n,i}=[T^i]2\theta_n$. Through degree two, $\omega_n$ has coefficients divisible by $p^n$. Since $D_n^\pm(0)=p^{\lfloor n/2\rfloor}$ for the indicated parity, exact vanishing of $c_0,c_1$ yields

$$
c_2^{\mathrm{sign}(n)}\equiv
\frac{(-1)^{1+\lfloor n/2\rfloor} S_{n,2}}{2p^{\lfloor n/2\rfloor}}
\pmod {p^{\lceil n/2\rceil}} .
$$

In particular $\theta_2$ requires the raw moment modulo $p^2$ for **one** minus digit. For rank-zero controls use series division by the whole $D_n^\pm$. The quotient error is a multiple of $\omega_n/D_n^\pm=T D_n^\mp$, giving the same precision through degree two.

## 3. A signed upper bound for the full primary group

Fix either sign with $c_2\ne0$. Let $X$ be the corresponding cyclotomic signed Selmer dual on the trivial branch. [Sprung, Remark 6.16 and Theorems 7.14, 7.16](https://arxiv.org/pdf/0903.3419) (published [JNT 132](https://doi.org/10.1016/j.jnt.2011.11.003)) pairs Pollack $(+,-)$ with Sprung $(\sharp,\flat)$ and Kobayashi $(-,+)$. Kato's theorem and surjectivity give integral torsion divisibility $f=\mathrm{char}_\Lambda X\mid L_p^\pm$ for a generator $f$. The exceptional sharp factor for nontrivial tame characters does not apply. [Wan, Theorem 1.4 in this author version](https://archive.ymsc.tsinghua.edu.cn/pacm_download/253/8637-combined.pdf) states equality for squarefree conductor and $a_p=0$. The proof below uses only the published divisibility. It does not require Wan's manuscript or a conjectural $p$-adic BSD formula.

[Kim, Theorem 1.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7AD9B7AB53A73F23F8E78F78488FA75C/S1446788713000165a.pdf/plusminus_selmer_groups_for_supersingular_primes.pdf) excludes finite nonzero submodules of $X$. The extra splitting and total ramification conditions hold over $\mathbf Q$ in the cyclotomic tower. At level zero the signed conditions are the usual conditions. [Iovita–Pollack, Theorem 6.8](https://rpollack9974.github.io/web/Papers/Iwasawa_theory_of_elliptic_curves_at_ss_primes_over_number_fields.pdf) gives injective control with finite cokernel, following Kobayashi Theorem 9.3. Thus there are surjections

$$
X/TX\twoheadrightarrow\mathrm{Sel}_{p^\infty}(E/\mathbf Q)^\vee
\twoheadrightarrow\mathbf Z_p^2.
$$

The first kernel is finite. The second is $\mathrm{Sha}(E/\mathbf Q)[p^\infty]^\vee$ by Kummer.

**Determinant lemma.** Over the two-dimensional regular local ring $\Lambda$, absence of finite submodules gives depth at least one (no socle). Auslander–Buchsbaum and torsion give a presentation by a square matrix between free modules with determinant $f$ up to a unit. Over $\mathbf Z_p$, put the constant matrix in Smith form, lifting the constant basis changes to $\Lambda$. There are at least two zero diagonal entries by the surjections. There are at most two because each zero row contributes a factor of $T$ to the determinant and $f\mid L$ with $\operatorname{ord}_T L=2$. The coefficient $[T^2]f$ is divisible by the product of all nonzero Smith entries, since the two zero rows must each supply a linear term. This product measures the torsion of $X/TX$. Both surjections preserve rank two and have finite kernels, so

$$
v_p\#\mathrm{Sha}(E/\mathbf Q)[p^\infty]
\ \le\ \mathrm{length}_{\mathbf Z_p}((X/TX)_{\rm tors})
\ \le\ v_p([T^2]f)\ \le\ v_p(c_2).
$$

This proves finiteness before using the [Cassels–Tate pairing](https://virtualmath1.stanford.edu/~conrad/BSDseminar/refs/PoonenStoll.pdf). Its restriction to the finite primary part is perfect alternating, hence the left side is even. A single nonzero residue **modulo $p^2$** suffices, even with valuation one. A zero residue modulo $p^2$ is inconclusive. This is a sufficient test, not a converse.

For a unit, exact lower-term vanishing makes $(\mu,\lambda)=(0,2)$ on the analytic side. Divisibility and the two zero rows give $(f)=(T^2)$. The structure theorem gives $X$ finitely generated of $\mathbf Z_p$-rank two with at most finite $\mathbf Z_p$-torsion, excluded by Kim. The surjection $X\to\mathbf Z_p^2$ is now an isomorphism, so $TX=0$. This applies separately to both signs at 107. No assertion about the entire global Sha group follows.
