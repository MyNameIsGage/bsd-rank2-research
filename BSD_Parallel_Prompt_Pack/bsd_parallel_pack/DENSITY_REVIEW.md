# A residue-surjectivity criterion for 389a1

This independent, preliminary reconstruction uses the hypotheses in the handoff. The local blackboard and its computations have not been verified here. The result is a conditional criterion. A BSD solution would require further arithmetic input, including the independent density bound identified below.

## Selmer groups and auxiliary primes

Fix an odd prime $q$. Write $E/\mathbf Q=389\mathrm{a}1$, $M=E[q]$, $K=\mathbf Q(M)$, $G=\operatorname{Gal}(K/\mathbf Q)$, and $\mathrm{Sha}=\mathrm{Sha}(E/\mathbf Q)$. Let $L_v\subset H^1(\mathbf Q_v,M)$ be the local Kummer image of $E(\mathbf Q_v)/qE(\mathbf Q_v)$. Write $\operatorname{Sel}_q(E)$ for the global cohomology classes lying in $L_v$ at every place. Fix a finite set $A$ of good primes away from $q$, and set

$$
C=\ker\!\left(\operatorname{Sel}_q(E)\longrightarrow\bigoplus_{\ell\in A}L_\ell\right),
\qquad d=\dim_{\mathbf F_q}C.
$$

Suppose the Mordell–Weil quotient $E(\mathbf Q)/qE(\mathbf Q)$ maps isomorphically onto the localization image of the entire Selmer group at $A$. Then each Selmer class can be adjusted by a unique Mordell–Weil class to vanish at $A$. The Kummer exact sequence therefore identifies $C$ with $\mathrm{Sha}[q]$. A sufficient check uses a basis $P,Q$ modulo $q$, two primes with $\dim L_\ell=1$ each, and an invertible evaluation matrix. At a good $\ell\ne q$, reduction identifies $L_\ell$ with $E(\mathbf F_\ell)/qE(\mathbf F_\ell)$. If the matrix uses projections of larger spaces, spanning the full Selmer localization image needs a separate argument.

## Density among primes splitting completely in $K$

Let $r\notin A$ be good, $r\ne q$, and split completely in $K$. Let $H^1_{A,r}$ impose $L_v$ outside $A\cup\{r\}$ and allow all local classes inside it. Define $\partial_r$ by localization followed by the quotient by $L_r$.

Under the Weil pairing and local Tate duality, each Kummer condition is its own annihilator. The dual of the structure relaxed only at $A$ is therefore strict at $A$ and Kummer elsewhere, with global group $C$. Comparing that primal structure with the one also relaxed at $r$, Poitou–Tate gives

$$
\operatorname{im}\partial_r=(\operatorname{loc}_r C)^\perp
\quad\text{in }H^1(\mathbf Q_r,M)/L_r.
$$

The quotient pairs perfectly with $L_r$. Both have dimension two since $M$ is locally trivial and $L_r=H^1_{\rm ur}(\mathbf Q_r,M)\cong M$. Thus surjectivity is equivalent to $\operatorname{loc}_r C=0$. See Mazur–Rubin, *Kolyvagin Systems*, Theorem 2.3.4(ii), and their application of it in [*Diophantine stability*, equation (9.18) and its proof](https://arxiv.org/pdf/1503.04642).

Write $G_K=\operatorname{Gal}(\overline{\mathbf Q}/K)$. The restrictions of $C$ to $G_K$ are continuous equivariant homomorphisms into $M$. Let $F_C$ be the fixed field of their common kernel. Equivariance gives normality over $\mathbf Q$, and finiteness of $C,M$ gives finite degree. At the primes under consideration the classes are unramified, so their localizations vanish precisely when their Frobenius values are all zero. This says exactly that $r$ splits completely in $F_C$. The Chebotarev splitting densities of $F_C$ and $K$ thus give **relative natural density $1/[F_C:K]$**.

## The threshold and the exact formula

Assume $M$ is irreducible over $\mathbf F_q[G]$ and restriction to $G_K$ is injective on $C$. If $C\ne0$, one nonzero restricted class has nonzero $G$-stable image, hence image $M$. Its kernel cuts out an extension of degree $q^2$ inside $F_C/K$. Consequently, relative lower density strictly greater than $q^{-2}$ forces $C=0$. Inflation–restriction gives the required injectivity if $H^1(G,M)=0$. A central scalar $\lambda I\in G$ with $\lambda\ne1$ suffices since it acts trivially on cohomology and multiplies it by $\lambda$.

If also $\operatorname{End}_G(M)=\mathbf F_q$, evaluate a basis of $C$ jointly. Its image is a submodule of $M^d$. This direct sum of simple modules is semisimple, so a proper image would be annihilated by a nonzero $G$-map $M^d\to M$. Its scalar coordinates would give a linear dependence among the restricted basis classes. Thus $\operatorname{Gal}(F_C/K)\cong M^d$ and the density equals $q^{-2d}$. For the corresponding evaluation field and the zero-localization count in a family of Selmer groups, see [Klagsbrun–Mazur–Rubin, *A Markov model for Selmer ranks in families of twists*, Propositions 9.3 and 9.4](https://arxiv.org/pdf/1303.6507).

**The missing input is an independent proof of the strict lower bound for each required $q$.** Computing the density from unknown $d$ supplies no such bound.

## Ray conditions and exceptional primes

For an additional finite Galois extension $R/\mathbf Q$ containing $K$, success among primes splitting completely in $R$ has relative density $1/[F_C:F_C\cap R]$, by counting primes split in $F_CR$. Within all $K$-split primes this subset contributes $1/[F_CR:K]$. A prescribed nonidentity Frobenius condition requires its own count in the compositum.

Suppose $\mathrm{Sha}[q]=0$ for every $q$ outside a finite set $S$ containing all untreated primes, including $2$. Then $\mathrm{Sha}[q^\infty]=0$ there. For each $p\in S$, use the classical Kummer local conditions at every place, verifying the rational Bloch–Kato comparison for $V_pE=T_pE\otimes\mathbf Q_p$, including at bad reduction. This identifies $H^1_f(\mathbf Q,V_pE)/(E(\mathbf Q)\otimes\mathbf Q_p)$ with $T_p\mathrm{Sha}\otimes\mathbf Q_p$. Rank two and a proved Selmer dimension two give zero quotient. Finite $\operatorname{Sel}_p(E)$ gives finite $\mathrm{Sha}[p]$, so the Pontryagin dual of $\mathrm{Sha}[p^\infty]$ is finitely generated over $\mathbf Z_p$. The zero quotient gives it rank zero, hence it is finite. The torsion group $\mathrm{Sha}$ is then a sum of finitely many finite primary groups. For the local comparison see Bloch–Kato, *L-functions and Tamagawa numbers of motives*, Example 3.11. For the good-reduction rank comparison see [Urban, *On the rank of Selmer groups for elliptic curves over Q*, Remark 2.3](https://www.math.columbia.edu/~urban/eurp/tifr.pdf).
