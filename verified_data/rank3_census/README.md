# RC-5: rank-3 p-adic regulator census beyond 5077a1 (good q ≤ 10⁵)

*Claude, 2026-12-11. Goal: find an exceptional prime ($v_q(R_\gamma)\ge1$) with $q>1000$, which is outside Stein–Wuthrich Thm 1.1's range ($q<1000$). No literature search was done for later work covering these pairs.*

## Result

**Three exceptional primes with q > 1000** turned up, all on the extension curves. Each was cross-verified in PARI ([`hits_verify_ext.log`](hits_verify_ext.log)):
- $v(R_\gamma)=1$ from `ellpadicregulator`, and the kernel agrees with PARI mod $q^2$;
- Cartier $e\equiv b_2-12\,$`ellpadics2`;
- Lemma 2.2 gives surjectivity, and the Euler factor is a unit.

| curve | level $N$ (squarefree) | $q$ | $a_q$ | $R_\gamma\bmod q^3$ | Tam | $\Delta$ | predicted $c_3$ if $\#\Sha[q]=1$ |
|---|---|---|---|---|---|---|---|
| 18562c1 | $2\cdot9281$ | **1553** | 26 | $1230q+1372q^2$ | 2 | > 0 | $556\,q\pmod{q^2}$ |
| 16811a1 | 16811 (prime) | **2909** | −16 | $573q+370q^2$ | 1 | < 0 | $2090\,q\pmod{q^2}$ |
| 18745a1 | $5\cdot23\cdot163$ | 21433 | 58 | $13957q+18973q^2$ | 4 | < 0 | $5039\,q\pmod{q^2}$ |

**Suggested first engine target.**
- **18562c1 at q = 1553** has the smallest $q$.
- **16811a1 at q = 2909** has the smallest (prime) level.
- At each hit, Prop 2.1 gives $v(\#\Sha[q^\infty])\le v(c_3)-1$, so the engine needs to show $c_3\not\equiv0\pmod{q^2}$.
- Since $v(R_\gamma)=1$, the basis is $q$-saturated: the Gram matrix is $q$-integral at non-anomalous $q$, and an index divisible by $q$ would force $v\ge2$.

**The four requested curves** (11197a1, 11642a1, 12279a1, 13766a1) have **no exceptional prime above 1000**. Their hits are all below 1000, inside SW's range, and all were PARI-verified ([`hits_verify_gen.log`](hits_verify_gen.log)):
- 11197a1: 7, 67;
- 12279a1: 7, 233, 241;
- 13766a1: 73, 757;
- 11642a1: none.

Two further hits on the extension curves are below 1000: 18097b1 at 43 and 18745a1 at 281.

## Census counts (good $5\le q\le10^5$; [`census_gen.log`](census_gen.log), [`census_ext.log`](census_ext.log), `census_<curve>.csv`)

| curve | ordinary non-anom. | anomalous | supersingular | exceptional | PARI fallbacks | time |
|---|---|---|---|---|---|---|
| 11197a1 | 9540 | 16 | 33 | 2 | 2 | 144 s |
| 11642a1 | 9544 | 16 | 29 | 0 | 9 | 120 s |
| 12279a1 | 9539 | 17 | 33 | 3 | 8 | 117 s |
| 13766a1 | 9539 | 20 | 30 | 2 | 8 | 148 s |
| 16811a1 | 9547 | 15 | 27 | 1 | 2 | 139 s |
| 18097b1 | 9539 | 14 | 36 | 1 | 3 | 145 s |
| 18562c1 | 9541 | 16 | 32 | 1 | 8 | 144 s |
| 18745a1 | 9547 | 11 | 29 | 2 | 8 | 146 s |

- **Exceptional primes:** 12 in total, against a heuristic expectation of about $8\sum_q 1/q\approx 8\times 2$ over $5\le q\le10^5$.
- **Anomalous primes:** all have $v(R_\gamma)=-2$, except 12279a1 at $q=5$ ($v=-1$).
- **Cartier check:** Cartier $A\equiv a_q$ held at every prime.

## Curves ([`curves.log`](curves.log), [`curves_ext.log`](curves_ext.log))

All eight are rank-3 curves from the LMFDB list sorted by conductor; 20888a1 was skipped because its level is not squarefree. Each one has:
- a minimal model and squarefree level;
- no CM, and is alone in its isogeny class;
- rank exactly 3 (`ellrank` bounds [3, 3]) and trivial torsion;
- a basis saturated below 1000 (`ellsaturation`);
- $\#\Sha_{\rm an}=1.000$.

## Kernel and audits

[`kernel_gen.gp`](kernel_gen.gp) generalizes the RC-3 kernel to any minimal model:
- **Points in $E^0$ everywhere:** it uses $U_i=cP_i$, where $c$ is the lcm of the $c_\ell$, so that $R(P)=R(U)/c^6$.
- **Rational points:** it uses $d(nU)=|\delta^{n^2}\psi_n(U)|$. This EDS/denominator identity is *cited, not re-read*.
- **σ coefficients:** $c_1(e)$ and $c_2(e)$ are computed per curve, and the expansion is checked to be even.

Audits against PARI `ellpadicregulator`:
- **q ≤ 300:** 469/469 checked primes agree, over 9 curves including 5077a1, mod $q^2$ (mod $\mathbf Z_q$ at anomalous primes) ([`audit_gen.log`](audit_gen.log), [`audit_ext.log`](audit_ext.log)).
- **Large q:** 93/93 agree on the four requested curves, covering 40 sampled ordinary primes in (1000, 10⁵] and every anomalous prime there ([`audit_large.log`](audit_large.log)). The extension curves' large-q evidence is the five PARI-verified hits.

**$c_3$ normalization** ([`c3_normcheck.log`](c3_normcheck.log)). The measure is built from $S=\varphi/k_\infty$, where $\varphi$ is the `msfromell` plus symbol ($=x^+/\omega_1$ by the Birch twist ratio 1) and $k_\infty$ is the number of real components.
- On the four requested curves, brute-force $c_3\bmod p^2$ equals $(1-\alpha^{-1})^2R_\gamma\,\mathrm{Tam}/\mathrm{tors}^2$ at 12/12 small $p$, with $c_0=c_1=c_2=0$.
- **This was not run on the extension curves.** 16811a1 has $\Delta<0$ and 18745a1 has Tam = 4, so run `c3_normcheck.gp` on the target curve before the engine.
- 16811a1's plus symbol has content ½, which is harmless for odd $p$.
- The integrality check overflowed the 2 GB stack at 18562c1 (end of `hits_verify_ext.log`), so it is not checked there.
