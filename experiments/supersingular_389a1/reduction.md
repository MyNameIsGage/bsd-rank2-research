# Reducing one supersingular Mazur–Tate layer

This is an exact congruence for a finite sum. It uses the Hecke action on classical symbols from the [ordinary row engine](../hecke_row_general/hecke_general.c), with a different moment formula. No inverse of a unit root enters.

## Lemma and proof

Use the [notation of the signed calculation](proofs.md). For $n\ge2$ put $d=p^n$, $h=p^{n-1}$ and $F(j)=\binom j2$. For $r=1,\ldots,(p-1)/2$ and $0\le j<h$, write

$$
x=[r](1+p)^j\bmod pd=a+bd,\quad 0<a<d,\quad 0\le b<p,
$$

where $[r]=r^{p^n}\bmod pd$ is the Teichmüller lift. Set

$$
v=s(a/h),\qquad V_t=s((a+td)/(pd)),\qquad W(a)=\sum_{t=0}^{p-1}t V_t\bmod p .
$$

Then the connected quadratic moment satisfies

$$
S_{n,2}\equiv 2\sum_{r,j}\left[-F(j)v+h(j-1/2)a^{-1}\big(W(a)+bv\big)\right]\pmod d .
$$

**Proof.** The $T_p$ relation on the path to $a/d$ is $\sum V_t+s(pa/d)=a_p s(a/d)=0$. Also $(1+p)^h\equiv1+d\bmod pd$. Dividing $a+td$ by $x$ shows that its exponent is $j+h(t-b)/a\bmod d$, where division in the correction is in $\mathbf F_p$. Taylor expansion is exact modulo $d$ since $h^2$ is divisible by $d$. Summing and using the mass relation gives the bracket. Negation fixes the exponent and the plus symbol, so doubling accounts for every unit. The same formula with $F=1,j$ gives the lower moments. In particular $b$ is the carry from lifting the chosen representative one digit higher. At $n=2$ on 389a1 the coarse part is zero, the weighted contribution is 3 and the carry contributes 73 modulo 107. Omitting it changes 76 to 3 in connected units.

## Computing W without the p lifts per path

For prime level $N$, represent the bottom rows $(1:y)$ by $v_y=[0,-1;1,y]$ and $(0:1)$ by the identity. Write $\delta_t=[1,t;0,p]$ and $\delta_\infty=[p,0;0,1]$. Precompute the oriented path values

$$
B_y(u)=s(\delta_u v_y 0)-s(\delta_u v_y\infty),\quad
H_y(z)=\sum_{u\in\mathbf F_p,\ u\ne z}\frac{B_y(u)}{u-z}.
$$

The sum of $B_y$ over the whole projective line is zero by $T_p$. For each determinant-one continued-fraction edge $g$, let $g v_y^{-1}=[A,U;C,D]\in\Gamma_0(N)$. Translating the edge by $\delta_t$ picks entry $u=(U+tD)/(A+tC)$ including infinity. Indeed $\delta_t g v_y^{-1}\delta_u^{-1}$ has integral entries, determinant one and lower left divisible by $N$ (also in the infinite case since $p\nmid N$). This proves that only the row and the finite-field fractional linear action are needed.

For $C=0$ the edge contributes $(A M_1-U M_0)/D$ to $W$, where $M_i=\sum_{u\ne\infty}u^i B_y(u)$. For $C\ne0$, the value $z=D/C$ is missed, $t=-A/C$ maps to infinity, and $t=-A/C-C^{-2}/(u-z)$ otherwise. Summing gives $(A/C) B_y(z)-C^{-2} H_y(z)$. Add the contributions along the path. Reflection gives $W(d-a)=-W(a)+v$, an additional check.

[rows.py](rows.py) packs the cyclic convolution with kernel $K(i)=(-i)^{-1}$, $K(0)=0$, in base $2^{32}$. The bound $p(p-1)^2<2^{32}$ prevents carries. The code checks every pole independently by dot products, every row mass over the integers and sample whole paths by direct lifts.

## Cost and independent checks

The paired walk replaces $p^n(p-1)/2$ paths by $p^{n-1}(p-1)/2$ weighted paths plus a length-$h$ parent table and $(N+1)(p+1)$ row entries. At $n=2$ this makes the traversal quadratic in $p$ up to continued-fraction cost, at fixed $N$. Exhaustive pole validation has separate $O(Np^2)$ cost. The prototype limits itself to the two tested $(N,p)$ pairs. It stores moments, not all group-ring coefficients at large levels.

- [layers.gp](layers.gp) uses PARI `mseval` for all units at $p,p^2,p^3$ on 389a1 and all five denominators at $(1613,5)$.
- The ordinary floor-quotient walk checks the 107 computation through $p^4$. The [exhaustive replay](exhaustive.py) walks $p^5$ by generator $(1+p)^2$ with exponent $2i\bmod p^4$ and signed nearest-integer continued fractions. It shares only the Manin table and normalization with the compressed path, and uses no row identities. All 53 classes close their cycles. Per-class results are in [exhaustive.json](exhaustive.json).
- Integer bounds for these inputs are conservative. The largest denominator is below $1.41\cdot10^{10}$, all paths have fewer than 100 Euclidean steps by Fibonacci growth (nearest division halves the remainder), and each Manin value has magnitude at most 2. The largest per-class accumulator is bounded by $200(107^4)^2<2^{63}$ after reducing the quadratic weight. Before reduction $j(j-1)<(107^4)^2$. Row products and per-class corrections fit signed 64 bits too, with the latter bounded by $4p^3\cdot200\cdot p^3$ at 107. Inter-class sums use Python integers. The numerical limits are specific to this experiment.
