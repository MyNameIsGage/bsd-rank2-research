# What the common reciprocal norm determines

Let \(K\) be the joint degree-48 base, \(G=\operatorname{Gal}(M/K)=\langle\sigma\rangle\times\langle\tau\rangle\), each factor of order five. Write \(c_x\in(M^\tau)^\times,\ c_y\in(M^\sigma)^\times\) for the compatible signed scalars and suppose \(N_\sigma c_x=N_\tau c_y=C\). The assertions below about these scalars apply once this identity has been established with the indicated order and sign.

## The mixed cochain and its primitive

Use the tensor product of the two cyclic periodic resolutions, ordering the \(\sigma\)-degree \(p\) first. Its horizontal cochain differential alternates \(\sigma-1,N_\sigma\), starting with \(\sigma-1\) in degree zero. The vertical differential uses \(\tau-1,N_\tau\) with the total-complex sign \((-1)^p\). Write the multiplicative degree-three cochain in descending horizontal degrees as
\[
 \eta=(1,c_y,c_x^{-1},1).
\]
The outside terms of \(d\eta\) vanish, the two adjacent terms vanish because \(\sigma c_y=c_y,\ \tau c_x=c_x\), and the middle term is \(N_\tau c_y/N_\sigma c_x=1\). For a degree-two cochain \((h,\lambda,k)\) the full differential in this order is
\[
 \left(\frac{\sigma h}{h},\ N_\sigma\lambda\,\frac{\tau h}{h},\
       \frac{\sigma k}{k\,N_\tau\lambda},\ \frac{\tau k}{k}\right).
\]

**A primitive exists exactly when \(C=N_{M/K}\lambda\) for some \(\lambda\in M^\times\).** Indeed, a primitive has \(h\in M^\sigma,\ k\in M^\tau\), and taking the \(\tau\)-norm of its second component gives the necessity. Conversely \(c_y/N_\sigma\lambda\) has \(\tau\)-norm one in \(M^\sigma\), and \(N_\tau\lambda/c_x\) has \(\sigma\)-norm one in \(M^\tau\). Hilbert 90 gives \(\tau h/h\) and \(\sigma k/k\) equal to these respective ratios. Both are explicit linear calculations once \(\lambda\) is known. For \(\tau h/h=d\), one may take
\[
 h=\sum_{j=0}^4\left(\prod_{i<j}\tau^i(d^{-1})\right)\tau^j(w)
\]
with \(w\) chosen to make the sum nonzero. Any preimage of the common norm suffices, even when neither partial norm matches its assigned scalar. The earlier geometric proof that \(c_x\) is a \(\tau\)-norm already implies that this mixed cochain represents zero in \(H^3(G,M^\times)\), by taking \(k=1\). [Geometric existence and scalar convention](../cyclic_fields/README.md)

## Why a local sum needs more data

Poonen and Stoll use geometric lifts \(a,a'\) and a global primitive \(\varepsilon\) of \(da\cup a'-a\cup da'\). With a local trivialization \(b_v\) of the first argument, their local Brauer cocycle is \((a_v-db_v)\cup a'_v-b_v\cup da'_v-\varepsilon_v\). Changing the global primitive by a global Brauer cocycle preserves the sum by reciprocity. Arbitrarily choosing local primitives permits adding an order-five local Brauer class at a single nonsplit place, changing a purported sum while preserving both scalar norm identities. Interchanging the arguments gives alternation; alternation on its own leaves the marked value undetermined. The comparison between the geometric cochain and the above periodic-resolution representative, including its coboundary and its sign, is still needed. [Poonen–Stoll, §§12.1, 12.3](https://arxiv.org/pdf/math/9911267#page=35)

In idèlic terms let \(J_M\) be the idèles and \(C_M=J_M/M^\times\). Local primitives of \(\eta\), chosen as units away from a finite set, give a lift in \(H^2(G,C_M)\) with boundary \([\eta]\) under the idèle exact sequence. Here the boundary is zero. The lifts still differ by images of \(H^2(G,J_M)\), whose local components can carry the missing invariants. The global class-formation invariant on \(H^2(G,C_M)\) takes values in \(\tfrac1{25}\mathbf Z/\mathbf Z\); restriction to any cyclic order-five subgroup multiplies it by five and therefore kills its entire order-five subgroup. A cyclic restriction of this idèlic lift cannot recover an order-five value. A calculation through idèles would have to fix the geometric local primitives and evaluate the resulting full invariant. The displayed scalar equality alone supplies neither. [Milne, *Arithmetic Duality Theorems*, I §1](https://www.jmilne.org/math/Books/adt1.pdf#page=32)

A direct arithmetic target is to recognize \(C\) as a total norm and use the two Hilbert-90 sums above. The subsequent [moved-divisor calculation](../order4/geometric-cochain.md) gives the geometric comparison and its sign. The global preimage and the geometric local invariant values remain open.
