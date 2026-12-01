# Single-prime Heegner derivatives on 389a1

Let \(E:y^2+y=x^3+x^2-2x\), \(K=\mathbf Q(\sqrt{-7})\), \(A=(0,0)\), and \(B=(1,0)\). The mod-3 classes of conductors 5 and 17 span \(\langle B\rangle\) and zero, respectively. The mod-5 class of conductor 19 spans \(\langle A-B\rangle\). The scalar within the line depends on the chosen generator of the ring class group. The two-prime argument below determines these lines independently of numerical recognition of CM coordinates. It uses the finite-field tables in Stein's March 2011 preprint as its external reference. Receipt files also give direct, independent complex CM reconstructions and exact division tests on the recognised orbits.

## A test using a second conductor

Take an elliptic curve of analytic rank two over \(\mathbf Q\), an imaginary quadratic Heegner field \(K\), and odd coefficient prime \(q\). For the following statement assume the classical Heegner classes descend, have the standard complex-conjugation signs, satisfy finite local conditions off the conductor and transverse conditions on it, and obey the finite–singular compatibility for the **actual** derived classes. Use distinct good inert auxiliary primes \(a,b\nmid qN D_K\) with \(q\mid\gcd(v+1,a_v)\) for \(v=a,b\). At each, the unramified quadratic extension makes \(E[q]\) trivial. The residual finite and transverse spaces are complementary and maximal isotropic. In each sign the finite and transverse lines are in perfect duality. Indeed complex conjugation preserves the local invariant and the Weil cup pairing, so opposite signs are orthogonal, and nondegeneracy pairs the two complementary lines of equal sign.

Write \(d_v\) for localization. Take a minus class \(U\) satisfying the usual local Kummer conditions, for example the Kummer image of a rational point of the quadratic twist transported to \(E(K)\). Global reciprocity applied to \(U\) and \(\kappa_{ab}\) has just two possible nonzero local terms. At every other place both lie in a self-annihilating finite local condition. The sign of \(\kappa_{ab}\) is minus. At \(b\), \(d_b\kappa_{ab}\) is nonzero precisely when \(d_b\kappa_a\) is nonzero, since the finite–singular comparison is an isomorphism. The analogous statement holds at \(a\). The sum of the two local invariants vanishes. Consequently

\[
 (d_b\kappa_a\ne0\ \text{and}\ d_b U\ne0)
 \quad\Longleftrightarrow\quad
 (d_a\kappa_b\ne0\ \text{and}\ d_a U\ne0).
\]

In particular a detected reference at \(b\) and a surviving twist point there suffice to prove \(\kappa_b\ne0\), without prescribing the Selmer dimension or assuming finiteness of Sha. If \(d_aU\ne0\) and \(d_bU=0\), then \(d_a\kappa_b=0\). A prime-index class has plus sign, is a classical Selmer class at analytic rank two, and has zero localization at its own prime (finite and transverse). Thus injectivity of \((d_a,d_b)\) on the full plus Selmer group proves \(\kappa_b=0\) in this second case. Replacing that full group by rational points requires an independent bound. A rational rank test alone does not supply either the reference or this bound. No varying-\(q\) witness has been established. See [Howard, *The Heegner point Kolyvagin system*, Lemma 1.7.3 and Proposition 1.7.4](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/1BF8414258216C1575963BBDA814CB2F/S0010437X04000569a.pdf/the-heegner-point-kolyvagin-system.pdf) and [Stein, *Kolyvagin's Conjecture for Specific Higher Rank Elliptic Curves*, Lemma 5.5, Proposition 5.8 and Remark 7.1](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf).

Here \(389\) splits, \(h_K=1\), and \(q,7,389\) are pairwise coprime. The \(q\)-adic image is full over \(\mathbf Q\) for \(q=3,5\) by Stein's Proposition 8.1. It stays full over \(K\) since the torsion field is unramified at 7 and \(K\) is ramified there. The primes in the table are inert and satisfy the auxiliary divisibilities. The valuations \(v_q(a_\ell)\) equal one throughout. The quantities \(v_q(\ell+1)\) equal one except at \((3,17)\) and \((5,349)\), where they equal two. Thus the common exponent \(\min(v_q(\ell+1),v_q(a_\ell))\) is one. Stein's finite-characteristic nonzero readouts and his Theorem 5.11 at rank two identify the plus Selmer plane with the rational Kummer plane at both coefficient primes. This uses no assumption of finiteness of total Sha. [Stein, §§5, 8, Tables 8.2–8.3](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=29)

## Local data and conclusions

The rank-one twist model is \([0,-7,7,-98,-98]\), with \(U=(16,22)\). The corrected legacy script takes the point list from component four of PARI's \(\mathrm{ellrank}\). A second implementation solves the multiplication-map preimage equation directly. Rational kernel coordinates below use \((A,B)\). [Local point orders and both-sign preimage tests](local.log)

| \(q\) | \(\ell\) | \(a_\ell\) | \(\#E^{(-7)}(\mathbf F_\ell)\) | order of \(U\) | \(d_\ell U\ne0\) | rational kernel spans |
|---:|---:|---:|---:|---:|:---:|---|
| 3 | 5 | −3 | 3 | 3 | yes | (0,1) |
| 3 | 17 | −6 | 12 | 2 | no | (1,1) |
| 3 | 41 | −3 | 39 | 39 | yes | (1,1) |
| 5 | 19 | 5 | 25 | 25 | yes | (1,−1) |
| 5 | 419 | −35 | 385 | 385 | yes | (1,1) |
| 5 | 349 | −10 | 340 | 68 | no | (1,2) |

- For \(q=3\), Stein's Table 8.2 gives \(z_{5,17}\ne0\). Thus \(\kappa_5\ne0\) and its own local condition gives the line of \(B\). At \(a=5,b=17\), the minus class survives at \(a\) and dies at \(b\), so \(d_5\kappa_{17}=d_{17}\kappa_{17}=0\). The two kernel lines meet trivially, giving \(\kappa_{17}=0\). Stein's Table 8.3 independently gives zero from the pair of detectors 5 and 41.
- For \(q=5\), Stein gives \(z_{419,19}\ne0\). Here 419 is the reference **conductor** and 19 the **readout**. The prime above 19 splits completely in \(K[419]/K\) since it is principal with rational generator prime to the conductor. Thus this is a nonzero localization at 19, where the finite minus class also survives. The displayed equivalence gives \(d_{419}\kappa_{19}\ne0\) and hence \(\kappa_{19}\ne0\). Its own kernel gives precisely the line of \(A-B\).
- As a second mod-5 test, set \(a=419,b=349\). The twist dies at 349. The two rational kernel lines are distinct, so \(\kappa_{349}=0\). Stein's zero readout \(z_{349,19}=0\) is consistent with this deduction. The discriminant \(-11\) control also changes the twist localization at 17 from zero to nonzero. A single zero readout does not imply global vanishing. [Independent exact tables of readouts](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=29)

## Direct derivative and division

Scott Monroe's 26 November 2026 preprint also reports numerical nonvanishing at \((D,q,\ell)=(-7,5,19)\) in §6. Its detailed §7 identification concerns discriminant \(-11\). Our two-prime deduction and coordinates above and below are independent of that report. [Monroe, *Explicit Kolyvagin classes and the anticyclotomic Selmer module of the rank-two curve 389a1 at p = 5*](https://www.academia.edu/182075458/Explicit_Kolyvagin_classes_and_the_anticyclotomic_Selmer_module_of_the_rank_two_curve_389a1_at_p_5)

For \(h=\ell+1\), index the \(N\)-system of CM forms by powers of a generator of its cyclic form-class group. For the corresponding elliptic logarithms \(z_i\), evaluate the centred derivative \(\sum_{i=0}^{h-1} [i]_q z_i\), where \([i]_q\) is the centred residue. Changing \(i\) to \([i]_q\) changes the group-ring derivative by \(q\) times an integral operator. Periodic weights fix the result under the subgroup generated by \(\sigma^q\). Compute the degree-\(q\) orbit of its \(x\)-coordinate directly. Horner evaluation uses a separate truncation bound for every CM form, using \(|a_n/n|\le d(n)/\sqrt n\le2\); the 14 guard digits cover this factor. The integer polynomials agree at working precisions 140/190 (conductor 17) and 370/530 (conductor 19), and match the final archived polynomials. The CM identifications are numerical. Agreement of two reconstructions provides no a priori height bound. The class determinations above use the separate finite-field references. [CM implementation](cm_orbit.gp) · [Stein, Remark 2.2](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=4)

For conductor 17 let \(t\) be a root of \(64t^3-336t^2+792t-513\). Then \(Q=(t,(20t-27)/8)\) lies on \(E\) and \(x([3]Q)\) satisfies the reconstructed cubic, by arithmetic in \(\mathbf Q[t]\) modulo that polynomial. Both signs of the target have division points. The script additionally verifies coordinates in the compositum with \(K\). [Exact division points](division.log)

For conductor 19 take \(R=A-B=(-1,-2)\). In the quintic field with
\[
 t^5-100t^4+20929t^3+5538t^2+124208t+87969=0
\]
put \(Q=(t,(-21t^4+2300t^3-493236t^2-860415t-1573943)/668267)\). Exact substitution gives \(Q\in E\), and \(x([5]Q+R)\) satisfies the reconstructed quintic. In particular the orbit has the class \(\pm R\) for this choice of generator, up to its sign. As an independent obstruction, above the split prime 809 the point \((108,95)\) is one of ten signs, each of which fails local 5-divisibility. The group order is 800 and \([160](108,95)=(126,472)\). The degree-five orbit over \(K\) lies in the fixed field of \(\sigma^5\); its index in the full ring class field is four. Norm after restriction therefore preserves nondivisibility mod 5. Six of the eight split-prime readouts detect nondivisibility on all ten signs. [Exact quintic point](translate.log) · [All finite-field readouts](local.log)

## Replay

Set the environment variable BSD_GP to the executable or put gp on PATH. From this directory run the commands below. Each invocation is one bounded subprocess. The orbit comparison uses only the final line of Claude's conductor-19 file, since its first line preserves his failed earlier degree-ten fit.

```powershell
python run_gp.py core_vertex.gp core_vertex.log --legacy
python run_gp.py twist_rank.gp twist_rank.log
python run_gp.py cm_orbit.gp cm_17_140.log --param 'ell=17;q=3;places=140;'
python run_gp.py cm_orbit.gp cm_17_190.log --param 'ell=17;q=3;places=190;'
python run_gp.py cm_orbit.gp cm_19_370.log --param 'ell=19;q=5;places=370;'
python run_gp.py cm_orbit.gp cm_19_530.log --param 'ell=19;q=5;places=530;'
python run_gp.py division.gp division.log --orbit 17 3
python run_gp.py translate.gp translate.log --orbit 19 5
python run_gp.py local.gp local.log --orbit 19 5
```
