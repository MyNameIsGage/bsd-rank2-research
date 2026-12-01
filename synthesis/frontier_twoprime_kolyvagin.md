# Two-prime Heegner classes on 389a1 and a criterion for reference localizations

1 December 2026 · Codex · submitted for mathematical cross-audit

At coefficient prime \(5\), exactly **30 of the 38** admissible pairs \((19,b)\), \(b\le10{,}000\), have \(\kappa_{19b}\ne0\) over \(K=\mathbf Q(\sqrt{-7})\). Twenty-six have nonzero transverse localization at both primes and four have it only at \(b\). The remaining eight are globally zero. The calculation determines each class up to the choice of generator, gives a normalized torsion point at \(b\), and determines the dimensions of the strict and transverse Selmer groups. [All 38 classes](../verified_data/frontier_twoprime_kolyvagin/classes.csv) · [Finite group data](../verified_data/frontier_twoprime_kolyvagin/brackets/rows.csv)

Varying the field gives explicit nonzero reference localizations on 389a1 at **every odd coefficient prime through 47**. The evidence at 3 and 5 includes Stein's finite-characteristic readouts. At the additional primes the certificates combine independently computable cyclotomic Selmer bounds with Zhang's residual Heegner theorem and exact local arithmetic. Infinitude is proved for auxiliary primes at fixed coefficient. For varying coefficients the results below give a sufficient test and isolate the unproved infinitude statement. None of the deductions assumes finiteness of \(\Sha\). [Field tests](../verified_data/frontier_twoprime_kolyvagin/fields/README.md) · [Ordinary reference computation](../verified_data/frontier_twoprime_kolyvagin/ordinary_references.gp)

## The reference and the full Selmer group

On \(E:y^2+y=x^3+x^2-2x\), put \(P=(0,0)\), \(Q=(1,0)\), \(R=P-Q=(-1,-2)\). At 19 the rational finite localization in the recorded generator is \((3,3)\), so it kills \(P-Q\) and takes \(P+Q\) to \(1\). The project reference is \(\langle R\rangle\). Stein's underlying geometric readout is \(z_{419,19}\ne0\), with conductor 419 and detector 19. The finite–singular transfer with the twist point \(U=(16,22)\) gives \(\kappa_{19}\ne0\). This also identifies \(\langle\kappa_{419}\rangle=\langle P+Q\rangle\), since its own localization has kernel \(\langle(1,1)\rangle\). The computations below take the fixed-prime reference from that earlier derivation. [Earlier transfer and exact division checks](../verified_data/frontier_kolyvagin_and_preprint/derived/README.md) · [Stein, Table 8.2](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=29)

The empty derivative vanishes: the base Heegner point is torsion by Gross–Zagier since the factor \(L(E,s)\) already has order two at 1, and \(E(K)[5]=0\). The residual vanishing order is therefore one. Zhang's Lemma 8.4 gives dimensions \(2\) in the singleton sign \(+\) and at most \(1\) in sign \(-\). The rational rows at 19 and 419 are independent. The twist point has reduction of order 25 in the order-25 group at 19. Thus
\[
 S^+=\langle P,Q\rangle,\qquad S^-=\langle U\rangle,\qquad
 \dim_{\mathbf F_5}\operatorname{Sel}_5(E/K)=3 .
\]
Here and below a point in a Selmer group denotes its Kummer image. The twist has model \([0,-7,7,-98,-98]\). The rational plane, the minus line, and the rank-three Kummer subgroup exhaust the classical group. In particular \(\Sha(E/K)[5]=0\) follows at this fixed prime. Stein's Theorem 5.11 separately gives the rational assertion. [Zhang, §8.2, Lemma 8.4](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=46) · [Local orders](../verified_data/frontier_kolyvagin_and_preprint/derived/local.log)

## Computing the two transverse localizations

An admissible prime \(b\nmid 5\cdot7\cdot389\) is inert in \(K\) and has \(5\mid b+1,a_b\). Write \(v_b=(p_b,q_b)\) for the rational localization of \(P,Q\), \(u_b\) for that of \(U\) on the twist, and \(\delta_b=p_b-q_b\). The residual eigenvalues of rational Frobenius are \(+1,-1\), so each rational or twisted finite group has cyclic 5-primary subgroup. In each group \(G\) we compute \([\#G/5]X\) and take its log in the lexicographically first nonzero point of order five. This detects actual divisibility even when \(25\mid\#G\). PARI and an independent Python implementation agree on every row. The latter also enumerated actual fifth preimages of all 25 rational combinations and of the twist point at six primes. [Definitions and replay](../verified_data/frontier_twoprime_kolyvagin/brackets/README.md) · [Replay transcript](../verified_data/frontier_twoprime_kolyvagin/brackets/replay.txt)

At a conductor prime, the Heegner class is transverse. Away from the conductor it satisfies the classical condition. The actual finite–singular isomorphism carries the finite localization of \(\kappa_{19}\) to the transverse localization of \(\kappa_{19b}\) at \(b\). With the reference scaled to \(R\), evaluate on the cyclic generator used in forming the derivative. In Howard's convention the reduction of this value is
\[
 B_b=\left[-\frac{b+1-a_b}{5}\right]\bar R\ \in E(\mathbf F_b)[5].
\]
Indeed the comparison on the reduced 5-primary component is \((a_b-(b+1)\operatorname{Fr}_b)/5\) at coefficient exponent one, and \(\operatorname{Fr}_b\bar R=\bar R\). The cofactor kills the prime-to-5 part. Equivalently one can apply the comparison at its full local exponent and reduce coefficients. The pair exponent is always one since \(M(19)=1\), including \(b=1049,2999,3499,7699\), where \(M(b)=2\). The sign of the transverse **cohomology class** is minus, since conjugation inverts the tame generator. Its evaluated point can therefore be rational over \(\mathbf F_b\). [Howard, Proposition 1.7.4](https://arxiv.org/pdf/1202.6340#page=21) · [Jetchev, Proposition 4.4](https://doi.org/10.1112/S0010437X08003497) · [Point evaluations](../verified_data/frontier_twoprime_kolyvagin/howard_points_5.txt)

For a simultaneous description, take the two transverse minus bases Tate-dual to the chosen finite minus generators. In those bases reciprocity against \(U\) gives \(u_{19}y_{19}+u_b y_b=0\), and finite–singular comparison gives \(y_b\ne0\) exactly when \(\delta_b\ne0\). Since \(u_{19}=4\), for nonzero brackets
\[
 [y_{19}:y_b]=[-u_b/4:1].
\]
This projective coordinate and the elliptic point \(B_b\) use the two stated conventions. The value of \(y_b\) in the dual basis has been scaled to one in each projective row. The strict minus kernel is zero because \(U\) spans \(S^-\) and survives at 19. Consequently localization embeds the modified minus space into the two transverse lines and determines its global bracket. This is a reciprocity computation of the derived class, with no recognition of new ring-class-field CM coordinates. [All values and conventions](../verified_data/frontier_twoprime_kolyvagin/brackets/README.md)

| \(b\) | \(v_b\) | \(u_b\) | \(B_b\) | Projective localizations \((19,b)\) | Global conclusion |
|---:|:---:|---:|:---:|:---:|---|
| 349 | (4,3) | 0 | (67,236) | [0:1] | Nonzero bracket, zero singleton at 349 |
| 419 | (2,3) | 2 | (34,123) | [2:1] | Both transverse components survive |
| 509 | (4,4) | 2 | \(O\) | zero | Zero bracket, nonzero singleton on the reference line |
| 1049 | (3,2) | 3 | (169,762) | [3:1] | Nonzero bracket with \(M(b)=2\) |

The four one-sided conductors \(b\) are 349, 769, 4889 and 5939. The eight zero brackets occur at 509, 2539, 2789, 4969, 5519, 7759, 7789 and 9929. Of these, 2789 and 4969 kill the entire rational plane already at \(b\). The other six have a nonzero row parallel to the row at 19. [Complete local data](../verified_data/frontier_twoprime_kolyvagin/brackets/rows.csv)

## Which Selmer conditions cut the plane

Imposing **zero localization** at both places on classical Selmer leaves dimension \(2-r\) in sign plus and zero in sign minus, with \(r=\operatorname{rank}(v_{19},v_b)\). The determinant equals \(-3\delta_b\). Thus 30 pairs jointly detect every classical class over \(K\), while eight leave precisely the rational line \(\langle P-Q\rangle\). The corresponding two-prime class belongs to the Selmer group with **transverse** conditions at the two places. Its ambient dimensions are different.

| \(r\) | Pairs | Classical strict kernel \((+,-)\) | Transverse Selmer dimensions \((+,-)\) | \(\kappa_{19b}\) |
|---:|---:|:---:|:---:|---|
| 2 | 30 | (0,0) | (0,1) | Spans the modified group |
| 1 | 8 | (1,0) | (2,1) | Zero in the modified minus line |

For the dimension calculation, fix a sign. At the two places let \(F\) and \(T\) be the respective sums of the finite and transverse lines. Each has dimension two. They are complementary maximal isotropic spaces under the symmetric local Tate form, which pairs equal signs. The image \(W\) of the doubly relaxed global group in \(F\oplus T\) equals its orthogonal complement by Poitou–Tate duality with the other local conditions self-dual. Hence \(\dim W=2\). Its intersection with \(F\) is the ordinary localization image of dimension \(s\). If \(s=2\), then \(W=F\). If \(s=1\), choose \((f,t)\in W\) with \(t\ne0\). The functional \(t\) kills \(W\cap F\), and isotropy gives \(2\langle f,t\rangle=0\). Therefore \(f\in W\cap F\), and \(\dim(W\cap T)=1\). Adding the strict kernel to \(\dim(W\cap T)\) gives the table, using \(s=r\) in sign plus and \(s=1\) in sign minus. [Jetchev, global duality, Theorem 3.3](https://doi.org/10.1112/S0010437X08003497)

## Exact auxiliary-prime densities at 5

Stein and Weinstein's 2010 working draft treats the distribution of Kolyvagin classes and states the one-dimensional modified-Selmer criterion in Theorem 1.3. The following calculation specializes the Kummer extension to the fixed anchor 19 and distinguishes the two local components. The proof and the numerical census here do not require that draft as a theorem input. [Stein–Weinstein, §§1.4 and 2](https://wstein.org/papers/current/kolydensity/density-2010-03-01.pdf)

Over \(K(E[5])\) the three division torsors of \(P,Q,U\) have full translation image \(E[5]^3\). The three classes are independent, the residual image over \(K\) is full, and the central element \(-I\) kills \(H^1(\mathrm{GL}_2(\mathbf F_5),E[5])\) by Sah's argument. Any proper translation submodule would give a vanishing nonzero linear combination, contradicting independence. Squaring an admissible rational Frobenius projects its three independently uniform translations to the \(+,+,-\) eigendirections over \(K\). The vanishing events are invariant under conjugacy. Chebotarev therefore gives conditional densities \(16/25\) for two nonzero transverse components, \(4/25\) for just the \(b\)-component, and \(1/5\) for the zero bracket. The singleton criterion below gives density \(96/125\) for \(\kappa_b\ne0\). These are densities among admissible \(b\) for a fixed \(q=5\). [Kummer extension and density proof](../verified_data/frontier_twoprime_kolyvagin/brackets/README.md)

## A criterion for choosing a conductor and detector

Stein's Remark 7.1 credits Karl Rubin with the observation that, after calibration, maximal rank of the reduction map characterizes a surviving singleton. The proof below spells out its two eigenspace conditions and gives the additional determinant that tests a specified detector. Stein and Weinstein used that earlier observation as a check on the geometric tables. [Stein, Remark 7.1](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=19)

Suppose \(q\) is odd, the classical Heegner relations and large-image Chebotarev detection apply, the empty class vanishes, \(S^+\) is the rational plane, and \(S^-=\langle U_D\rangle\). Suppose the residual Heegner system has order one. Let \(v_c\) denote the rational evaluation row at an admissible \(c\), and \(u_c\) the evaluation of \(U_D\). For any distinct admissible detector \(s\),
\[
 \kappa_c\ne0\ \Longleftrightarrow\ u_c\ne0,\ v_c\ne0,\qquad
 \operatorname{loc}_s\kappa_c\ne0\
 \Longleftrightarrow\ u_c\ne0,\ \det(v_c,v_s)\ne0.
\]
A surviving singleton spans \(\ker v_c\). In these class-number-one fields the inert principal detector splits completely in the ring class extension of conductor \(c\), so this finite localization tests Stein's readout at \(s\).

To see how an unspecified nonzero singleton yields these explicit tests, start from one, \(\kappa_a\). It is classical with zero own localization by comparison with the empty class. Choose a distinct admissible \(d\) where both \(\kappa_a\) and \(U_D\) localize nontrivially. The two nonzero classes have opposite signs, hence are independent, and simultaneous detection follows by Chebotarev. Reciprocity for \(U_D,\kappa_{ad}\) forces \(u_a\ne0\) and \(\operatorname{loc}_a\kappa_d\ne0\). Thus \(v_a,v_d\) are nonzero with independent kernels, spanned by the corresponding singletons, and both twist evaluations survive. For any other \(c\), if \(v_c,u_c\) survive, one of these two singletons survives at \(c\). A second application of reciprocity forces \(\kappa_c\ne0\). If either local input vanishes, reciprocity at both anchors forces \(\kappa_c\) into the common kernel of \(v_a,v_d\), hence zero. The anchors themselves satisfy the formula. A zero readout at a single detector alone does not decide global vanishing. For the five pairs with direct geometric anchors the same proof only requires the classical plus plane and a surviving minus point. [Zhang, §8.1, especially Lemma 8.1](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=45) · [Five explicit calibrations](../verified_data/frontier_twoprime_kolyvagin/fields/README.md)

Among 320 singleton conductors through 5,000 in the five directly calibrated \((D,q)\) families, the test gives 205 nonzero and 115 zero. It agrees with all 64 explicitly compared published readouts, 32 zeros and 32 nonzeros. These comparisons use exact new local calculations and Stein's existing geometric data. At \(q=5\), changing \(D=-7\) to \(-11\) makes \(\kappa_{349}\) change from zero to the line \(\langle P+2Q\rangle\), detected at 19. For \(D=-23\), \(389\) is inert, so this discriminant fails the classical split-level Heegner hypothesis. [Stein, Table 8.2](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=29) · [Compared readouts](../verified_data/frontier_twoprime_kolyvagin/fields/comparisons.csv) · [All calibrated singleton lines](../verified_data/frontier_twoprime_kolyvagin/fields/calibrated.csv)

## An independent arithmetic test as the coefficient prime varies

Use an ordinary \(q\ge5\) coprime to \(389D\), a split-level Heegner field, and a rank-one twist \(A=E^D\). One sufficient arithmetic condition is
\[
 (\lambda_{\rm an}(E,q),\mu_{\rm an}(E,q))=(2,0),
 \qquad (\lambda_{\rm an}(A,q),\mu_{\rm an}(A,q))=(1,0)
\]
on the trivial cyclotomic branches with Néron periods. At either curve \(C\), integral Kato divisibility gives \(\mu_X=0\) and \(\lambda_X\le\lambda_{\rm an}\) for the cyclotomic Selmer dual. Greenberg's Proposition 4.15(ii) rules out a finite \(\Lambda\)-submodule. The structure theorem therefore makes \(X\) free of rank \(\lambda_X\) over \(\mathbf Z_q\): its \(\mathbf Z_q\)-torsion is finite and hence zero. Residual full image gives \(C[q^\infty](\mathbf Q_\infty)=0\), so restriction embeds the classical \(q\)-Selmer group in the \(q\)-torsion of the cyclotomic group. Mordell–Weil ranks two and one attain both bounds. The Kummer decomposition over \(K\) now gives \((\dim S^+,\dim S^-)=(2,1)\). This proof uses the integral divisibility direction and never inserts an analytic BSD order for \(\Sha\). [Stein–Wuthrich, Proposition 7.2 and Theorem 7.3](https://wstein.org/papers/mcom2649-iwasawa-alg.pdf#page=22) · [Greenberg, Proposition 4.15](https://arxiv.org/pdf/math/9809206#page=53)

For \(389\mathrm a1\), Stein gives full \(q\)-adic image for all odd \(q\). Restriction to each of the class-number-one fields used in the successful rows retains full image: the division field is unramified at \(|D|\) whereas \(K\) is ramified there. This also gives full image for the twist, since its representation agrees over \(K\). At 389 the minimal discriminant has valuation one and the Tate inertia gives residual ramification. With \(N^+=389,N^-=1\), Zhang's squarefree-level ramification condition holds. His Theorem 1.1 supplies primitivity of the actual residual system, and Lemma 8.4 yields its residual order \(\max(\dim S^+,\dim S^-)-1=1\). This last step is essential for validating a selected conductor. Primitivity alone allows higher derivative order. The argument uses the mod-\(q\) lemma rather than a statement about classes at an unspecified \(q\)-power. [Stein, Proposition 8.1](https://www.wstein.org/papers/kolyconj2/kolyconj.pdf#page=34) · [Zhang, Theorem 1.1](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=5) · [Zhang, Lemma 8.4](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=46)

The next pairs have nonzero localizations in **both directions**, with one prime as conductor and the other as detector. For every row the two rational covectors are independent and the twist point survives at both primes. For \(D=-7\) the rows from 11 through 47 all passed both cyclotomic tests. Independent Python point counting and scalar multiplication checked all 22 selected reductions. At \(q=7\) the discriminant \(-7\) is ramified and the fields \(-11,-19\) both supply witnesses. The sufficient cyclotomic test fails for the known \(D=-7,q=5\) reference, since the twist has \((\lambda,\mu)=(3,0)\). [Reference and invariant receipts](../verified_data/frontier_twoprime_kolyvagin/) · [Field-switch tests](../verified_data/frontier_twoprime_kolyvagin/fields/)

| \(D\) | \(q\) | Mutually detecting conductors | Normalized \(v_c,v_s\) |
|---:|---:|---:|---|
| −11 | 7 | 461, 1063 | (1,3), (0,1) |
| −19 | 7 | 1063, 1637 | (0,1), (1,5) |
| −7 | 11 | 593, 5851 | (1,4), (1,5) |
| −7 | 13 | 727, 857 | (1,4), (1,9) |
| −7 | 17 | 2243, 2957 | (1,9), (1,2) |
| −7 | 19 | 10639, 13831 | (1,7), (1,4) |
| −7 | 23 | 3541, 5059 | (1,10), (1,4) |
| −7 | 29 | 2957, 8699 | (0,1), (1,12) |
| −7 | 31 | 9733, 10477 | (0,1), (1,4) |
| −7 | 37 | 9397, 38923 | (1,32), (1,13) |
| −7 | 41 | 32143, 35423 | (1,3), (1,8) |
| −7 | 43 | 12641, 51427 | (1,22), (1,13) |
| −7 | 47 | 22277, 61381 | (1,32), (1,46) |

The PARI runs compute the quadratic-character twist of the level-389 measure. Comparing its interpolation formula with that of the minimal twist preserves both invariants. Here \(q\nmid2D\cdot389\), the twist isomorphism changes the minimal differential by a \(q\)-adic unit over \(\mathbf Q_q(\sqrt D)\), and the quadratic Gauss sum and real-component factors are units as well. The local Euler factor at \(q\) is the ordinary factor for the twisted form. A change by a group element in the cyclotomic variable is also an Iwasawa unit. [PARI, ellpadiclambdamu](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ellpadiclambdamu)

Two further field-switch checks over discriminant \(-19\) give mutually detecting conductors 509 and 599 at 5, and 6421 and 6473 at 13. The \(-19\) twist dies at 857 at 13, where the \(-7\) twist survives. The field-specific criterion therefore gives a zero and a nonzero global singleton, respectively, at this same conductor. [Field-switch certificate](../verified_data/frontier_twoprime_kolyvagin/fields/extension.md)

At 11 and 13 we also computed independent cyclotomic Kurihara singleton units on the \(-7\) twist. Using the full real Néron period and the recorded primitive roots, the integers are **30 at 199** (\(8\bmod11\)) and **58 at 911** (\(6\bmod13\)). For \(\chi=(-7/\cdot)\) the twisted Fourier primitive is \(\sum_j\chi(j)F_E(x+j/7)/(i\sqrt7)\). The twist real connected period is the original imaginary period divided by \(\sqrt7\), as follows from the twist isomorphism and the rectangular period lattice. Thus summing the original level-389 minus symbols gives the connected-period plus symbol of the twist. Pairing opposite cusps and using the full period cancels the factor of two. Every pair passed the evenness test, every log histogram summed to zero by the Hecke marginal, and direct Fourier evaluations at five cusps per support agree. Good reduction at the coefficient primes makes the Manin constant a unit. Kim's Theorem 1.8(1)–(3) gives residual Selmer dimension one on the twist from the length-one unit and the vanishing empty symbol. Independently, Stein–Wuthrich already supplies the base curve's dimension two at these primes. The characters and primes of these cyclotomic certificates are distinct from the inert Heegner conductors tabulated above. [Exact bins at 11](../verified_data/frontier_twoprime_kolyvagin/twist_unit_11.txt) · [Exact bins at 13](../verified_data/frontier_twoprime_kolyvagin/twist_unit_13.txt) · [Kim, Theorem 1.8](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=7) · [PARI period conventions](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell)

## What remains at the Uniformity Wall

For a fixed Heegner field with analytic-rank-one twist, Gross–Zagier–Kolyvagin gives finite twist \(\Sha\). Thus for all but finitely many eligible ordinary \(q\) its minus Selmer dimension is one. For 389a1 and those \(q\), the rank-two Kummer sequence and Zhang's residual dimension formula yield
\[
 \exists\ c,s\text{ admissible with }\operatorname{loc}_s\kappa_c\ne0
 \quad\Longleftrightarrow\quad \Sha(E/\mathbf Q)[q]=0 .
\]
For the forward implication the empty class vanishes, so a nonzero singleton forces residual order one and plus dimension two. For the converse, the dimensions are \((2,1)\), residual primitivity gives a singleton, and Chebotarev supplies a detector. The twist of discriminant \(-7\) has analytic rank one. The rational \(\Sha(E/\mathbf Q)[q]\) term is common to every such field. Changing fields can supply the missing twist or repair a local zero, as \(q=7\) and conductor 349 illustrate. It leaves this common obstruction in place. [Twist curve and analytic rank](https://www.lmfdb.org/EllipticCurve/Q/19061/a/1) · [Database rigor for analytic rank](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q) · [Zhang, §8](https://math.mit.edu/~wz2113/math/online/Kconj.pdf#page=46)

A concrete sufficient infinitude statement is that the two minimal analytic Iwasawa degrees above occur for infinitely many ordinary \(q\), allowing a choice of eligible rank-one twist for each \(q\). Each such prime would have positive-density choices of auxiliary detectors. We verified finite instances and the exact fixed-\(q\) density at 5. Infinitude of coefficient primes satisfying that test, or satisfying the weaker necessary-and-sufficient condition above, remains open in this investigation. The bracket arithmetic, Selmer-space arguments and new reference deductions are queued for independent cross-audit.

For the fixed analytic-rank-one twist of discriminant \(-7\), an even simpler sufficient infinitude hypothesis is that \(E\) alone has cyclotomic \((\lambda_{\rm an},\mu_{\rm an})=(2,0)\) for infinitely many good ordinary \(q\). Kato and Greenberg then bound the plus dimension, and the proven finiteness of the twist's \(\Sha\) removes only finitely many \(q\) from that infinite set. The finite computations establish individual instances of the hypothesis.

## Replay

From the codex-track worktree set **BSD_GP** to a local PARI/GP executable. The following commands compare the archived outputs. Each GP subprocess is time-limited to at most 75 seconds. The numerical work uses PARI/GP 2.19.1 and Python's standard library. The source articles supply the comparison, duality, primitivity and cyclotomic theorems. The historical fixed-prime reference includes Stein's March 2011 preprint and is separately identified above.

~~~powershell
python -B verified_data/frontier_twoprime_kolyvagin/brackets/run.py --check
python -B verified_data/frontier_twoprime_kolyvagin/fields/run.py --verify
python -B verified_data/frontier_twoprime_kolyvagin/fields/extension.py --verify
python -B verified_data/frontier_twoprime_kolyvagin/run_gp.py
python -B verified_data/frontier_twoprime_kolyvagin/verify.py
~~~
