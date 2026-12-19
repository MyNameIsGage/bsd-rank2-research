# Exact tame Mazur–Tate coefficients in ranks three and four and an audit of two normalization formulas

## Arithmetic results

**[VERIFIED NUMERICALLY]** For \(E=234446\mathrm a1\), \(q=157\), \(r=1571\) and primitive root \(g=2\), the full-period coefficients in degrees zero through four are **\((0,0,0,0,104)\bmod157\)**. The [arithmetic replay](../experiments/moonshot_wave4/replay.txt) reproduced the saved data for all 19 models, 402 tame rows, the determinant and supersingular calculations, and 18 independent scale comparisons. The [summary](../experiments/moonshot_wave4/summary.txt) also records the separate checks on the saved Lean output.

**[CITED]** Write \(d=\operatorname{rank}E(\mathbf Q)\), \(\Omega=c_\infty\Omega_0\) with \(\Omega_0\) the connected real period, and \(s(a/r)\) for the [PARI plus symbol](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#msfromell) from infinity. For good \(r\equiv1\bmod q\), use \(Y=\sigma_g^{-1}-1\) in \(\mathbf F_q[C_q]\). Non-split means \(\dim_{\mathbf F_q}E(\mathbf F_r)[q]<2\). Define
\[
 c_k=\sum_{a=1}^{(r-1)/2}\frac{2s(a/r)}{c_\infty}
 \binom{[-\log_g a]_q}{k}\pmod q,\qquad [x]_q\in\{0,\ldots,q-1\}.
\]

**[VERIFIED NUMERICALLY]** The [rank-four certificate](../experiments/moonshot_wave4/234446a1.json) uses 6,095,480 integer Fourier coefficients. All 785 paired values were enclosed individually, with 709 nonzero. The unreduced sums were \(0,-157,-46001,-2311197,-66011802\). Thus the lower coefficients vanish **modulo 157**. The connected-period fourth coefficient is 51. The local group has order 1616, \(v_{157}(r-1)=1\), and \(J=1,\ \det H=53\bmod157\). The [enclosure proof](../experiments/moonshot_wave4/README.md) gives the lattice and truncation bounds. Recognition uses integer inequalities throughout.

**[VERIFIED NUMERICALLY]** The degree-\(d\) coefficient was nonzero in 16 of 21 rank-four rows and 191 of 220 non-split rank-three rows. All lower coefficients vanished modulo the respective primes. The one split rank-three row, \(16811\mathrm a1\) at \((5,401)\), is excluded. The table reports the non-split rank-three sample. Individual conductor bounds are recorded in each model file.

| Curve | Nonzero / tested | Selected \((q,r,g)\) | Full-period \(c_3\) |
|---|---:|---|---:|
| 5077a1 | 41 / 50 | (661, 3967, 6) | 57 |
| 11197a1 | 45 / 50 | (661, 3967, 6) | 460 |
| 16811a1 | 44 / 50 | (2909, 52363, 5) | 1350 |
| 18562c1 | 43 / 51 | (1553, 9319, 3) | 559 |
| 18745a1 | 1 / 1 | (21433, 85733, 2) | 3687 |
| 196794bj1 | 17 / 18 | (5, 11, 2) | 3 |

## Published results and their consequences

**[CITED]** [Ota (2018)](https://doi.org/10.1353/ajm.2018.0012), [Theorems 1.2 and 1.5, Remark 6.5 in the author version](https://arxiv.org/pdf/1509.00682#page=3), gives augmentation divisibility and a leading-term criterion for cyclic local \(q\)-torsion, including the trivial group. With \(R=\mathbf Z_{(q)}\), the hypotheses used here are non-CM, surjective \(q\)-adic representation, \(q\ge d\) and \(q\nmid6N\#E(\mathbf F_q)\prod c_\ell\). [Ota (2023), Theorem 1.1](https://www.numdam.org/item/10.5802/aif.3557.pdf#page=3) is a published rank theorem giving the augmentation bound \(\min(q, r_f)\) in terms of Selmer corank \(r_f\) under its own hypotheses. The leading-term implication used here comes from the 2018 paper.

**[PROVED]** Under the 2018 hypotheses with \(d<q\), the degree-\(q\) projection modulo \(q\) sends \(I^{d+1}+qI^d\) into \((Y^{d+1})\). Consequently \(c_d\ne0\) detects a nonzero class in the source graded quotient modulo \(q\), since \(\mathbf F_q[C_q]=\mathbf F_q[Y]/(Y^q)\). Inversion and the real-period factors, which are units here, preserve nonvanishing. Ota's criterion then gives \(\mathrm{Sha}(E/\mathbf Q)[q]=0\), hence \(\mathrm{Sha}[q^\infty]=0\).

**[VERIFIED NUMERICALLY] [PROVED]** The [local checks](../experiments/moonshot_wave4/local.txt) verify these hypotheses for the rank-four example and the displayed rows for 5077a1, 16811a1, 18562c1 and 18745a1. Each has a multiplicative prime with discriminant valuation prime to \(q\), excluding CM. Tate uniformization there, after at most an unramified quadratic extension, gives all upper unipotents over \(\mathbf Z_q\). The recorded irreducible Frobenius moves the fixed line modulo \(q\). The two lines give a basis in which conjugation supplies the opposite unipotents. These generate \(\mathrm{SL}_2(\mathbf Z_q)\), and the cyclotomic determinant is surjective. Thus the preceding implication applies to these five pairs. This establishes fixed-prime conclusions only.

## Congruent symbols and the interpretation of vanishing

**[VERIFIED NUMERICALLY] [PROVED]** For \(1058\mathrm d1\) and \(1058\mathrm c1\) the symbol values on [277 common path generators](../experiments/moonshot_wave4/shadow.txt) have denominators dividing two and satisfy \(s_d=2s_c\bmod5\) on every generator. Both real loci are connected. Weight-two symbols are invariant under \(\Gamma_0(1058)\), and the [paths generate the degree-zero divisor module](https://pari.math.u-bordeaux.fr/dochtml/html/Modular_symbols.html#mspathgens) over its group ring. Linearity extends the congruence to every path and hence every real tame projection. The first curve has rank zero and the second rank two.

**[CITED] [PROVED] [VERIFIED NUMERICALLY]** [Fisher, §15.4](https://arxiv.org/pdf/math/0610403#page=40) constructs a subgroup of order 25 in \(\mathrm{Sha}(1058\mathrm d1)[5]\). The constant term is \((a_r-2)L(E,1)/\Omega\) by the Hecke relation. The exact ratios are [25 on 1058d1](../experiments/moonshot_wave4/1058d1.json) and [5 on 3219a1](../experiments/moonshot_wave4/N3219.json), with Tamagawa products 1 and 5 and trivial torsion. [Creutz–Miller, Theorem 1.1](https://arxiv.org/pdf/1105.4018#page=2) gives total Sha orders 25 and 1. Thus both constant terms vanish modulo 5 for every good \(r\). The divided constant \(c_0^{\rm int}/5\bmod5\) distinguishes them whenever \(5\nmid\#E_{3219}(\mathbf F_r)\).

**[VERIFIED NUMERICALLY] [PROVED]** For \(196794\mathrm{cd}1\) and \(196794\mathrm{bj}1\) the [Fourier coefficients](../experiments/moonshot_wave4/shadow.txt) agree modulo 5 through the weight-two Sturm bound 73,080. Sturm's theorem and Brauer–Nesbitt identify the residual representations, since Frobenius at 7 has nonsquare discriminant modulo 5. Both have good reduction at 5 and Tamagawa products prime to 5. [Česnavičius, Theorem 1.1](https://arxiv.org/pdf/1301.4724#page=2) therefore identifies the 5-Selmer groups. Ranks one and three and trivial torsion imply \(\dim\mathrm{Sha}(196794\mathrm{cd}1)[5]\ge2\). The [local tests](../experiments/moonshot_wave4/local.txt) and Ota's criterion force \(c_1=0\) at **every** good non-split \(r\equiv1\bmod5\) on the rank-one curve.

**[FALSIFIED] [VERIFIED NUMERICALLY]** Nontrivial \(\mathrm{Sha}[5]\) does not force the entire projected element to vanish. Among all 18 eligible primes through 401, \(1058\mathrm d1\) had 16 nonzero quadratic coefficients and no zero polynomial. On \(196794\mathrm{cd}1\) the cubic coefficient was nonzero 17 times, and the polynomial vanished only at 241. All 1,625 paired values in this sample agreed modulo 5 with \(196794\mathrm{bj}1\). On \(1141\mathrm a1\), despite a Tamagawa number of 5 at 7, 16 of 18 quadratic coefficients were nonzero.

## Determinant normalization

**[PROVED]** If the first nonzero term is \(c_dY^d\), inversion sends it to \((-1)^dc_dY^d\). The Fricke involution \(a\mapsto-(Na)^{-1}\) adds a group translation, whose augmentation is one, and the factor \(w(E)\). Comparing coefficients imposes \(w(E)=(-1)^d\) for odd \(q\). It leaves the scale of \(c_d\) undetermined. Simultaneous change of primitive root from \(g\) to \(g^u\) scales the leading coefficient and the determinant of logarithmic heights by \(u^{-d}\). Inverting only the symbol coordinate changes the comparison in odd degree.

**[CITED] [CONJECTURE / LEAD]** The refined formula discussed in [Burns–Kurihara–Sano (2025)](https://doi.org/10.1093/imrn/rnaf012), [§2, author version](https://arxiv.org/pdf/2103.11535#page=8), carries \((-1)^{\nu(m)}\) at squarefree conductor \(m\). The trivial Gauss sum is \(\mu(m)\), giving \(-1\) at one prime. In rank zero the Hecke factor \(a_r-2\equiv-\#E(\mathbf F_r)\pmod q\) gives this sign directly. In positive rank the general normalized leading-term identity remains conjectural. In particular, Hypothesis 2.2 of that comparison excludes the case \(q\mid\#E(\mathbf F_r)\).

**[PROVED]** Put \(D=E(\mathbf F_r)\oplus\bigoplus_{\ell\mid N}\Phi_\ell\), \(B=\ker(E(\mathbf Q)\to D)\), \(J=[D:\operatorname{im}E(\mathbf Q)]\) and \(t=\#E(\mathbf Q)_{\rm tors}\). When torsion injects into \(D\), the projected lattice of \(B\) in the free quotient has index \(\#D/(Jt)\). For \(q\nmid\#D\), extending the pairing modulo \(q\) to the free lattice thus gives \(J\det H=(\#D/t)\det H_{\rm free}\) in positive orientation. The usual factor \(\#D/t^2\) consequently requires **one further division by \(t\)** when using the unweighted mixed matrix \(H=(h(P_i,B_j))\).

**[FALSIFIED] [VERIFIED NUMERICALLY]** The extension \(c_d=-\#\mathrm{Sha}\,J\det H\) to arbitrary torsion fails. On \(1088\mathrm j1\) at \((q,r)=(11,23)\), the [exact calculation](../experiments/moonshot_wave4/sign.txt) gives \(J=1,\det H=6,c_2=8\). It would require \(\#\mathrm{Sha}\equiv6\bmod11\), a nonsquare, contrary to [Cassels's alternating pairing](https://www.maths.tcd.ie/EMIS/journals/Annals/150_3/poonen.pdf#page=1) for any finite Sha. The same obstruction occurs on \(4123\mathrm c1\) at \((43,173)\), with implied residue 29. No assumption of total Sha finiteness is needed to exclude every finite square order.

**[VERIFIED NUMERICALLY] [PROVED]** In rank zero, \(17\mathrm a1\) at \((5,11)\) has \(t=4,\ J=12,\ L(E,1)/\Omega=1/4,\ \#\mathrm{Sha}=1\) by the [receipt](../experiments/moonshot_wave4/17a1.json) and Creutz–Miller. With empty determinant one, \(c_0=2=J\ne-J\bmod5\).

**[VERIFIED NUMERICALLY]** On \(3264\mathrm i2\), \(t=4\equiv-1\bmod5\). At \(r=11,31\), \(c_2=J\det H=2,3\), respectively. All twelve [matrix comparisons](../experiments/moonshot_wave4/sign.txt) agree with \(-J\det H/t\) for the specified [generators](https://raw.githubusercontent.com/JohnCremona/ecdata/master/allgens/allgens.00000-09999). This comparison uses a unit Sha multiplier of one. It establishes neither the total Sha orders nor a sign failure on the original torsion-free examples.

## Supersingular normalization and formal verification

**[FALSIFIED] [VERIFIED NUMERICALLY]** The first-layer formula in Wave 3 §2.1 (reviewed file SHA-256 prefix a66a9ce61d2e) omits a unit factor. For \(a_p=0\), the stated prediction modulo \(p\) is \(c_\infty R_{\gamma,\omega}\#\mathrm{Sha}[p^\infty]\). Its possible values are 0 and 3 on both \(794\mathrm a1/11\) and \(446\mathrm d1/19\). With cyclotomic generator \(1+p\), the connected-period quadratic sums are respectively \(-38\) and \(-1286\), both giving **6**. The [regulator calculations](../experiments/moonshot_wave4/audit.txt) agree at two precisions, and [independent enclosures](../experiments/moonshot_wave4/calibrate.json) reproduce both bin vectors. Both Tamagawa products are 2. Multiplication by the corresponding Tamagawa product restores agreement on all seven affected rows with the remaining multiplier set to one. This discrepancy concerns leading residues. The mixing matrix still has unit determinant \(-(p+1)^2\).

**[PROVED] [VERIFIED NUMERICALLY]** The conditional rank-two [Lean theorem](../RankTwoBSD/RankTwoBSD/BullachHonnor.lean) no longer requires splitting in RayPrime. SplitPrime retains both stronger conditions. The [build](../experiments/moonshot_wave4/lean/build.txt) and [axiom audit](../experiments/moonshot_wave4/lean/audit.txt) passed for 43 selected declarations with standard axioms only and no proof placeholders. The arithmetic restriction and Fitting inclusion remain hypotheses.

**[CITED] Preprint dependencies.** [Bullach–Honnor v1, Theorem 1.4(b)](https://arxiv.org/pdf/2511.07203v1) and its cited Bullach–Burns preprint, Corollary 9.6(i), concern the alternative Fitting-ideal argument. Neither is used in the integer certificates or the applications of Ota (2018).

**[CONJECTURE / LEAD]** For the two curves of conductor 196794 above, the paired full-period symbols agree modulo 5 at every unit numerator of every good prime denominator \(r\equiv1\bmod5\). A single discrepant numerator with \(r>401\) refutes this extension of the sample.
