# Lean audit of the split-prime witness and mixed height

30 November 2026 · Task 2 · Ready for independent cross-audit

For one specified pair of primes \(q,r\), Lean proves that a nonzero tame quadratic digit implies that the rational Kummer image fills the residual Selmer group and \(\Sha(E/\mathbf Q)[q^\infty]=0\), given the Ota–Rubin comparison hypotheses below. A separate algebraic theorem proves \(J\operatorname{disc}^{\mathrm{MT}}_r(P,Q)=w_r^2\) in \(\mathbf F_q\) in the normalization for 389a1. The witness theorem and the height theorem are independent. [Witness module](../RankTwoBSD/RankTwoBSD/TameWitness.lean) · [Height module](../RankTwoBSD/RankTwoBSD/SplitHeight.lean)

## From one witness to classical Sha

Write \(S=\mathrm{Sel}_q(E/\mathbf Q)\). The `SplitPrime` record requires a prime \(q>3\), good reduction of the given model at \(q,r\), \(r\ne q\), \(q^2\mid r-1\), and trivial local action on \(E[q]\) at \(r\). Given an inverse-log table and reduced plus-symbols on \((\mathbf Z/r)^\times\), `quadraticMoment` sums \(\binom{(-\log_g a\bmod q)}2 M^+(a/r)\) in \(\mathbf F_q\), with representatives in \([0,q-1]\). Identifying the supplied tables with a primitive root and the component-period symbols of a curve is arithmetic input. [Moment and eligibility definitions](../RankTwoBSD/RankTwoBSD/TameWitness.lean)

| Supplied to Lean | What Lean deduces |
| --- | --- |
| A descended class, the point-first Ota evaluation of its localization at \(q\), and \(h_r\ne0\) | The descended class is nonzero. |
| A coordinate on the finite Kummer line at \(q\), a plane at \(r\), point reciprocity, and \(h_r\ne0\) | Every Selmer class strict at \(r\) is also strict at \(q\). |
| Under Selmer excess, the mixed derivative comparison produces a global pairing with one nonzero local contribution from a nonzero strict class. Global reciprocity makes the sum of local contributions zero. | Such a class cannot exist. Under excess the Selmer space would inject into the plane at \(r\), giving the contradiction \(\dim S\le2<\dim S\). |
| A finite-dimensional residual Selmer space, \(\dim_{\mathbf F_q}E(\mathbf Q)/q=2\), and the package’s arithmetic short exact Kummer sequence | The injected Kummer image exhausts \(S\). Exactness and surjectivity kill \(\Sha[q]\). Induction on the exponent kills every element of the classical Sha carrier annihilated by a power of \(q\). |

The geometric point models, local connecting maps, and arithmetic exactness are inputs to the existing package. The main Euler-system obligation is `Comparisons.mixedComparison`. It includes auxiliary-prime selection and the lower and higher derivative comparisons needed for the one-term contradiction. Constructing these inputs for a particular curve and prime remains arithmetic work. The project’s Ota–Rubin audit discusses \(q=7,11,13\) on 389a1 and flags the cyclicity condition at the *added* prime. Its alternative Fitting-ideal argument cites a Bullach–Honnor preprint. This Lean deduction uses the mixed derivative route. It requires neither finiteness of Sha nor a supply of witnesses over varying \(q\). [Arithmetic carriers](../RankTwoBSD/RankTwoBSD/Arithmetic.lean) · [Ota–Rubin argument and independent preprint route](ota_rubin_audit.md#non-circularity-audit-on-389a1) · [Ota’s paper](https://arxiv.org/abs/1509.00682)

## The mixed height determinant

Write \(D=E(\mathbf F_r)\), \(\bar A\) for the image of rational points, and \(J=[D:\bar A]\). In a symplectic basis, the two columns of \(V\bmod q\) are the Kummer vectors of \(P,Q\), so their alternating pairing is \(w_r=\det(\bar V)\). The rows of \(H\) use \(P,Q\), and the columns use an oriented basis of the strict lattice. In the trivial rational-torsion and component-group normalization, its determinant is the residual Mazur–Tate discriminant. [Geometric conventions and the finite-group proof](mazur_tate_converse.md#the-arithmetic-quantity-and-the-analytic-coefficient) · [Integral lattice comparison](equation_star_proof.md)

- **Independent columns.** The input is an integral presentation over a domain with \(C=\mathrm{Fr}_r-1\), strict-basis matrix \(U\), and division matrix \(S\). It satisfies \(CS=VU\), \(\det C=J\det U\), and \(\det U\ne0\). Lean takes determinants and cancels \(\det U\) *in the domain*, obtaining \(J\det S=\det V\). The arithmetic height comparison supplies \(H=\pm\bar V^{\mathsf T}\Omega\bar S\) with one common sign and the standard symplectic matrix \(\Omega\). Lean proves \(\det\Omega=1\), removes the common sign in dimension two, and obtains \(\bar J\det H=w_r^2\). This works even when \(q\mid\det U\).
- **Dependent columns.** The finite-group input is a surjective residual Kummer map from \(D\) to the plane taking \(\bar A\) into the column span. Lean proves \(q\mid J\) when \(w_r=0\). Indeed, \(Jx\in\bar A\) for all \(x\in D\), so if \(J\) were invertible modulo \(q\), the columns would span the plane. Divisibility by \(q\) gives zero on both sides for any \(H\).

Applying this identity to a specified elliptic curve requires identifying its Tate lattice, Weil pairing and biextension height with these coordinates. Comparing \(h_r\) with \(w_r^2\) requires a further analytic argument. Curves with nontrivial component or torsion weights require the corresponding normalization. [Height comparison and general weights](split_prime_leading_unit_proof.md#the-residual-height-at-a-good-split-prime)

## Build and replay

The research worktree initially contained the earlier verification log. The package now lives at `RankTwoBSD/`. Its thirteen original library modules, Lake manifest, Lake configuration, and toolchain pin were byte-compared with the handoff’s released sources. The package root exports both new modules. The build used Lean 4.36.0 and mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, with the nine dependency checkouts at their manifest revisions. The replay cleans the package’s own build output and reuses the pinned dependency cache. [Original release receipt](../verified_data/review_lean_audit.log) · [Build receipt](../verified_data/lean_witness_audit/build.log)

With the pinned toolchain on `PATH`, run this from the repository root. The package README gives the mathlib cache command for a fresh machine. [Package instructions](../RankTwoBSD/README.md#build-and-inspect)

```sh
python -B verified_data/lean_witness_audit/verify.py
```

The verifier runs `lake build`, builds `RankTwoBSD.Examples`, and runs `Audit.lean` with warnings treated as errors. All three commands exited 0. For each of the nine new theorems, the transitive axiom list contains exactly `propext`, `Classical.choice`, and `Quot.sound`. The signatures and structure fields in the receipt display the arithmetic hypotheses separately. [Executable audit](../RankTwoBSD/Audit.lean) · [Axiom receipt](../verified_data/lean_witness_audit/audit.log) · [Lean axiom reference](https://lean-lang.org/doc/reference/latest/Axioms/)

Lean also rechecked the following residual arithmetic on 389a1 at \(q=5\). The matrices, indices, and Weil coordinates are inputs from the earlier finite-field computation. The second row has \(v_5(\#D)=5\). [Recorded arithmetic inputs](../verified_data/equation_star/witnesses.json)

| \(r\) | Rows of \(H\) | \(J\) | \(\det H\bmod 5\) | \(J\det H=w_r^2\bmod 5\) |
| ---: | --- | ---: | ---: | --- |
| 303551 | \((4,2),(4,4)\) | 2 | 3 | \(2\cdot3=1^2=1\) |
| 762901 | \((3,4),(1,1)\) | 1 | 4 | \(1\cdot4=2^2=4\) |
