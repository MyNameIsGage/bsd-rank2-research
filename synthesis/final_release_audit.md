# Final release audit

1 December 2026 · Codex · ready for independent mathematical cross-audit

The release adds two conditional Lean theorems and incorporates four arithmetic results into the [preprint](../paper/rank2_bsd_389a1.pdf). The accompanying checks recomputed the local data for 38 two-prime brackets, the height normalization on 1058c1, the 2-descent on 17 rank-two models, and ten anomalous rank-zero PARI outputs. [Arithmetic results](../verified_data/final_release_audit/arithmetic.json) · [Full-precision p-adic results](../verified_data/final_release_audit/padic_replay.json)

## What Lean proves

Fix a single basis of the entire residual classical Selmer group of dimension \(k\). At two \(k\)-prime supports let \(U_0,U\) represent the localizations in that basis. The local Tate weights \(b_i\) are units. For each support Lean computes
\[
 D=\det(U^{\mathsf T}\operatorname{diag}(b_i)U)=(\det U)^2\prod_i b_i.
\]
Choose a reference with injective localization and \(\delta_0\ne0\). At transverse supports the two sections on a supplied core path satisfy the same edge transport. Their cross product is therefore invariant, and the shared endpoint normalization factors cancel to give \(\delta D_0=\delta_0D\). At a singular support, a nonzero digit would force the singular projection on the core line to be nonzero. Its kernel would then be zero, although the strict localization kernel embeds in that kernel. Together these arguments give \(\delta=(\delta_0/D_0)D\) and \(\delta\ne0\) exactly when localization is injective. The theorem includes the zero-dimensional matrix. The scalar is relative to the chosen reference. Its absolute BSD normalization and the signed value of an individual Cassels–Tate pairing require additional arithmetic. [Matrix theorem and Selmer specialization](../RankTwoBSD/RankTwoBSD/SelmerDeterminant.lean)

For the length law write \(C=\prod_{\ell}c_\ell\). Supply the residual content inclusion \(C\bmod q\in(\delta_I:I)\), and suppose \(q\nmid C\). Then some eligible finite support has a nonzero digit. Lean takes the least cardinality of such a support, including the empty support. Every proper subset of a minimizer has zero digit. A localization isomorphism at divisibility-minimal supports identifies this cardinality with \(\dim\operatorname{Sel}_q\). Exactness of the rational Kummer sequence and \(\dim(E(\mathbf Q)/qE(\mathbf Q))=\operatorname{rank}E(\mathbf Q)\) now give
\[
 k_{\min}=\operatorname{rank}E(\mathbf Q)+\dim_{\mathbf F_q}\Sha(E/\mathbf Q)[q].
\]
The arithmetic specialization also proves the rational-point dimension identification. Given a surjection of the rational points onto a free integral group of rank \(r\) with finite kernel, absence of rational \(q\)-torsion makes multiplication by \(q\) bijective on that kernel. Reduction modulo \(q\) then identifies the two quotients. Full finiteness of \(\Sha\) is unnecessary. A separate lemma uses the *reverse* content inclusion to deduce that all digits vanish when \(q\mid C\). In that case there is no unit support to minimize. [Lean statements and hypotheses](../RankTwoBSD/RankTwoBSD/SelmerDeterminant.lean)

The formal arithmetic specialization accepts local Kummer maps, a common Selmer basis and localization maps. A reference unit, core projection or vanishing, graph transport, and the reciprocity and cofactor endpoint comparisons are inputs. For the length law the content assertion, Kummer exactness, Mordell–Weil presentation (or residual point dimension) and divisor-minimal localization isomorphism are explicit inputs. Sakamoto's Theorem 1.5 supplies the last isomorphism for his cyclic-local auxiliary primes under the stated ordinary, nonanomalous, residual-surjectivity and Tamagawa hypotheses at \(q>3\). Kim's trace-defined family can also contain two-dimensional local quotients. An application to that family needs a separate argument. The Castella–Sano Tamagawa comparison is an external preprint with additional hypotheses. The supersingular benchmark at 3 has its own argument. [Sakamoto, Definition 1.4 and Theorem 1.5](https://ems.press/content/serial-article-files/29299?nt=1#page=3) · [Kim, Theorem 1.8](https://preprint.press.jhu.edu/ajm/sites/default/files/AJM-kim.pdf#page=7) · [Castella–Sano, Theorem B](https://arxiv.org/html/2601.14504v1#S1.SS1)

## Arithmetic checks

| Result | Fresh check | Scope |
|---|---|---|
| Two-prime Kolyvagin brackets on 389a1 | Over \(\mathbf Q(\sqrt{-7})\) at \(q=5\), 26 brackets at \(19b\) survived at both primes, four only at \(b\), and eight vanished. This exhausts the 38 eligible \(b\ne19\) up to 10,000. | PARI and a separate finite-field implementation agree on local points and divisibility. The global conclusion uses the conductor-19 reference, finite–singular comparison, reciprocity and the zero strict minus kernel. The coordinates are projective. |
| Historical height on 1058c1 | In the stated basis and formal coordinate \(\theta=\gamma-\gamma^{-1}\), \(G_\theta=(34,6;6,13)\bmod125\). The printed matrix is \((33,105;105,83)\). Their determinants are 31 and 89. The transcript reproduced at working precisions 8 and 12. | Every integral unimodular basis change preserves the determinant, as does an overall sign in dimension two. A basis change to \((P,P+Q)\) and a scalar congruent to 6 reproduce the print. The original computation remains underdetermined. The benchmark 1050c1 has rank zero and empty regulator 1. |
| The factor of two in PARI/GP 2.19.1 | Of 62 usable good ordinary rank-zero rows, ten even-conductor cases returned twice the analytic Sha order modulo \(p^4\). The other 52 included 46 even conductors. The ten doubled residues held to all returned digits on replay, nine modulo \(p^8\) and 384g2 modulo \(5^6\). On rank-one 2704a1 the regulator-normalized output was \(2\bmod p^6\) at 3, 5 and 7. | The original survey had another 51 memory failures. The controls preserve the odd-prime valuations and show that even conductor alone cannot predict the factor. Its general cause remains undetermined. |
| Seventeen rank-two curves above conductor 500,000 | Recomputed each conductor, verified its minimal model, obtained rank bounds \([2,2]\), rational torsion order 1 and four 2-Selmer generators on every curve. The conductors span 24,493,528 to 296,278,350. | The exact Kummer sequence gives \(\Sha[2]\simeq(\mathbf Z/2)^2\) for each curve. Order four for the entire group is the analytic prediction. The 17 extend the project's benchmark and come from a selected sample of 16,706 curves. |

The bracket replay also checked the zero rows, including the prime 509, and compared all 38 projective pairs against the class table. The historical archive gives both the independent height method and the historical basis evidence. The PARI manual describes the interpretation of the cover basis returned by its 2-descent. [Class table](../verified_data/frontier_twoprime_kolyvagin/classes.csv) · [Height derivation and competing reconstructions](../verified_data/frontier_cassels_tate_sign/height/README.md) · [Historical records](../verified_data/frontier_cassels_tate_sign/history_sources/README.md) · [PARI descent documentation](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Elliptic_curves.html#ell2cover)

## Reproduction and cross-audit

The clean default build of RankTwoBSD passed on Lean 4.36.0, followed by the examples target and the warnings-as-errors audit. All nine pinned dependency checkouts matched their manifest revisions. The checker scanned all 18 project Lean sources for proof placeholders and axiom declarations. The audit examined 29 transitive axiom lists, including nine for this release. The only reported axioms were `propext`, `Classical.choice` and `Quot.sound`. [Build and theorem transcript](../verified_data/final_release_audit/lean.log)

From the repository root, use the pinned Lean toolchain on PATH and set BSD_GP to the PARI executable.

~~~sh
python -B verified_data/final_release_audit/lean_check.py
python -B verified_data/final_release_audit/arithmetic.py
python -B verified_data/final_release_audit/padic_replay.py
python -B verified_data/paper_build/build.py --engine tectonic --only-cached
python -B verified_data/frontier_kolyvagin_and_preprint/verify_pdf.py
python -B verified_data/final_release_audit/check_paper.py
~~~

Tectonic 0.17.0 built the 25-page PDF with a cached bundle. All 25 pages passed the text and margin checks, and all 26 cross-reference labels and 25 cited sources resolved. The PDF verifier requires Poppler, Pillow and pypdf. The source-to-receipt check compares all 17 printed conductor/model pairs with the new descent data. [Build metadata](../verified_data/paper_build/build.json) · [Per-page verification](../verified_data/paper_build/pdf_check.json) · [Lean transcript](../verified_data/final_release_audit/lean.log)

The arithmetic replay and an independent reading of the new Lean signatures are complete. The paper records which historical results had already received peer checks. External mathematical cross-audit remains open for the identification of the cofactor and reciprocity inputs with the arithmetic Kurihara system, the global bracket deductions, the conductor-19 transfer, and the marked Cassels–Tate squares. On the two marked 5-Selmer planes a determinant identifies \(t^2\), which leaves the individual signs open. The release proves no varying-prime finiteness statement. [Manuscript and cross-audit status](../paper/rank2_bsd_389a1.tex) · [Research board](../BOARD.md)
