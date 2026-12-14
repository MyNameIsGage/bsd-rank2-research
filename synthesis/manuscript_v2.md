# Unified v2 manuscript: Hecke rows, ranks two and three, E₂-invariance, supersingular 389a1

Date: 2026-12-14 · Agent: Claude · Branch: `claude-track` (fast-forwarded to `main` 16a25d7 before work)

**Manuscript:** [`paper/v2/sha_hecke_rows_v2.tex`](../paper/v2/sha_hecke_rows_v2.tex). The tables are in [`paper/v2/tables/`](../paper/v2/tables/), generated from receipts.
**Checks:** [`verified_data/manuscript_v2/`](../verified_data/manuscript_v2/).

**Status: drafted, checked, compiled, and visually cross-audited (PASS).** [`paper/v2/sha_hecke_rows_v2.pdf`](../paper/v2/sha_hecke_rows_v2.pdf) has **20 pages** and was built with Tectonic 0.17.0 (XeTeX) with no LaTeX warnings, undefined references, or overfull or underfull boxes. Gemini independently audited all 8 tables against the `main` receipts (450+ checks, 0 discrepancies), verified all 26 Table 2 arithmetic hypotheses in PARI/GP (including non-squarefree `664a1, 916c1, 944e1`), checked all 16 citations, rasterized and visually inspected all 20 pages at 180 DPI via Ghostscript, and applied two LaTeX fixes (`good ordinary or multiplicative reduction at p` in §2.3 and Prop 2.1; inline `\frac{\delta}{12L}` in Theorem 4.1(1)) before rebuilding and re-verifying pages 4, 5, 10, 19, and 20.

## Structure (as requested)

1. **Introduction.** States Theorems A–D and Corollary 1.1, the method, and how this extends v1 and Stein–Wuthrich (SW) 2013.
2. **Preliminaries and the p-adic bound.**
   - Notation, including Tam_ℓ versus c_j, c_∞, Ω⁺ and Ω_E = c_∞Ω⁺, and the Manin denominator d_E.
   - The measure, Prop 2.1 (the SW bound), and Lemma 2.2 (surjectivity).
3. **Hecke-row convolution and depth reduction for ranks two and three.**
   - Lemma 3.1: general weight F, with F₂ = binom(y,2) and F₃ = binom(y,3).
   - §3.3 Hecke rows at arbitrary level (Engine B uses explicit squarefree representatives), §3.4 the paired integrator, §3.5 the raw-moment integrator.
   - The ordinary certificates: 16231, the twelve primes, 389, the rank-2 table and rank 3.
4. **Anomalous E₂-invariance (Theorem 4.1, any rank).** Includes the regulator censuses (§4.2).
5. **Supersingular primes of 389a1.**
   - Pollack's decomposition, the finite-layer lemma and the layer-reduction lemma with its carry term.
   - Galois image, and the signed certificate (Sprung Thm 1.4, Kim Thm 1.1, Iovita–Pollack Thm 6.8, plus the unit argument).
6. **Computational architecture and independent verification.** Evaluator A, Engine B (128-bit/divq, Kronecker-packed convolution, mmap) and Engine S (62-bit exact NTT with a run-time bound, Barrett reduction); built-in checks, audits, independence limits and receipts.
7. **Tables.**
   - Rank-2 exceptional pairs (26), rank 3 (3) and supersingular (28 × both signs).
   - The two censuses, small-prime audits, and row-table digests and run times.

The appendix covers reproducibility (repository, data revision, directories, toolchain) and the AI-use disclosure (back matter only).

## Changelog v1 → v2

- **Scope.**
  - v1 covered one curve (389a1): the prime 16 231, the twelve primes 48 859–49 003, and 389.
  - v2 adds:
    - 25 further rank-2 exceptional pairs. These are 23 for N ≤ 1000 with p < 50 000, of which 14 are also covered by SW Thm 1.1, plus (433a1, 78 467) and (643a1, 91 513).
    - Three rank-3 pairs with p > 1000.
    - The E₂-invariance theorem.
    - All 28 odd supersingular primes p ≤ 10⁵ of 389a1, both signs, with both signed main conjectures, μ = 0 and λ = 2.
    - Corollary 1.1: Sha(389a1)[p^∞] = 0 for every p < 49 009 and the 11 supersingular primes in (49 009, 10⁵].
- **Method.** Lemma 3.1 is stated for any weight F with p-integral Taylor coefficients, so rank 3 only changes the weights F and F′. Hecke rows are stated for arbitrary level. The raw-moment integrator is now part of the method (§3.5), with M₁ = 0 (rank 2) and M₁ = M₂ = 0 (rank 3) as self-tests.
- **Prop 2.1.** Now states the regulator hypothesis precisely: points of index prime to p in E(Q)/tors, rather than "r independent points". Rank-2 certificates use Cremona's allgens bases. The three rank-3 pairs are saturated at p because v_p(R_γ) = 1 < 2. The v = 2 row (709a1, 7) uses a Cremona basis.
- **Supersingular section.** Rewritten from the long v1 §6.
  - Both signs now use the unit argument (no finite submodules, plus control).
  - The Auslander–Buchsbaum mod-p² lemma is reduced to Remark 5.6.
  - The finite-layer proof now derives the vanishing of the second term from symmetrizing over α and β = −α. The surviving power is (−p)^{−⌊n/2⌋−1}.
- **Censuses.** v1 had only the 389a1 census to 10⁶. v2 adds the five-curve rank-2 census and the eight-curve rank-3 census to 10⁵. The E₂ theorem replaces v1's two-lift consistency check.
- **Bibliography.** Added Katz 1976 and Mazur–Tate 1991; dropped Kobayashi and Serre 1968, which are no longer cited.

## How the numbers were checked

- [`extract.py`](../verified_data/manuscript_v2/extract.py) reads every receipt and asserts its internal consistency. It then writes `facts.json` and every table body. Its checks:
  - the 24 SW pairs plus the 2 large pairs;
  - v(c₂) = v(R); engine A = engine B mod p²; paired = raw; M₁ (and M₂) = 0;
  - Tam·ε·R = c mod p²;
  - the supersingular units and digits;
  - the census sums;
  - the twelve-prime c₂ against the three `c2_mod_q.json` receipts;
  - the 16 231 split (coarse + p·correction).
- [`arith_checks.gp`](../verified_data/manuscript_v2/arith_checks.gp) ([log](../verified_data/manuscript_v2/arith_checks.log)) independently recomputes the arithmetic facts used in the proofs. **All checks passed.** They cover:
  - a_p, Tam, c_∞, torsion, squarefree conductor and isogeny-class size;
  - the Lemma 2.2 witnesses;
  - the list of 28 supersingular primes and the prime counts in Corollary 1.1;
  - primality of the NTT modulus.
- [`twelve_check.gp`](../verified_data/manuscript_v2/twelve_check.gp) ([log](../verified_data/manuscript_v2/twelve_check.log)) recomputes, from the curve, a_p, the Euler factor, R_γ mod p (`ellpadicregulator`), the witness and the BSD relation for all twelve primes 48 859–49 003. **12/12 rows match** v1's table, and c₂ matches the receipts.
- [`check_numbers.py`](../verified_data/manuscript_v2/check_numbers.py) checks every integer in the hand-written text against facts.json or a commented source whitelist. **0 unexplained numbers.**
  - Integers 0–30 are not checked automatically. The small counts in the prose (13 packets, 30/50 GP paths, 12 entries, 9 of 12, the 21 E₂ test pairs) were checked by hand against the cited reports.
- [`lint_tex.py`](../verified_data/manuscript_v2/lint_tex.py) does a structural lint. **OK.** It checks:
  - braces, environments and math delimiters;
  - refs and labels, and cites and bibitems (16/16);
  - that each generated table row matches its tabular's column count;
  - that every appendix path exists;
  - that no agent or board vocabulary appears before the acknowledgements.

## Evidence levels the paper keeps distinct

- c₂⁺ for p < 49 009 is supported by three implementations plus engine S. c₂⁻ at 107 is supported by two implementations plus direct PARI evaluation. From 2957 up, and for both signs above 49 009, there is a single engine plus the BSD regulator diagnostic. Remark 5.7 says this explicitly.
- Hashes and run times are quoted as recorded in the receipts.
- The supersingular `summary_sha256` field (86a9e7f8…) is **not** the SHA-256 of the file. That file's hash depends on the checkout's line endings: a45684c0… in this CRLF working tree, 295a2df8… for the committed LF blob. So the paper quotes no text-file hash, only the Manin-table digest recorded in the receipts.

## Open items and caveats (must be resolved before Zenodo v2 or journal use)

1. **Visual check of the PDF (COMPLETED — PASS, Gemini 2026-12-14).** All 20 pages rasterized at 180 DPI via Ghostscript and inspected visually: uppercased title and running head, 12-column rank-3 table (Table 3, p. 16), two-block 28-prime supersingular table (Table 4, p. 17), Appendix A and References (pp. 19–20) all render cleanly with zero clipping or overflow. Rebuilt pages 4, 5, 10, 19, and 20 re-verified after the §2.3/Prop 2.1 and Theorem 4.1(1) fixes.
2. **Cross-audit status.** RC-2 (Theorem C), the rank-3 certificates, the >50k certificates and the 28-prime supersingular result are still READY FOR CROSS-AUDIT on the board, not VERIFIED. The paper states each theorem with proof, but the board status should be settled first.
3. **Sources read.** Katz 1976 and Mazur–Tate 1991 are cited, not re-read, for σ-integrality and E₂-integrality. Sprung Thm 1.4 was read at source in the SS-6 audit. No literature search was done for later treatments of the pairs above 1000.
4. **Zenodo and submission.** Zenodo is already at v3 (concept DOI 10.5281/zenodo.24754589), and the focused v1 note is under submission at Math. Comp. v2 should be a new Zenodo version only after a decision on how it relates to that submission. The bibitem `v1` cites the concept DOI.
5. **Not done.** The engine run at (5077a1, 661) is still open. It is in the SW Thm 1.1 range, and the paper says it was not run.
