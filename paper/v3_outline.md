# Manuscript v3 Outline — Option C Companion Paper Split (Paper 1 Scope Lock)

**Approved Architecture (2026-12-19):** **Option C (Companion Paper Split)** following [`audit/publication_readiness_audit.md`](../audit/publication_readiness_audit.md).  
**Paper 1 Target Venue:** *Mathematics of Computation* resubmission & Zenodo **`10.5281/zenodo.25246486` v2.0** (successor to unified v2 [`paper/v2/sha_hecke_rows_v2.tex`](v2/sha_hecke_rows_v2.tex), 20 pp.). *(Note: Zenodo concept DOI `10.5281/zenodo.24754589` / v1 `24754590` / v3 `25055995` remains strictly reserved for the focused `389a1 / 16231` note [`paper/sha389_p16231_focused.tex`](sha389_p16231_focused.tex).)*  
**Paper 1 Epistemic Guarantee:** **Strictly zero unrefereed preprint dependencies** (`BullachHonnor2025`, `BullachBurns2025`, `CastellaSano2026`, and `CalongeFabregat2026` are completely excluded from Paper 1).  
**Target Length:** ~32–36 pp. in LaTeX (Tectonic / pdfLaTeX, zero warnings).  
**Supporting Artifacts:** [`paper/v3_references.bib`](v3_references.bib) (40 verified entries, all Paper 1 citations complete), [`paper/figures/generate_figures.py`](figures/generate_figures.py) (`fig1`–`fig3.{pdf,svg}` reproduced deterministically from committed receipts), and [`paper/v3_theorem_artifact_map.md`](v3_theorem_artifact_map.md) (full corpus theorem–artifact map spanning Papers 1 & 2).

---

## 1. Paper 1 Locked Scope (Immediate Drafting Target)

### Core Modules (100% Cross-Audited, Zero Preprints)
1. **v2 Baseline (`paper/v2/sha_hecke_rows_v2.tex`, published `10.5281/zenodo.25246486`):** 26 ordinary rank-2 certificates (`389a1` at `16231` & `48859`–`49003`, `433a1/78467`, `643a1/91513`, etc.), 3 rank-3 certificates above 1000 (`16811a1/2909`, `18562c1/1553`, `18745a1/21433`), all 28 supersingular primes of `389a1` $\le 10^5$, and Corollary $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$ for all $p < 49{,}009$.
2. **Exp 3 + 3B — Arbitrary-Rank Depth Reduction mod $p^2$ & Rank-4 Certificate (`experiments/arbitrary_rank_reduction/`):** Sharp freezing depth $3 + \lfloor\log_p r\rfloor$, division-free $(y^{\underline r}, (y^{\underline r})')$ recurrence, depth-3 $\to$ depth-2 collapse ($1 \le r < p$), shifted formula ($r \ge p$), exact Stirling conversion, and $\Sha(234446\mathrm{a}1/\mathbb{Q})[157^\infty] = 0$ ($c_4 \equiv 5338 = 34 \cdot 157 \pmod{157^2}$, 12,246 parents; Claude PASS `b536690`, sealed `0a73bda`).
3. **Exp 7 — Higher-Precision ($\bmod p^3$) Depth Reduction (`experiments/mod_p3_depth_reduction/`):** Sharp freezing depth $4 + \lfloor\log_p r\rfloor$, scaled-derivative integrality, depth-4 $\to$ depth-2 collapse with nested/quadratic moments, CF Hecke-row extraction, and third-digit resolution of `709a1/7` ($c_2 \equiv 98 = 2 \cdot 7^2 \pmod{343}$; Claude PASS `b61463d` + Gemini Addendum PASS).
4. **Exp 1 + Exp 8 + Patched $p = 3$ $s_2$-Integrality — Exact Anomalous-$\kappa$ Criterion & 1,178-Pair Census:**
   - Theorem C ($E_2$-invariance) + First-Column Lemma + exact equivalence $v_p(\kappa) \ge 1 \iff v_p(R_\gamma) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$ for $p \ge 5$ and $p = 5, m = 10$ formula (`experiments/anomalous_kappa_anomaly/`, Claude PASS, 2 non-blocking edits applied; **Fig. 3**).
   - Analytic extension to $p = 3$ in Katz $s_2$-coordinates (`synthesis/p3_s2_integrality_investigation.md`, `2a3a21a` + Codex `e2dcf29` repairs applied: Lem. 2.1, Thms. 3.1/4.1/6.1 over $\mathbb{Q}$ on full rational kernel $K$, Thm. 7.1 $X_0(3)$ splitting, Balakrishnan 2016 [online 2015] + $-6/L$ normalization).
   - 1,178-pair rank-2/3 census ($p \in \{3, 5, 7, 11, 13\}$, 0 exceptions, 4-bucket taxonomy, refutation of `#Sha_an = p^2 => v_p(kappa) >= 1` on `46462a1/3`; Codex PASS `0a3d1d8`; **Fig. 1**).
5. **Exp 6 — Non-Trivial $\Sha[p^\infty]$ Detection in Rank 2 (`experiments/nontrivial_sha_rank2/`):** Exhaustive Cremona $N < 500{,}000$ scan, exact $v_p(c_2) = v_p(R_\gamma) + 2$ & mod-$p^3$/$p^4$ BSD agreement on `10906l^(57)#2`, `8778x^(-143)#2` ($10 + 15 \equiv 0 \bmod 25$), `2590c^(44)#3` vs. 3 controls, full-degree finite-depth $(\mu, \lambda) = (1, 8), (0, 10), (2, 2)$, and `53295337.a1/3` supersingular probe (Claude PASS `59d6f18` + Codex fix PASS `fcf4a26`).
6. **Exp 9 — Standalone `tools/hecke_row/` CLI & Directed AGM Fricke Enclosures:** General-level transport, 34/34 certificate replays, 20/20 + 4/4 120-digit outward-rounded Fricke period enclosures, composite-prime guard (Codex `fe60dc7`, Gemini PASS `8ee08d1`; **Fig. 2**).
7. **Lean 4 Packages 1–2 (94 Exported Audited Theorems, Zero Preprints):**
   - `formal/lean4/anomalous_e2_invariance/` (**66** audited `#print axioms` checks, 391 module declarations swept, Lean `4.36.0` + Mathlib `fc4f59e5`, 0 warnings/errors/`sorry`s, standard axioms only; Claude PASS `a68ca9d` + Codex PASS `3aec794`).
   - `formal/lean4/arbitrary_rank_reduction/` (**28** audited `#print axioms` checks, 0 warnings/errors/`sorry`s, standard axioms only; Claude PASS `a68ca9d`).

### Optional Zero-Preprint Compact Additions (Include ONLY if Total Length Stays $\le 36$ pp.)
- **Split-multiplicative universal $s_2^{\mathrm{MTT}}$, `433a1/433` Layer-3 mod-$433^2$, and FEQ rigidity $c_4 = -\frac{3+\lambda_M}{2}c_3$** (`3cd7623` + Codex `84b321f` §3 PASS; published Greenberg–Stevens 1993 only, zero preprints).
- **Fixed-prime Ota (2018) rank-3/4 tame certificates** (`codex-track` `c158b10`, 5 curves including `234446a1/157`; published Ota 2018 only, zero preprints).
- *Page-budget rule:* If drafting exceeds ~36 pp., defer both optional subsections cleanly to Paper 2 without delaying Paper 1.

---

## 2. Paper 1 Section-by-Section Architecture (Target ~32–36 pp.)

| Section | Title | Core Sources & Figures / Tables |
|---|---|---|
| **§1** | Introduction, Main Theorems (A–E), Scope & Zero-Preprint Guarantee | v2 §1 + Season 2 summary; explicit non-claim on full finiteness of $\Sha$ |
| **§2** | Preliminaries, Normalizations, Stein–Wuthrich Bound & Directed AGM Enclosures | v2 §2 + Exp 9 (`tools/hecke_row/METHOD.md`, `fricke.py`) |
| **§3** | Arbitrary-Rank Depth Reduction mod $p^2$ & Rank-4 Certificate (`234446a1/157`) | Exp 3 + 3B (`experiments/arbitrary_rank_reduction/proof.md`, `cert_234446a1_157/`) |
| **§4** | Modulo-$p^3$ Depth Reduction & Third-Digit Certificates (`709a1/7`) | Exp 7 (`experiments/mod_p3_depth_reduction/proof.md`, `results.json`) |
| **§5** | Anomalous $E_2$-Invariance, Exact $\kappa$-Criterion ($p \ge 5$ & $p = 3$) & 1,178-Pair Census | v2 §4 + Exp 1 + patched `p3_s2_integrality_investigation.md` + Exp 8 (**Fig. 1**, **Fig. 3**) |
| **§6** | Converse Verification: Non-Trivial $\Sha[p^\infty]$ Detection in Rank 2 | Exp 6 (`experiments/nontrivial_sha_rank2/README.md`, `summary_nontrivial_sha.json`) |
| **§7** | Supersingular Signed Certificates (`389a1`, $p \le 10^5$) *(+ optional compact split-mult/Ota subsection if $\le 36$ pp.)* | v2 §5 (`experiments/supersingular_389a1/`) |
| **§8** | Machine-Checked Lean 4 Formalizations (Packages 1–2: 94 Theorems) | `formal/lean4/{anomalous_e2_invariance,arbitrary_rank_reduction}/` |
| **§9** | Computational Architecture, Standalone CLI Benchmarks & Reproducibility | v2 §6 + Exp 9 (`tools/hecke_row/BENCHMARK.md`, **Fig. 2**) + `paper/figures/generate_figures.py` |
| **§10** | Consolidated Tables & External-Dependency Ledger | Programmatic extraction from JSON/CSV receipts + `paper/v3_references.bib` (zero preprints) |

---

## 3. Deferred to Companion Paper 2 (and Optional Short Note — Strictly Segregated from Paper 1)

1. **Companion Paper 2 — Two-Variable $p$-Adic Heights, $(-1/2)^r$ Ratio Law & Unforced $H_{\mathfrak{p}^2}$ Rank Jumps (Dec 17–18, awaiting Codex cross-audit):**
   - Commits `1bdd8ec`, `257320a`, `91310b7`, `693dff1` (`synthesis/cubic_law_proof_and_h5_rank_jump.md`, `experiments/cubic_law_and_rank_jump/`): symmetric coordinate $(-1/2)^r$ law, general $(r_+, r_-)$ Schur determinant, Nekovář kernel restriction, Prop. 2.4 $\mathbb{F}_p$-corank law & mod-$p^2$ adjugate classification (`709a1` formal-group check), strict segregation of $H_{\mathfrak{p}_5^2}$ ($\chi_{\mathfrak{p}_5}^k$, unforced complex root numbers) vs. $K_5 \subset H_5^+$ ($\chi_{\mathrm{anti},5}^k$, parity-forced dihedral $D_5$, unconditional algebraic Heegner point $P_1 \in E(H_5^+)$ + GRH-conditional 2-Selmer), 45–48 digit certificates on `389a1`, `571b1`, `1933a1`, and 13-triple Large-$|D_F|$/$p=7$ Branch A/B dichotomy.
2. **Companion Short Note / Obstruction & Preprint-Quarantined Modules:**
   - Obligation #1 Poitou–Tate/Chebotarev circularity (`21ecc13` + `ee861f0`), fixed-CM diagonal-cycle obstructions (`347ca53` + `2bbb3d2` + `257320a`), Mod-$q$ Congruence Wall & universal tame sign/torsion law (`349252c` + `84b321f` + `257320a`), étale $p$-isogeny mechanism & F1–F5 (`8b7bf86`, pending Codex audit), 72/72 SS depth-one blitz (`9fde183`, pending Codex audit), and Lean 4 Package 3 (`RankTwoBSD/`, 43 audited theorems incl. `BullachHonnor.lean` `4956957` + `c158b10`, quarantining `BullachHonnor2025`, `BullachBurns2025`, and `CastellaSano2026`).
