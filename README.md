# Hecke-Row $p$-Adic $L$-Function Certificates & Rank-$\ge 2$ BSD Research

This repository contains the algorithms, machine-checked Lean 4 formalizations, and reproducible computational certificates behind our preprints on $p$-adic $L$-function leading terms and Tate–Shafarevich groups $\Sha(E/\mathbb{Q})[p^\infty]$ for elliptic curves of rank $r \ge 2$.

## Published Preprints (Zenodo) & Paper 1 / Paper 2 Split

- **Unified v2 manuscript (v1.0) — target for Paper 1 (v3 / Zenodo v2.0):** [doi.org/10.5281/zenodo.25246486](https://zenodo.org/records/25246486) (`10.5281/zenodo.25246486`)
  - Source & PDF: [`paper/v2/sha_hecke_rows_v2.tex`](paper/v2/sha_hecke_rows_v2.tex) · [`paper/v2/sha_hecke_rows_v2.pdf`](paper/v2/sha_hecke_rows_v2.pdf) (20 pp.)
  - Covers ordinary rank-2 certificates (26 pairs, including `389a1` at `16231` and `48859`–`49003`, `433a1/78467`, `643a1/91513`), rank-3 certificates (`16811a1/2909`, `18562c1/1553`, `18745a1/21433`), Theorem C (anomalous $E_2$-invariance), and all 28 supersingular primes of `389a1` $\le 10^5$.
- **Focused `389a1 / 16231` note (v3):** [doi.org/10.5281/zenodo.25055995](https://doi.org/10.5281/zenodo.25055995) (`10.5281/zenodo.25055995`; concept DOI: [10.5281/zenodo.24754589](https://doi.org/10.5281/zenodo.24754589), v1 `24754590`)
  - Source: [`paper/sha389_p16231_focused.tex`](paper/sha389_p16231_focused.tex) (submitted to *Mathematics of Computation*).
  - Proves $\Sha(389\mathrm{a}1/\mathbb{Q})[16231] = 0$, closing the sole ordinary exception below $48{,}859$ left open by Stein–Wuthrich ([Math. Comp. 82 (2013)](https://doi.org/10.1090/S0025-5718-2012-02649-4), Thm. 12.3 & Rem. 12.4) via **$c_2 \equiv 9534 \cdot 16231 \pmod{16231^2}$**.
- **Publication Roadmap (Option C Companion Split):** [`paper/v3_outline.md`](paper/v3_outline.md) · [`audit/publication_readiness_audit.md`](audit/publication_readiness_audit.md)
  - **Paper 1 (v3 immediate target — zero unrefereed preprints, ~32–36 pp.):** Unified v2 + Exp 1, 3/3B, 6, 7, 8, 9 + patched $p = 3$ Katz $s_2$-integrality + Lean 4 Packages 1–2 (94 audited theorems).
  - **Paper 2 / Companion Notes (deferred, strictly segregated):** Two-variable $(-1/2)^r$ height ratio law, $\mathbb{F}_p$-corank law, $H_{\mathfrak{p}_5^2}$ vs. $K_5 \subset H_5^+$ rank jumps & Large-$|D_F|$ Branch A/B dichotomy (`synthesis/cubic_law_proof_and_h5_rank_jump.md`), plus Obligation #1 circularity, diagonal-cycle obstructions, étale $p$-isogeny mechanism, depth-one Bullach–Honnor witnesses, and Lean 4 Package 3 (`RankTwoBSD/`, 43 audited theorems).

**Status:** preprints, not peer reviewed. Corrections are very welcome.  
**Author:** Gage Selmes, independent researcher, North Vancouver, BC. See [How AI was used](#how-ai-was-used).

---

## Verified Paper 1 Results & Lean 4 Formalizations

All Paper 1 items below have been independently cross-audited across separate agent tracks with **zero unrefereed preprint dependencies** (see [`BOARD.md`](BOARD.md) and [`ledger.jsonl`](ledger.jsonl)):

1. **Arbitrary-rank depth reduction & rank-4 certificate (`experiments/arbitrary_rank_reduction/`):**
   - Extends the depth-3 $\to$ depth-2 Hecke-row collapse mod $p^2$ to arbitrary degree $1 \le r < p$ (plus shifted-depth formula for $r \ge p$), proves exact sharp pointwise freezing depth $3 + \lfloor \log_p r \rfloor$ and two-way Stirling raw-moment conversion, and certifies the rank-4 curve **`234446a1` at $p = 157$**: $c_0 = \dots = c_3 = 0$, $c_4 \equiv 34 \cdot 157 = 5338 \pmod{157^2}$, proving **$\Sha(234446\mathrm{a}1/\mathbb{Q})[157^\infty] = 0$** ([`cert_234446a1_157/`](experiments/arbitrary_rank_reduction/cert_234446a1_157/README.md)).
2. **Modulo-$p^3$ Hecke-row depth reduction (`experiments/mod_p3_depth_reduction/`):**
   - Extends ordinary Hecke-row reduction from $\bmod p^2$ to $\bmod p^3$: sharp freezing depth $4 + \lfloor \log_p r \rfloor$, depth-4 $\to$ depth-2 collapse with nested first-moment and quadratic terms, shifted arbitrary-degree formula ($r \ge p$), and **9/9** rank-2 benchmark pairs passing direct, raw-moment, reduced, and PARI $p$-adic BSD comparisons — including the third digit on **`709a1` at $p = 7$**: $c_2 \equiv 98 = 2 \cdot 7^2 \pmod{343}$ ([`README.md`](experiments/mod_p3_depth_reduction/README.md), [`proof.md`](experiments/mod_p3_depth_reduction/proof.md)).
3. **Exact anomalous-$\kappa$ criterion ($p \ge 5$ & patched $p = 3$ Katz $s_2$-extension) & 1,178-pair census:**
   - Proves for every rank $r \ge 1$ and $\iota = 1$ that $v_p(\kappa) \ge 1 \iff v_p(R_\gamma) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$, plus the exact $p = 5, m = 10$ formula $\min(2, v_5(\kappa)) = \min(2, v_5(25 R_\gamma) + v_5(c_6) - 1)$, verified across 982 Cremona + 6,475 random pairs ([`proof.md`](experiments/anomalous_kappa_anomaly/proof.md), [`synthesis/kappa_anomaly_audit.md`](synthesis/kappa_anomaly_audit.md)).
   - Extends Theorem C and the First-Column Lemma analytically to $p = 3$ in Katz $s_2$-coordinates, together with the global $p$-torsion $v_p(\kappa) \ge 4$ barrier and $X_0(3)$ splitting criterion $j \equiv \pm 1 \pmod 9$ ([`synthesis/p3_s2_integrality_investigation.md`](synthesis/p3_s2_integrality_investigation.md), cross-audited & repaired per Codex `e2dcf29`).
   - Verified across **1,178/1,178** distinct rank-2 and rank-3 Cremona pairs ($p \in \{3, 5, 7, 11, 13\}$, 0 exceptions; [`experiments/anomalous_prime_census/`](experiments/anomalous_prime_census/README.md), Codex PASS `0a3d1d8`).
4. **Non-trivial $\Sha[p^\infty]$ converse detection in rank 2 (`experiments/nontrivial_sha_rank2/`):**
   - Certifies exact $v_p(c_2) = v_p(R_\gamma) + 2$ and mod-$p^3$/$p^4$ BSD agreement on engineered rank-2 $\#\Sha_{\mathrm{an}} = p^2$ targets (`10906l^(57)#2`, `8778x^(-143)#2`, `2590c^(44)#3`) vs. 3 controls, full-degree finite-depth $(\mu, \lambda) = (1, 8), (0, 10), (2, 2)$, and supersingular `53295337.a1/3` (Claude PASS + Codex `fcf4a26` PASS).
5. **Standalone `hecke_row` CLI & directed AGM Fricke period enclosures (`tools/hecke_row/`):**
   - General-conductor mod-$p^2$/$p^3$ CLI with 34/34 replayable certificates, 20/20 + 4/4 120-digit outward-rounded Fricke period enclosures, and composite-prime guards ([`GUIDE.md`](tools/hecke_row/GUIDE.md), [`BENCHMARK.md`](tools/hecke_row/BENCHMARK.md); Gemini PASS `8ee08d1`).
6. **Machine-checked Lean 4 formalizations (`formal/` & `RankTwoBSD/` — 137 exported checks total, 0 warnings/`sorry`s/custom axioms):**
   - **Paper 1 — [`formal/lean4/anomalous_e2_invariance/`](formal/lean4/anomalous_e2_invariance/README.md):** Lean `4.36.0` + Mathlib (`fc4f59e5`) formalization of Theorem C, `KappaCriterion.lean`, and `FirstColumnLemma.lean` (`LocalProPGroup p`, proving `first_column_lemma` and `split_iff_local_p_torsion` inside Lean; **66** audited `#print axioms` checks, 391 module declarations swept; Claude + Codex PASS, zero preprints).
   - **Paper 1 — [`formal/lean4/arbitrary_rank_reduction/`](formal/lean4/arbitrary_rank_reduction/README.md):** Arbitrary-rank depth reduction ($1 \le r < p$), exact Stirling conversion, and sharp freezing depth $3 + \lfloor \log_p r \rfloor$ (**28** audited `#print axioms` checks; Claude PASS, zero preprints).
   - **Companion Note / Paper 2 — [`RankTwoBSD/`](RankTwoBSD/README.md):** Rank-2 finiteness scaffold, Ota–Rubin tame witness, split-height determinant, Selmer determinant, and depth-one `BullachHonnor.lean` (**43** audited `#print axioms` checks; `BullachHonnor.Inputs.bhFitting` explicitly isolates the unrefereed preprint dependency `arXiv:2511.07203v1`).

---

## Quick-Start Reproduction

Requirements: Python 3.10+ (tested with 3.13), a C compiler (`clang` or `cc`), PARI/GP (`2.15.4` or `2.19.1`), Lean `4.36.0` / `lake` (for `formal/` and `RankTwoBSD/`), and `uv` (or `matplotlib` + `numpy`) for figure regeneration. On Windows, use `python` and pass `--gp /path/to/gp.exe`.

### 1. Core `389a1 / 16231` Certificate (~1.5 min on 2 cores)

```sh
cd verified_data/prime16231

# Main result from the shipped row table (expect weighted_sum_mod_p2 = 154746354 = 9534 * 16231)
python3 -B quadrature.py 16231 --workers 4 --output replay_16231.json

# Rebuild the row table from PARI/GP and verify SHA-256 (cdb6a023...dbb178b)
python3 -B build_rows.py 16231 --gp "$(command -v gp)" --outdir rebuilt
sha256sum rebuilt/rows_16231.bin
python3 -B quadrature.py 16231 --cache rebuilt/rows_16231.bin --output replay_rebuilt.json

# Small-prime controls & independent PARI/Sage checks
python3 -B quadrature.py 5  --output replay_5.json    # expect 24
python3 -B quadrature.py 11 --output replay_11.json   # expect 42
python3 -B quadrature.py 23 --output replay_23.json   # expect 511
gp -fq quadrature_controls.gp
gp -fq external_checks.gp
python3 sage_comparison.py
```

[`REPRODUCE.md`](REPRODUCE.md) has the full replay for v1/v2, including the second implementation and input audits.

### 2. Paper 1 Verified Packages, Vector Figures & Lean 4

```sh
# Rank-4 certificate Sha(234446a1/Q)[157^infty] = 0 (offline digest + arithmetic check)
python3 -B experiments/arbitrary_rank_reduction/cert_234446a1_157/verify.py

# Mod p^3 depth reduction & 709a1/7 third digit (offline check, then full GP replay)
python3 -B experiments/mod_p3_depth_reduction/verify.py --offline
python3 -B experiments/mod_p3_depth_reduction/verify.py --gp "$(command -v gp)"

# Standalone hecke_row CLI suite (34 certificates + 24 120-digit Fricke enclosures)
python3 -B tools/hecke_row/suite.py --gp "$(command -v gp)"

# Exact anomalous-kappa criterion replay
python3 -B experiments/anomalous_kappa_anomaly/replay.py --gp "$(command -v gp)"

# Deterministically regenerate Paper 1 vector figures (fig1–fig3.pdf/svg) from receipts
uv run paper/figures/generate_figures.py

# Lean 4 formalizations (zero warnings/sorrys/custom axioms)
cd formal/lean4/anomalous_e2_invariance && lake build && lake env lean -DwarningAsError=true Audit.lean
cd formal/lean4/arbitrary_rank_reduction && lake build && lake env lean -DwarningAsError=true Audit.lean
cd RankTwoBSD && lake build && lake build RankTwoBSD.Examples && lake env lean -DwarningAsError=true Audit.lean
```

---

## How the Core Computation Works

A direct evaluation of $c_2 \bmod p^2$ is a Riemann sum over about $p^3$ ($\approx 4.3 \times 10^{12}$ at $p = 16{,}231$) modular symbols. The method reduces this in two steps:

1. Expand the integrand $F_r(\eta) = \binom{\eta}{r}$ to first order (mod $p^2$) or second order (mod $p^3$) on each depth-2 parent disc. This leaves about $p^2/2$ parent discs, each needing translated row moments $S_b = \sum t \cdot s((b/p^2 + t)/p) \bmod p$ (and nested/quadratic moments mod $p^3$).
2. Evaluate each $S_b$ through precomputed Hecke rows of the Manin symbols of level $N$: a table of $\psi(N) \cdot p$ entries built once, reducing each parent to a continued-fraction expansion plus table lookups.

## What Has Been Checked (Core `389a1 / 16231`)

| Check | What it rules out | Uses project code? |
|---|---|---|
| Two implementations (Python/C and C#) with different digit formulas and accumulation code give the same $c_2$ | Errors in one implementation's summation | Yes. Both share the Manin table and Hecke identity |
| Row table rebuilt from the curve under PARI 2.15.4 on Linux, byte-identical to original | Corrupted or platform-specific table | Partly. Build script is project code; symbols come from PARI's `mseval` |
| At $p = 5, 11, 23$, Hecke-row method matches direct depth-3 sum of modular symbols | Errors in depth reduction (Lemma 3.1) and Hecke-row step | Partly. Direct sum is a short GP script |
| At $p = 5, 11, 23$, method matches PARI `mspadicseries` | Normalization or convention errors | No. PARI built-in, different algorithm |
| At $p = 5, 11, 23$, method matches Sage `padic_lseries` (eclib symbols exact; native symbols exact factor 2) | Normalization errors and bugs shared with PARI | No. Sage built-in |
| At $p = 16{,}231$, PARI `ellpadicregulator` gives $(1 - 1/\alpha)^2 R_\gamma = 9534 p + O(p^2)$, matching $c_2$ from modular symbols | Wrong second digit (chance match $\approx 1/16231$) | No. PARI built-in, heights not $L$-values |

## What Has Not Been Checked

- No human specialist has peer-reviewed the arguments yet.
- The code and manuscript drafts were produced with AI assistance, cross-audited across separate models and implementations; see `synthesis/` and `audit/publication_readiness_audit.md` for full audit scopes and caveats.
- External theorems (Kato's divisibility, Stein–Wuthrich Thm. 6.1 / Prop. 7.2, Sprung 2012, Iovita–Pollack 2006, Kim 2013, Balakrishnan 2016) are applied with hypotheses verified rather than re-proved.

## Repository Layout

- `paper/`: preprints (`sha389_p16231_focused.tex`, `v2/sha_hecke_rows_v2.tex`), Paper 1 roadmap (`v3_outline.md`, `v3_references.bib`, `v3_theorem_artifact_map.md`), and deterministic vector figures (`figures/generate_figures.py`, `fig1`–`fig3.{pdf,svg}`)
- `formal/lean4/` & `RankTwoBSD/`: standalone Lean 4 + Mathlib packages (`anomalous_e2_invariance/`, `arbitrary_rank_reduction/`, `RankTwoBSD/`)
- `tools/hecke_row/`: standalone general-level mod-$p^2$/$p^3$ certificate CLI & 34-case test suite
- `experiments/`: Season 2 & companion research packages (`arbitrary_rank_reduction/`, `mod_p3_depth_reduction/`, `anomalous_kappa_anomaly/`, `anomalous_prime_census/`, `nontrivial_sha_rank2/`, `hecke_row_general/`, `rank2_census/`, `supersingular_389a1/`, `cubic_law_and_rank_jump/`, `congruence_wall_and_sign_law/`)
- `verified_data/`: v1/v2 receipts (`prime16231/`) and independent cross-audit bundles
- `synthesis/` & `audit/`: independent cross-audit reports, `discovery_log.md`, and `publication_readiness_audit.md`
- `REPRODUCE.md`, `REVIEWER_GUIDE.md`, `CLAIMS.md`: reviewer guides and reproduction steps
- `BOARD.md`, `ledger.jsonl`, `ledger_queue/`, `AGENTS.md`, `CLAUDE.md`, `GEMINI.md`: multi-agent research coordination files

## How AI Was Used

The code, computations, Lean 4 formalizations, and manuscript drafts were produced with AI coding assistants (OpenAI Codex, Anthropic Claude, and Google Gemini), directed by the author. Every verified result was independently cross-audited across agents using separately written code and receipts. The author takes full responsibility for the content.

## Reporting a Problem

Please open an issue, or email `gageselmes@gmail.com`. Pointing out an error is as useful as confirming a result.
