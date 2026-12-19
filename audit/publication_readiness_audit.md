# Read-Only Repository, Manuscript, and Publication-Readiness Audit

**Audit Date:** 2026-12-19  
**Audit Scope:** Strictly read-only inspection of `BSD_Gemini` (`gemini-track` @ `693dff1`), `BSD_Blackboard` (`main` @ `7430f2e`), and read-only cross-reference of `BSD_Codex` (`codex-track` @ `84b321f`). Zero branches merged, zero LaTeX/Lean/proof files modified, zero commits pushed.  
**Live Verification Environment:** Lean `4.36.0` (`611c117bfaf7...`) + Mathlib `fc4f59e5` (via shared `.lake/packages` cache; `codex-track` `RankTwoBSD` built fresh in isolated scratch via `git archive`), PARI/GP `2.19.1`, Python `3.13`.

---

## Executive Verdict Summary

| Publication Option | Verdict | Core Rationale |
|---|---|---|
| **Option A — Zenodo v3 Release** (`24754590` / `25246486`) | **NO-GO today** (**CONDITIONAL GO** after 6 mechanical steps) | **No v3 `.tex` or `.pdf` exists yet** on any branch (`paper/v2/sha_hecke_rows_v2.tex` is still the latest `.tex`). Also: `24754590` is v1 of the *focused* `389a1/16231` concept DOI (`24754589`, already at v3 `25055995`), whereas the *unified* v2 manuscript is `25246486`; `fig1`–`fig3` plotting scripts are missing from the repo; `gemini-track` and `codex-track` are unmerged; `main` is 19 commits ahead of `origin/main`; `README.md`/`BOARD.md` are stale. |
| **Option B — Journal Resubmission Package** (*Math. Comp.*) | **NO-GO as a monolithic 12-section v3** (**CONDITIONAL GO** as a scoped Paper 1) | Bundling every Dec 15–18 result into one 45–55+ pp. manuscript mixes mature, cross-audited, zero-preprint core results with 6 un-audited `gemini-track` commits (`8b7bf86`, `9fde183`, `1bdd8ec`, `257320a`, `91310b7`, `693dff1`), an unpatched Codex `NEEDS FIX` (`e2dcf29`), 14+ missing BibTeX entries, and four unrefereed preprints (`BullachHonnor2025`, `BullachBurns2025`, `CastellaSano2026`, `CalongeFabregat2026`). |
| **Option C — Companion Paper Split** | **GO (Strongest Recommended Path)** | Split into **(1) Core v3 *Math. Comp.* Paper** (zero preprint dependencies, ~32–36 pp., >95% already cross-audited, backed by Lean 4 Packages 1–2 = 94 theorems) and **(2) Companion Paper on Two-Variable $p$-Adic Heights, $(-1/2)^r$ Ratio Law, $\mathbb{F}_p$-Corank Law & Unforced $H_{\mathfrak{p}^2}$ Rank Jumps / Branch A–B Dichotomy** (Dec 17–18, awaiting Codex audit), plus an optional **(3) Short Note on the Uniformity Wall, Diagonal-Cycle Obstructions, Depth-One Bullach–Honnor Witnesses & `RankTwoBSD` Lean 4** (quarantining all unrefereed preprint dependencies cleanly). |

---

## 1. Branch, Commit & Artifact Inventory

### 1.1 Three-Way Branch Topology & Worktree Hygiene

| Worktree / Branch | HEAD Commit | Relation to Merge-Base (`7430f2e`) | Remote / Working-Tree Status |
|---|---|---|---|
| `BSD_Blackboard` (`main`) | `7430f2e` (*Add v3 vector figures*) | **Merge-base** of `gemini-track` & `codex-track` | Clean working tree; **19 commits ahead of `origin/main` (`4f64329`)** |
| `BSD_Gemini` (`gemini-track`) | `693dff1` (*Add 709a1 mod-49/formal-group check...*) | **15 commits ahead** of `main` (`2a3a21a`..`693dff1`) | Tracked tree clean (synced to `origin/gemini-track`); only this audit file added |
| `BSD_Codex` (`codex-track`) | `84b321f` (*Audit 571b1 cubic predictions...*) | **7 commits ahead** of `main` (`3aec794`..`84b321f`) | **Read-only observed:** 315 working-tree CRLF/line-ending `M` diffs + 2 untracked paths (`synthesis/theta1_codex_audit.md`, `verified_data/theta1_codex_audit/`) |
| `BSD_Claude` (`claude-track`) | `4f64329` (*Sync board and append 3 queued ledger entries*) | Behind `main` (matches `origin/main`) | Historical snapshot |
| `BSD_Codex_2` (`codex-track-2`) | `99c2bb2` | Earlier track | Historical snapshot |

**`BOARD.md` Synchronization Drift:**
- On `gemini-track`, `BOARD.md` was last touched at commit `7dd8cfd` (2026-12-16). **Nine subsequent `gemini-track` commits** (`4d8e7ff`, `9fde183`, `0bff8bd`, `3cd7623`, `349252c`, `1bdd8ec`, `257320a`, `91310b7`, `693dff1`) are **absent from `BOARD.md`**.
- On `codex-track`, `BOARD.md` was updated through `c158b10` (2026-12-17), omitting `84b321f` and carrying parallel edits to `BOARD.md` that will conflict cleanly-but-manually when merging `gemini-track` and `codex-track`.
- `BOARD.md` header still reads `Last synced: 2026-12-01` and still lists completed/signed-off items (`Exp 1` kappa criterion, `Exp 6`, `Exp 8`, `Exp 9`, `Exp 10`, `v2` manuscript) under `## READY FOR CROSS-AUDIT` even when their signed-off entries also appear under `## VERIFIED (Cross-Audited)`.
- `README.md` was last updated at `aa6df4f` (2026-12-15): it still states Exp 6 & Exp 8 are "under cross-audit", cites 37 theorems (now 66) in `AnomalousE2Invariance`, and omits Exp 9, Exp 10, Obligation #1, `RankTwoBSD` depth-one Bullach–Honnor, and all Dec 15–18 work.

### 1.2 Complete Commit-by-Commit Inventory Since `7430f2e` (Highlighting `21ecc13` Onward)

#### `gemini-track` (15 commits above `main` `7430f2e`)

| Commit | Date | Primary Deliverable / Result | Key Files / Receipts | Cross-Audit Status |
|---|---|---|---|---|
| `2a3a21a` | Dec 15 | **$p=3$ Katz $s_2$-integrality**, Theorem C & First-Column extension in $s_2$-coords, Global $p$-torsion barrier ($v_p(\kappa)\ge 4$), $X_0(3)$ splitting ($j \equiv \pm 1 \pmod 9$) | `synthesis/p3_s2_integrality_investigation.md`, `verified_data/p3_s2_integrality/` | **Audited by Codex (`e2dcf29`): NEEDS FIX** (Lem 2.1, Thms 3.1/4.1/7.1 PASS; Thm 6.1 statement over $\mathbb{Q}$ PASS but **written proof, Balakrishnan 2015 + $-6/L$ citation, §3 preamble, and `7/10 -> 6/10` remain UNPATCHED** in `synthesis/p3_s2_integrality_investigation.md`) |
| `8b7bf86` | Dec 15 | **Étale $p$-isogeny mechanism for $\iota=0$**, exact $s_2/\lambda/G/R_\gamma/\kappa$ functoriality (Thm 1, 898/898 edges), local Kummer image & $\iota$-monotonicity (Thm 2), splitting-at-$p$ class-group descent criterion (Thm 3, sharp via `37b1^(-239)`/`91b1^(-239)`), **F1–F5 falsifications** | `synthesis/etale_isogeny_mechanism.md`, `verified_data/etale_isogeny/summary.json` | **UNAUDITED** (pending independent Codex/Claude replay) |
| `21ecc13` | Dec 15 | **Obligation #1 (Uniformity Wall):** literature anchor, unconditional Poitou–Tate/Chebotarev circularity theorem ($\delta_{\mathrm{surj}} = q^{-2 d_q}$), uniformity failure taxonomy, 1,069-prime `389a1` experiment, literal split-prime Kurihara falsification (`0/65`), 97/97 depth-one ($v_q(r-1)=1$) tame discovery | `synthesis/obligation1_uniformity.md`, `verified_data/obligation1_uniformity/` | **Audited by Codex (`ee861f0`): VERIFIED PASS** (Thm 2.1 + depth-one conditioning proved; 97/97 + 9 deeper = 106/106 moments replayed; 1,069-prime sieve & literature survey not separately replayed) |
| `347ca53` | Dec 16 | **Rank-1 Diagonal-Cycle Integrality (`389a1`):** primary-source audit (DR16 Conj 3.8 vs 3.12, CH App. §6), fixed-CM $K=\mathbb{Q}(\sqrt{-139})$ Brandt test across $q=5,7,11,13$, four Hida-specialization obstructions | `synthesis/rank1_diagonal_integrality.md`, `verified_data/rank1_diagonal_integrality/` | Superseded by `7dd8cfd` → audited by Codex (`2bbb3d2`: **FAIL** on Prop 2.1/3.2/3.4 & 2 scan counts) → **patched in `257320a`** (patch confirmation pending) |
| `67b84b8` | Dec 16 | **Cross-audit of Codex `4956957`** (`RankTwoBSD` Lean 4 depth-one Bullach–Honnor upgrade) + 17/17 independent branch witnesses | `synthesis/ranktwobsd_depth1_lean_gemini_audit.md`, `verified_data/ranktwobsd_depth1_lean_gemini_audit/Depth1Witnesses.lean` | **PASS WITH NOTES** (note: Codex `c158b10` subsequently dropped `RayPrime.split`, so `Depth1Witnesses.lean` needs a 1-arg update if rebuilt against `c158b10`) |
| `7dd8cfd` | Dec 16 | Patch mid-audit `347ca53` flags (Thm 3.1 density, Factor 4/5, CH App. §6) + Phase 2 `v3_references.bib` + `v3_outline.md` sync | `synthesis/rank1_diagonal_integrality.md`, `paper/v3_references.bib`, `paper/v3_outline.md`, `BOARD.md` | Audited by Codex (`2bbb3d2`); remaining failures patched in `257320a` |
| `4d8e7ff` | Dec 16 | Moonshot sandbox: non-split BH witnesses, Tamagawa separation, supersingular mod-$p^2$ Dieudonné mixing | `experiments/moonshot_sandbox/`, `synthesis/moonshot_sandbox_gemini.md` | Exploratory foundation superseded by Waves 2–4 |
| `9fde183` | Dec 16 | Moonshot Wave 2: BH Hyp 1.2 audit, **72/72 `389a1` supersingular depth-one blitz $\le 10^6$**, rank 3–4 witnesses, 8-prime Master Witness (`r = 2,156,564,411`) | `experiments/moonshot_nonsplit_blitz/`, `synthesis/moonshot_nonsplit_blitz.md` | Rank-3/4 Ota witnesses independently certified by Codex (`c158b10`, 402/402); **72/72 SS blitz & 8-prime witness UNAUDITED** |
| `0bff8bd` | Dec 16 | Moonshot Wave 3: non-CM cubic form mod-5 hit (`389a1/Q(i)/5`), supersingular mod-$p^3$ + $\Sha=9$, split-mult `389a1/389` mod-$389^2$ exceptional zero | `experiments/moonshot_wave3/`, `synthesis/moonshot_wave3.md` | Codex `c158b10` caught omitted $\mathrm{Tam}/T^2$ prefactor (patched in `349252c`, verified PASS in `84b321f` §2.3); $\mathcal{L}_p$-only $s_2^{\mathrm{MTT}}$ falsified & fixed in `3cd7623` |
| `3cd7623` | Dec 16 | Moonshot Wave 4: 8/8 non-CM cubic law + `389a1/d=19/p=5` rank jump, universal $s_2^{\mathrm{MTT}}$ (10/10) + `433a1/433` mod-$433^2$ + FEQ rigidity, SS unimodular pit-stop | `experiments/moonshot_wave4/`, `synthesis/moonshot_wave4_gemini.md` | **Audited by Codex (`84b321f`):** `571b1/d=3/p=7` cubic law PASS WITH NOTES, `571b1/d=19/p=5` ord-1 PASS WITH NOTES, split-mult $s_2^{\mathrm{MTT}}$ + `433a1/433` Layer-3 + FEQ rigidity **PASS** |
| `349252c` | Dec 16 | **Mod-5 Congruence Wall** (`1058d1/1058c1`, `681b1/681c1`), **Universal Tame Sign/Torsion Law** (`1088j1`, `3264i2`, 218/218), **Wave 3 Tamagawa Erratum** (27/27) | `synthesis/congruence_wall_and_sign_law.md`, `experiments/congruence_wall_and_sign_law/` | **Audited by Codex (`84b321f`):** SS erratum **PASS**; Sign/torsion law **PASS WITH NOTES**; Congruence Wall lifted heights **PASS**, claimed $I$-orders/threshold/`681b1` $a_3$/density **FAIL** → **all patched in `257320a`** (confirmation pending) |
| `1bdd8ec` | Dec 17 | **Algebraic proof of $(-1/2)^r$ two-variable ratio law** & Schur determinant; **exact `389a1 / Q(sqrt(-19)) / p = 5` segregation** ($H_{\mathfrak{p}_5^2}$ vs $K_5 \subset H_5^+$), unconditional algebraic Heegner point $P_1 \in E(H_5^+)$ ($\mathrm{rk} \ge 7$) + GRH-cond 2-Selmer ($= 7$), 48-digit $L$-values & 41-digit mod-$p^2$ obstruction | `synthesis/cubic_law_proof_and_h5_rank_jump.md`, `experiments/cubic_law_and_rank_jump/` (`exp1_*`, `exp2_*`) | **UNAUDITED** (pending independent Codex replay) |
| `257320a` | Dec 17 | Task 0 character-identity PARI `lfun` audit (`eno=0`); **patches to Codex `2bbb3d2` (`rank1_diagonal_integrality.md`) and `84b321f` (`congruence_wall_and_sign_law.md`)**; 48-digit **`571b1 / H_{\mathfrak{p}_5^2}`** cert; 43-triple `(2,1)` dichotomy scan; BibTeX update | `experiments/cubic_law_and_rank_jump/` (`exp1_h5_pari_lfun_crosscheck.*`, `exp4_*`), `synthesis/rank1_diagonal_integrality.md`, `synthesis/congruence_wall_and_sign_law.md`, `paper/v3_references.bib` | **UNAUDITED** (pending Codex confirmation of patches + 48-digit `571b1` & `exp4` scan) |
| `91310b7` | Dec 18 | **Prop. 2.4 $\mathbb{F}_p$-corank law** + Weierstrass cor.; **45+-digit `1933a1 / Q(i) / H_{\mathfrak{p}_5^2}` ord-2 cert** ($\mathrm{rk}_{\mathrm{an}} = 11$); 15-skipped corank audit + **13-triple Large-$|D_F|$ & $p=7$ Branch A/B stress test** (`9/9` high-scale/large-$|D_F|$ Branch A, `709a1/7` B→A phase transition) | `experiments/cubic_law_and_rank_jump/` (`exp5_*`), `synthesis/cubic_law_proof_and_h5_rank_jump.md` | **UNAUDITED** (pending Codex audit) |
| `693dff1` | Dec 18 | **`709a1` mod-49 / formal-group check** (falsifying Case-1 $49\mid\det$, proving Case-2 $(p,p)$ adjugate classification), table clarifications, **v3 Freeze Theorem–Artifact Blueprint** | `paper/v3_theorem_artifact_map.md`, `synthesis/cubic_law_proof_and_h5_rank_jump.md`, `experiments/cubic_law_and_rank_jump/` (`exp2_*`, `sha256_manifest.json`) | **UNAUDITED** (pending Codex audit) |

#### `codex-track` (7 commits above `main` `7430f2e` — inspected read-only)

| Commit | Date | Primary Deliverable / Cross-Audit | Verdict / Impact on Publication |
|---|---|---|---|
| `3aec794` | Dec 15 | Independent Exp 10 Lean 4 audit (`45191a3`), 66 selected + 391 module-wide declarations, `Generation.lean` | **PASS** (closes Exp 10 audit; notes `Audit.lean` header "all exported" is a 66-theorem selection) |
| `e2dcf29` | Dec 15 | Independent cross-audit of `2a3a21a` (`p=3` $s_2$-integrality) | **NEEDS FIX** (supplies Thm 6.1 rational-kernel proof fix, Balakrishnan 2015 + $-6/L$, `6/10` control count) |
| `ee861f0` | Dec 16 | Independent cross-audit of `21ecc13` (`obligation1_uniformity`), depth-one BH forward proof, geometric $J\det H \equiv w^2$, Wieferich test separation | **PASS** (certifies Obligation #1 Thm 2.1 + 106/106 moments + depth-one Lean handoff) |
| `4956957` | Dec 16 | **Lean 4 `RankTwoBSD` depth-one Bullach–Honnor upgrade** (`BullachHonnor.lean`, `RayPrime`, 14 new `Audit.lean` checks → 43 total) | Audited by Gemini (`67b84b8`): **PASS WITH NOTES** (clean build, standard axioms, `bhFitting` isolated as preprint input) |
| `2bbb3d2` | Dec 16 | Independent Brandt/theta replay (41/41 match) & audit of `7dd8cfd` (`rank1_diagonal_integrality`) | **FAIL** on Prop 2.1 (conductor-0 gap), Prop 3.2/3.4 (potential poles / `433a1` measures theta not $h_q^{(2)}$), and 2 `scan_100k` log counts → patched in `257320a` |
| `c158b10` | Dec 17 | Exact **Ota (2018) rank-4 (`234446a1/157`, 6.095M $a_n$) & rank-3 tame certificates** (5 fixed-prime $\Sha[q^\infty]=0$ certs with **zero preprints!**), `1058`/`196794` congruence-shadow proofs, torsion/SS erratum catches, **`RayPrime` generalization** (dropping `split`) | Self-verified (402/402 replay, 43/43 Lean axioms); high-value zero-preprint addition |
| `84b321f` | Dec 17 | Independent cross-audit of `3cd7623` & `349252c`: `571b1/7` cubic & `571b1/5` 25-digit ord-1 (`PASS WITH NOTES`), torsion law (`PASS WITH NOTES`), SS erratum (`PASS`), split-mult $s_2^{\mathrm{MTT}}$ + `433a1/433` Layer-3 (`PASS`), Congruence Wall $I$-orders/threshold/`19/24` density (`FAIL` → patched in `257320a`) | Confirms split-mult & SS erratum; catches in §2.2 already patched in `257320a` |

### 1.3 Live Build & Reproducibility Verification Results

#### A. Lean 4 Formalizations (Lean `4.36.0`, Mathlib `fc4f59e5` — Executed Live)

| Package | Source Tested | Build / Audit Command | Exit Code | Audited `#print axioms` | Non-Standard Axioms / `sorry` / `admit` / Warnings |
|---|---|---|---:|---:|---|
| **1. `AnomalousE2Invariance`** | `gemini-track` `formal/lean4/anomalous_e2_invariance/` | `lake env lean -DwarningAsError=true Audit.lean` (cached `.lake/build`) | `0` | **66 / 66** | **0** (all in `[propext, Classical.choice, Quot.sound]`; 0 `sorry`/`admit`/`axiom` tokens) |
| **2. `ArbitraryRankReduction`** | `gemini-track` `formal/lean4/arbitrary_rank_reduction/` | `lake env lean -DwarningAsError=true Audit.lean` (cached `.lake/build`) | `0` | **28 / 28** (26 std + 2 axiom-free) | **0** (all in `[propext, Classical.choice, Quot.sound]`; 0 `sorry`/`admit`/`axiom` tokens) |
| **3. `RankTwoBSD`** (`4956957` + `c158b10`) | Scratch-isolated `git archive codex-track RankTwoBSD` (`84b321f`) | Fresh `lake build` (5,624 jobs) + `lake build RankTwoBSD.Examples` (5,609 jobs) + `lake env lean -DwarningAsError=true Audit.lean` | `0 / 0 / 0` | **43 / 43** | **0** (all in `[propext, Classical.choice, Quot.sound]`; 0 `sorry`/`admit`/`axiom` tokens) |
| **Total** | All 3 packages | Live verified 2026-12-19 | **PASS** | **137 / 137** | **0 errors, 0 warnings, 0 `sorry`s, 0 custom axioms** |

*Branch-sync note on Package 3:* `gemini-track`'s `RankTwoBSD/` does **not** yet have `BullachHonnor.lean` (`4956957` + `c158b10`), which currently exists only on `codex-track`. Additionally, `c158b10`'s 4-line edit removing `RayPrime.split` means `verified_data/ranktwobsd_depth1_lean_gemini_audit/Depth1Witnesses.lean` (written against `4956957`) will need that field removed if re-run after merge.

#### B. PARI/GP, Python Verifiers & SHA-256 Manifests (Executed Live, Read-Only)

| Verification Target | Command Executed | Outcome |
|---|---|---|
| Rank-4 Certificate (`234446a1/157`) | `python -B experiments/arbitrary_rank_reduction/cert_234446a1_157/verify.py` | **PASS** (exit `0`; `12246 pairs, M = [0, 0, 0, 0, 9734], c4 = 5338, R_gamma = 19939, product = 5338`; **22/22** SHA-256 digests match) |
| Mod-$p^3$ Reduction & `709a1/7` (offline) | `python -B experiments/mod_p3_depth_reduction/verify.py --offline` | **PASS** (exit `0`; **9/9** curve/prime pairs incl. `709a1/7 c2 = 98 mod 343 v = 2`, **26/26** boundary tests) |
| Mod-$p^3$ Reduction & `709a1/7` (live GP) | `python -B experiments/mod_p3_depth_reduction/verify.py --gp .../gp.exe` | **PASS** (exit `0`; **9/9** pairs + **26/26** tests reproduced live in PARI/GP 2.19.1) |
| Standalone `hecke_row` CLI Suite (Exp 9) | `python -B tools/hecke_row/suite.py --gp .../gp.exe` (read-only, no `--write`) | **PASS** (exit `0`, 30 s; **34/34** certificates match committed JSON, **20/20** + **4/4** 120-digit Fricke period enclosures, composite-prime & tamper guards PASS) |
| Two-Variable Symbolic Proofs (`exp2`) | `exp2_cubic_taylor_check.gp` piped to `gp.exe -fq` | **PASS** (`PASS_1_SYMBOLIC_SCHUR`, `PASS_2_SYMMETRIC_COORDINATE`, `PASS_3_GAUSS_AND_TRACES`, `ALL_SYMBOLIC_CHECKS_PASSED`) |
| `cubic_law_and_rank_jump` Manifest | Python SHA-256 check of `sha256_manifest.json` | **PASS** (**30/30** files verified: synthesis report + 29 artifacts) |
| `congruence_wall_and_sign_law` Manifest | Python SHA-256 check of `SHA256SUMS.txt` | **PASS** (**9/9** files verified) |

#### C. Vector Figures (`paper/figures/fig1`–`fig3`) Reproducibility Check

| Figure | Embedded Data vs. Current Receipts | Reproducibility Status |
|---|---|---|
| `fig1_anomalous_census.{pdf,svg}` | **100% numeric match** against `experiments/anomalous_prime_census/census_table.csv` & `census_summary.json` (Rank-2 buckets `17/18/26/22/27`, `6/4/2/2/2`, `7/8/2/6/1`; Rank-3 buckets `3/9/10/10/10`, `5/3/2/3/5`, `3/3/3/2/0`, `4`; Panel (b) $v_p(\kappa)\ge 2$: `8, 9, 4`) | **FAILS code-reproducibility:** generated by Matplotlib 3.10.0 on `2026-12-15`, but **NO plotting script exists anywhere in the repository** (`git grep matplotlib` returns 0 matches). Also note: Panel (b) caption says *"Numerical check ($p=3$): 913 pairs in Katz $s_2$-coords"*, predating commit `2a3a21a`'s $p=3$ proof. |
| `fig2_hecke_row_benchmark.{pdf,svg}` | **100% numeric match** against `tools/hecke_row/BENCHMARK.md` (`0.84x, 0.81x, 0.84x, 0.92x, 1.65x, 3.81x` runtime; `2.1x, 10.4x, 29.2x` RSS memory across `389a1`–`8699a1`) | **FAILS code-reproducibility:** plotting script missing from repo. |
| `fig3_exp1_kappa_verification.{pdf,svg}` | **100% numeric match** against `experiments/anomalous_kappa_anomaly/sweep.csv` (539) + `holdout.csv` (443) = `982` pairs (`798` non-split + `184` split, 0 exceptions) | **FAILS code-reproducibility:** plotting script missing from repo. |

---

## 2. Strict Five-Category Epistemic Ledger

Every publishable claim is assigned to **exactly one** category below (never double-counted across categories; where a theorem has a Lean algebraic core plus an external analytic or computational specialization, the formal core and analytic/numerical specializations are listed as distinct atomic items).

### Category 1: `[LEAN4-VERIFIED]` (Machine-Checked in Lean `4.36.0` + Mathlib `fc4f59e5`, 0 `sorry`, Standard Axioms Only)

1. **Theorem C / Anomalous $E_2$-Invariance Algebraic Core (24 audited theorems):**
   - *Files:* `formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/{MatrixDetLemma,PadicValuations,Theorem41,Examples}.lean`
   - *Key theorems:* `det_add_vecMulVec`, `det_sub_smul_vecMulVec`, `quadForm_adjugate_sub_smul_vecMulVec`, `quadForm_adjugate_congr`, `AnomalousE2Data.reg_add_eq`, `kappa_const`, `gram_scaled_integral`, `reg_valuation_ge`, `kappa_mem_pow_zp`, `reg_shift_mem_pow_zp`, `anomalous_leading_digit_invariant`, `anomalous_mod_Zp_of_congr_mod_p`, `nonanomalous_mod_p2_of_congr_mod_p`, `adapted_scaled_gram_mod_p_rank_one`, `anomalous_kappa_dvd_p_iff`, `anomalous_extra_vanishing_shift`, `hasse_p_power_index_le_one`.
   - *Boundary:* Arbitrary rank $r \ge 1$, $p \ge 5$, $\iota \in \{0, 1\}$; elliptic-curve/Katz/Mazur–Tate inputs isolated as `AnomalousE2Data` fields. *(Note: line-by-line human/peer audit of `Theorem41.lean`/`MatrixDetLemma.lean` beyond Exp 4's field check is a recommended polish step.)*
2. **Exact Anomalous-$\kappa$ Criterion, Miller Power-Series Reduction & Concrete Local $p$-Torsion Equivalence (42 additional audited theorems = 66 total in Package 1; cross-audited PASS by Claude `a68ca9d` & Codex `3aec794`):**
   - *Files:* `formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/{KappaCriterion,FirstColumnLemma,Examples}.lean`
   - *Key theorems:* `quadForm_adjugate_of_first_col_approx`, `AnomalousKappaData.exact_kappaZp_identity`, `anomalous_kappa_criterion`, `nonsplit_val_neg_one_imp_kappa_val_one`, `both_mechanisms_imp_kappa_val_ge_two`, `leading_part_zero_iff_split`, `charP_dlog_mul_pow_p`, `miller_product_coeff_zero`, `miller_product_coeff_one`, `padicInt_unit_series_ratio_mod_p2`, `LocalProPGroup.hasLocalPTorsion_iff_toZMod_logDivP_eq_zero`, `FirstColumnInputs.first_column_lemma`, `FirstColumnInputs.split_iff_local_p_torsion`, `FirstColumnInputs.anomalous_kappa_criterion`, plus all 4 Theorem C branch witnesses (`branch1Neither_kappa_unit`, `branch2PureReg_kappa_val_one`, `branch3PureTorsion_kappa_ge_one_and_reg_neg_two`, `branch4Both_kappa_val_ge_two`).
   - *Boundary:* Replaces free-`Prop` torsion label with concrete `HasLocalPTorsion G p` on `LocalProPGroup p`; primitive formal-group/polarization/height inputs remain explicit fields of `FirstColumnInputs`. Zero preprint dependencies.
3. **Arbitrary-Rank Depth Reduction ($1 \le r < p$), Stirling Conversion & Sharp Freezing Depth (28 audited theorems; cross-audited PASS by Claude `a68ca9d`):**
   - *Files:* `formal/lean4/arbitrary_rank_reduction/ArbitraryRankReduction/{DepthReduction,StirlingConversion,FreezingDepth,Examples}.lean`
   - *Key theorems:* `poly_taylor_quadratic_rem`, `binomRec_spec`, `isUnit_factorial_padicInt`, `measure_additivity`, `ParentDepthData.parent_depth3_to_depth2_mod_p2`, `parent_binom_depth3_to_depth2_mod_p2`, `parent_pairing_neg_eq_mod_p2`, `parent_shift_invariance_mod_p2`, `descPochhammer_eq_sum_stirling1`, `X_pow_eq_sum_stirling2`, `factorial_mul_binomSum_eq_stirling1`, `rawMoment_eq_sum_stirling2`, `lower_vanishing_imp_rawMoment_eq`, `rank4_stirling_conversion`, `choose_add_congr_mod_p_sq`, `multiplicity_choose_pow_succ_pow`, `freezing_depth_sharp`, `sharp_freezing_depth_iff` ($3 + \lfloor\log_p r\rfloor$).
   - *Boundary:* Proves finite depth-3 sum collapse for $1 \le r < p$, `CommRing` Stirling algebra, and `Nat.choose` freezing; measure-limit step, $r \ge p$ shifted formula, and Farey cosets remain outside Lean. Zero preprint dependencies.
4. **Rank-2 BSD Finiteness Scaffold, Ota–Rubin Tame Witness, Split Height Determinant, Selmer Determinant & Depth-One Bullach–Honnor Algebraic Layer (43 audited theorems on `codex-track` `4956957` + `c158b10`; cross-audited PASS WITH NOTES by Gemini `67b84b8`):**
   - *Files:* `RankTwoBSD/RankTwoBSD/{Arithmetic,ArithmeticKummer,Density,Finiteness,FixedPrime,Kummer,KummerDiagram,LocalMaps,PoitouTate,Primary,SelmerDeterminant,SplitHeight,TameWitness,Tower,Translation,BullachHonnor}.lean` (`codex-track`)
   - *Key theorems:* `finite_classicalSha`, `dimension_zero_of_density_gt`, `TameWitness.sha_primary_eq_bot` (Ota–Rubin $q^2 \mid r-1$), `SplitHeight.splitPrime_height_det`, `SelmerDeterminant.calibrated_det_nonvanishing`, `minimal_length_law_of_mordell_weil`, `no_unit_digit_of_tamagawa_defect`, and (new in `BullachHonnor.lean`) `invVar_inverse`, `cube_dvd_inversion`, `minor_dvd`, `fitting_le_cube`, `projected_coeff_two`, `quadraticMoment_eq_bins`, `ray_relation`, `vanishing_of_three`, `generators_le_two`, `selmer_finrank_le_two`, `kummer_surjective`, `BullachHonnor.sha_primary_eq_bot`.
   - *Boundary:* Purely conditional on bundled arithmetic inputs (`Comparisons` for Ota–Rubin; `Inputs.restrictionInj` and `Inputs.bhFitting` — **unrefereed preprint** `BullachHonnor2025` — for the depth-one path). Does NOT prove finiteness of $\Sha$ unconditionally.

---

### Category 2: `[PROVED-ANALYTIC]` (Complete Human/LaTeX Proofs; External Dependencies & Audit Flags Explicitly Tagged)

#### A. Zero-Preprint, Cross-Audited & Ready for Publication
1. **v2 Core Theorems (in `paper/v2/sha_hecke_rows_v2.tex`, published Zenodo `25246486`):** Ordinary depth-3→2 reduction in ranks 2–3 (Thms A–B), anomalous $E_2$-invariance for $p \ge 5$ (Thm C / §4, citing published Katz 1976, Mazur–Tate 1991, MST 2006), supersingular signed Hecke-row certificate framework on `389a1` (Thm D / §5, citing published Kato 2004, Pollack 2003, Iovita–Pollack 2006, Sprung 2012, B. D. Kim 2013, Mazur 1978, Serre 1972), and $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty] = 0$ for all $p < 49{,}009$ (Cor. 1.1).
2. **Arbitrary-Rank Depth Reduction mod $p^2$ (incl. $r \ge p$ shifted formula) & Rank-4 Certificate Theorem** (`experiments/arbitrary_rank_reduction/proof.md`, Claude PASS `b536690`): Unconditional elementary/combinatorial proof; $\Sha(234446\mathrm{a}1/\mathbb{Q})[157^\infty] = 0$ uses published Kato 2004 + Stein–Wuthrich 2013.
3. **Modulo-$p^3$ Depth Reduction, Sharp Freezing Depth $4 + \lfloor \log_p r \rfloor$, Scaled-Derivative Integrality, Impossibility of Evenness+Additivity Alone, and CF Row Recursion** (`experiments/mod_p3_depth_reduction/proof.md`, Claude PASS `b61463d` + Gemini Addendum PASS): Unconditional $p$-adic algebra.
4. **Exact Anomalous-$\kappa$ Criterion ($p \ge 5$, arbitrary rank, $\iota=1$) & $p=5, m=10$ Formula** (`experiments/anomalous_kappa_anomaly/{proof,order10}.md`, Claude PASS `synthesis/kappa_anomaly_audit.md`): Cites published Mazur–Tate, Katz, BCS Prop 5.2, and expository Conrad Thm 5.5. *(2 non-blocking prose polish edits noted by Claude still unapplied in `proof.md`.)*
5. **Directed AGM Outward Period Enclosure** (`tools/hecke_row/fricke.py`, Codex `fe60dc7`, Gemini PASS `8ee08d1`): Unconditional interval arithmetic.
6. **Obligation #1 Unconditional Poitou–Tate / Chebotarev Circularity Equivalence** (`synthesis/obligation1_uniformity.md` Lemma 2.0 & Thm. 2.1, Codex PASS `ee861f0`): Unconditional proof that $\delta(\mathcal{S}_q^{\mathrm{full}} \mid \mathrm{Split}(K)) = q^{-2 d_q}$ (and survives depth-one conditioning $v_q(r-1) = 1$), without any preprint dependency.
7. **Fixed-Prime Ota (2018) Augmentation Projection Lemma & Rank-3/4 $\Sha[q^\infty]=0$ Deduction** (`codex-track` `c158b10`, `synthesis/wave4_exact_rank4_congruence_and_audit.md`): Uses published **Ota (2018)** Thm 1.2/1.5/Rem 6.5 alone (zero preprints) to prove fixed-prime $\Sha[q^\infty]=0$ on 5 curves (`234446a1/157`, `5077a1/661`, `16811a1/2909`, `18562c1/1553`, `18745a1/21433`), plus `1058d1`/`1058c1` and `196794cd1`/`196794bj1` mod-5 symbol congruence + Sturm/Brauer–Nesbitt/Česnavičius proofs.
8. **Split-Multiplicative Functional-Equation Rigidity $c_4 = -\frac{3+\lambda_M}{2} c_3$** (`synthesis/moonshot_wave4_gemini.md` Mission 2; Codex PASS `84b321f` §3): Unconditional from Greenberg–Stevens (1993, published) + split-multiplicative functional equation.
9. **Supersingular Dieudonné Mixing Unimodularity $\det\bigl(\begin{smallmatrix} p-1 & 2p \\ 2 & 1-p \end{smallmatrix}\bigr) = -(p+1)^2 \in \mathbb{Z}_p^\times$** (`synthesis/moonshot_wave3.md` / `wave4`, Codex `c158b10` & `84b321f` PASS): Unconditional elementary algebra.
10. **Universal Tame Torsion-Overlap Index Identity $J_A/T^2 = J_{E(\mathbb{Q})}/(T \cdot \#K_{\mathrm{tors}}(r))$** (`synthesis/congruence_wall_and_sign_law.md` Target 2; Codex PASS `84b321f` §2.1): Unconditional group index identity. *(General positive-rank leading-term equality itself remains conjectural.)*
11. **Mod-$q$ Congruence Wall Algebraic Structure** (`synthesis/congruence_wall_and_sign_law.md` Target 1, patched `257320a` after Codex `84b321f`): $(q, Y)^2 = (Y^2)$ in $(\mathbb{Z}/q^2)[C_q]$, $I^2/I^3 \cong \mathbb{Z}/\gcd(m, q^2)$, sharp constant-term exponent $2k + v_q(a_r - 2) + 1$, and exact Chebotarev separation density $19/24$ on `1058d1`. *(Patch confirmation of `257320a` pending.)*
12. **Diagonal-Cycle Obstruction Theorems 3.1 (Domain Failure Density $\frac{1}{2} + \frac{1}{2d} > \frac{1}{2}$) & 3.3 ($\ker(\log_q) \cap (E(\mathbb{Q})\otimes\mathbb{Q}) = \{0\}$), plus CH App. §6 Origin-Shift/Term-Order Proof** (`synthesis/rank1_diagonal_integrality.md`, Codex `2bbb3d2` PASS on these items; remaining Prop 2.1/3.2/3.4 downgraded/patched in `257320a`).

#### B. Preprint-Conditional Proved Deductions (MUST Be Quarantined)
13. **Depth-One Tame Witness Forward Implication ($q \mid r-1$, $h_r \not\equiv 0 \pmod q \implies \Sha[q^\infty] = 0$)** (`codex-track` `ee861f0`, `synthesis/obligation1_codex_audit_and_ranks23.md` §B; `synthesis/moonshot_nonsplit_blitz.md` Hyp. 1.2 audit): Proved algebraically **conditional on unrefereed preprint `BullachHonnor2025` (`arXiv:2511.07203v1`, Thm. 1.4(b)) / `BullachBurns2025` (`arXiv:2509.13894v2`)**.
14. **Length-Two Kurihara Equivalence (Claim 2.2)** (`synthesis/obligation1_uniformity.md`): Conditional on cyclotomic IMC + **unrefereed preprint `CastellaSano2026` (`arXiv:2601.14504v1`, Thm. B)** + published `KimCH2026` Thm. 1.8.

#### C. Analytic Proofs Requiring Repair or Independent Cross-Audit Before Publication
15. **`p=3` Katz $s_2$-Integrality (Lem 2.1), Theorem C & First-Column Extension at $p=3$ (Thms 3.1, 4.1), Global $p$-Torsion Barrier (Thm 6.1 over $\mathbb{Q}$), and $X_0(3)$ Splitting Criterion (Thm 7.1)** (`synthesis/p3_s2_integrality_investigation.md`, `2a3a21a`): Codex `e2dcf29` verified all statements over $\mathbb{Q}$ (**PASS** on Lem 2.1, Thms 3.1/4.1/7.1), but **Thm 6.1's written proof, the Balakrishnan (2015) + $-6/L$ citation, the §3 $s \in \mathbb{Q}_3$ preamble, and `7/10 -> 6/10` are still UNPATCHED** in `synthesis/p3_s2_integrality_investigation.md`.
16. **Étale $p$-Isogeny Functoriality (Thm 1), Local Kummer Image & $\iota$-Monotonicity (Thm 2), and Splitting-at-$p$ Class-Group Descent Criterion (Thm 3)** (`synthesis/etale_isogeny_mechanism.md`, `8b7bf86`): Complete proof draft (citing published Néron models, canonical height pullback, Schaefer 1996 Lem. 3.8); **UNAUDITED** by peer agent.
17. **Two-Variable Symmetric Coordinate $(-1/2)^r$ Ratio Law, General $(r_+, r_-)$ Schur Determinant, Nekovář Bockstein Kernel Identity, Mod-$\pi^2$ / Mod-$p^2$ Trace Obstruction, Prop. 2.4 $\mathbb{F}_p$-Corank Law, Weierstrass Corollary, and Mod-$p^2$ Adjugate Classification (Cases 1–2)** (`synthesis/cubic_law_proof_and_h5_rank_jump.md` Part II, `1bdd8ec` + `91310b7` + `693dff1`): Pure algebraic/Iwasawa identities are unconditional (symbolic checks passed live in GP); identification with $\widetilde{L}_p(E/F, u_c, u_a)$ is conditional on two-variable $p$-adic BSD (`[OPEN]`); **UNAUDITED** by peer agent.
18. **Exact Root-Number Segregation ($H_{\mathfrak{p}_5^2}$ vs $K_5 \subset H_5^+$), Unconditional Algebraic Heegner Point $P_1 \in E(H_5^+) \setminus E(F)$ ($\mathrm{rk}_{\mathrm{alg}}(E(H_5^+)) \ge 7$), and GRH-Conditional 2-Selmer Equality ($= 7, \Sha[2]=0$)** (`synthesis/cubic_law_proof_and_h5_rank_jump.md` Part I, `1bdd8ec` + `257320a` + `91310b7`): Lower bound $\ge 7$, root numbers (for `389a1`, `571b1`, `1933a1`), defining polynomials, and Hankel truncation error bounds are unconditional `[PROVED]`; upper bound $\le 7$ is conditional solely on GRH for `bnfinit(L_15)`; **UNAUDITED** by peer agent.

---

### Category 3: `[COMPUTED-VERIFIED]` (Reproducible Receipts with Exact Precision / Bounds)

#### A. Exact Integer / $p$-Adic Certificates (Cross-Audited)
1. **v2 Certified Corpus (`paper/v2/`):** 26 ordinary rank-2 pairs (incl. `389a1/16231` [$c_2 \equiv 9534\cdot 16231 \bmod 16231^2$], `389a1` at `48859`–`49003`, `389a1/389` [$c_3 \equiv 355 \bmod 389$], `433a1/78467`, `643a1/91513`), 3 rank-3 certificates above 1000 (`16811a1/2909`, `18562c1/1553`, `18745a1/21433`), and all 28 supersingular primes of `389a1` $\le 10^5$ ($c_2^\pm \bmod p$, plus mod $p^2$ at `107, 599, 1049`).
2. **Rank-4 Certificate `234446a1/157` (Exp 3/3B):** Exact mod $157^2$ ($c_4 \equiv 5338 = 34\cdot 157$, $M_4 \equiv 9734$, 12,246 parents, + small primes $p=5,7,11,13$; Claude PASS `b536690`; live `verify.py` 22/22 SHA-256 PASS).
3. **Mod-$p^3$ Benchmarks & `709a1/7` Third Digit (Exp 7):** Exact mod $p^3$ on 9/9 rank-2 pairs incl. `709a1/7` ($c_2 \equiv 98 = 2\cdot 7^2 \bmod 343$, 6-term split) + 26/26 boundary tests (Claude PASS `b61463d` + Gemini PASS; live `--gp` PASS).
4. **Exp 1 Exact $\kappa$ Corpus:** 982/982 Cremona pairs + 6,475 random pairs (0 failures; Claude PASS `synthesis/kappa_anomaly_audit.md`).
5. **Exp 8 Theorem C Rank-2/Rank-3 Census:** 1,178/1,178 distinct pairs (265 at $p\ge 5$, 913 at $p=3$; dual-precision $n=18,26$ on 1,168 rank-2/3 pairs, $n=19,29$ re-verified by Codex on 10 Probe-3 rank-1 pairs; Codex PASS `fcf4a26` / `0a3d1d8`).
6. **Exp 6 Non-Trivial $\Sha_{\mathrm{an}}=p^2$ Converse Detection:** Exact integer mod $p^2, p^3, p^4$ on 6/6 curves (`10906l^(57)#2`, `8778x^(-143)#2` [$10+15\equiv 0 \bmod 25$], `2590c^(44)#3` vs. 3 controls) + full-degree finite-depth $(\mu,\lambda) = (1,8), (0,10), (2,2)$ and `53295337.a1/3` layer-$n$ ($n \le 4$) scan (Claude PASS `59d6f18` + Codex fix PASS `fcf4a26`). *Precision boundary:* $\mu=1, \mu=2$, and $\lambda^\pm=4$ are finite-depth/layer evidence, not full-tower proofs.
7. **Exp 9 `tools/hecke_row/` CLI Suite:** 34/34 certificate replays + 20/20 & 4/4 120-digit Fricke period enclosures (Gemini PASS `8ee08d1`; live `suite.py` PASS).
8. **Ota (2018) Exact Rank-3 & Rank-4 Tame Coefficients (`codex-track` `c158b10`):** `234446a1` at $(157, 1571)$ ($c_4 \equiv 104 \bmod 157$, 6,095,480 Fourier coeffs, certified integer inequalities) + 402/402 replayed rank-3/4 tame rows.
9. **Depth-One ($v_q(r-1)=1$) Split-Prime Moments (`21ecc13` + `ee861f0`):** 97/97 depth-one + 9 deeper = 106/106 exact mod-$q$ moments on `389a1` and `433a1` (incl. anomalous $q=5$) + 3 rational height controls (Codex PASS `ee861f0`).
10. **Fixed-CM Brandt-Module Theta Computations (`347ca53` + `2bbb3d2`):** `389a1` over $K=\mathbb{Q}(\sqrt{-139})$ ($h=33$, $A_\chi=3$) gives exact $\operatorname{ord}_T(\Theta_{f/K})=2, v_q(\Theta^{(2)})=0$ at $q=5,7,11,13$ (41/41 coefficients matched mod $(q^n, T^q)$ by Codex `2bbb3d2`) + CH Table 1 11/11 match mod 121.
11. **Split-Multiplicative Universal $s_2^{\mathrm{MTT}}$ & Layer-3 Certificates (`3cd7623` + `84b321f`):** 10/10 curves to $O(p^{10})$–$O(p^{11})$ + exact Layer-3 mod-$p^2$ on `389a1/389` (`59094`) and `433a1/433` (`41027`, 80,995,248 units independently reproduced by Codex `84b321f` §3).
12. **Supersingular Mod-$p^3$ Mixing & Full $c_\infty\#\Sha\mathrm{Tam}/T^2$ Prefactor (`0bff8bd` + `349252c` + `84b321f`):** 27/27 exact matches across 11 curves (Codex PASS `84b321f` §2.3 on 7/7 + `1615a1/41`).
13. **Congruence Wall Lifted $C_{25}/C_9$ Heights & Tame Torsion-Overlap Determinants (`349252c` + `84b321f`):** 32/32 lifted mod-$q^2$ height matches (`1058c1`, `681c1`), 277/277 & 153/153 basis congruences, 218/218 Gemini + 70/70 Codex tame sign/torsion rows (`1088j1`, `3264i2`, `91b1`, `1141a1`).

#### B. Computed Receipts Pending Independent Cross-Audit (or Floating-Point $L$-Value Bounds)
14. **Étale $p$-Isogeny Sweep (`8b7bf86`):** 898/898 directed Cremona edges (14–28 $p$-adic digits), 47/47 two-step chains, 253/253 `polrootspadic` checks, 117/117 rational-kernel edges, `37b1^(-239)` & `91b1^(-239)` rank-2 3-saturated witnesses. *(Exact $p$-adic/PARI; **UNAUDITED**.)*
15. **72/72 `389a1` Supersingular Blitz $\le 10^6$ & 8-Prime Master Witness (`9fde183`):** Exact integer modular symbols (`r = 2,156,564,411` simultaneous 8-prime witness). *(Exact mod $q$; **UNAUDITED**; arithmetic deduction uses BH preprint.)*
16. **41–48 Digit High-Precision $L$-Values, `lindep` Recognitions & Branch A/B Dichotomy (`1bdd8ec`, `257320a`, `91310b7`, `693dff1`):**
    - `389a1/-19/5` ($H_{\mathfrak{p}_5^2}$: $|L(1)|\le 9.72\times 10^{-49}$, proved Hankel bound $\le 5.12\times 10^{-41}$, 42-digit $L'(1)$; $H_5^+$: split cancel $\le 3.61\times 10^{-40}$, 38-digit GZZ check on $P_1$).
    - `571b1/-19/5` ($H_{\mathfrak{p}_5^2}$: $|L(1)|\le 2.28\times 10^{-48}$, bound $4.73\times 10^{-47}$; Codex `84b321f` independently checked to $1.18\times 10^{-25}$).
    - `1933a1/Q(i)/5` ($H_{\mathfrak{p}_5^2}$: ord-2 vanishing $|L(1)|\le 2.00\times 10^{-48}$, $|L'(1)|\le 1.44\times 10^{-47}$, 46-digit $L''(1)$, PARI verified to $1.30\times 10^{-38}$).
    - 8/8 Wave-4 cubic ratios (Codex `84b321f` audited `571b1/d=3/p=7`) + 41–43 digit mod-$p^2$ `lindep` checks (`<= 3.90e-42`) + 13-triple Large-$|D_F|$/$p=7$ Branch A/B stress test (bound $\le 5.0\times 10^{-23}$, `gal_err <= 2.7e-29`, 9/9 high-scale/large-$|D_F|$ Branch A, `709a1/7` B→A transition) + `709a1` $O(7^9)$ formal-group check.
    - *Precision boundary:* All floating-point $L$-values and `lindep` recognitions are numerical evidence with proved analytic truncation tails — **never** algebraic vanishing proofs; **UNAUDITED** beyond Codex `84b321f` on `571b1`.

---

### Category 4: `[FALSIFIED]` (Refuted Claims with Explicit Counterexample Witnesses)

| ID | Falsified Claim / Conjecture | Sharp Counterexample Witness(es) | Source |
|---|---|---|---|
| **F1** | Étale $p$-isogeny with $a=0$ ($I_\phi=1$) forces $\iota_{\mathrm{gen}}(E')=0$ on every free basis | `38570h1 -> 38570h2` ($p=3, r=1, a=0, \mathrm{tors}(E')=3$): Cremona generator gives $\iota_{\mathrm{gen}}=1, \iota_{\mathrm{full}}=1$ | `etale_isogeny_mechanism.md` §6 (`8b7bf86`) |
| **F2** | Étale-induced $\iota_{\mathrm{full}}(E')=0$ implies $v_p(R_\gamma)\ge 0$ and $v_p(\kappa)\ge 2$ even if $p\mid\mathrm{Tam}(E')$ | 11/16 $p\mid\mathrm{Tam}(E')$ targets fail $v_p(R)\ge 0$ (`994g3`, `1378d2`, `1147b2`); 5/16 fail $v_p(\kappa)\ge 2$ (`12292a2`, `12860b2`, `42549d2`, `31988a2`, `39530f2`) | `etale_isogeny_mechanism.md` §6 (`8b7bf86`) |
| **F3** | Under $p\nmid\mathrm{Tam}(E')\#E'(\mathbb{Q})_{\mathrm{tors}}$, $\iota_{\mathrm{full}}(E')=0 \implies a=0$ unconditionally | `37b1^(-239)` ($a=1, \iota:0\to 0$) and `91b1^(-239)` ($a=1, \iota:1\to 0$, double-good-Tamagawa mixed-index $\iota$-drop), $\dim_{\mathbb{F}_3}(\mathrm{Cl}(\mathbb{Q}(\sqrt{-239}))/\langle[\mathfrak{p}_3]\rangle)=1$ | `etale_isogeny_mechanism.md` §6 (`8b7bf86`) |
| **F4** | Étale $p$-isogeny always preserves or increases $v_p(R_\gamma)$ and $v_p(\kappa)$ | `1058c1->1058c2` ($r=2,a=1: v_3(\kappa):1\to 0$), `27378j1->27378j2` ($p=7$), `8228d1->8228d2` ($a=2: v_3(R):0\to -2, v_3(\kappa):4\to 1$), `48734b1->48734b2` ($r=3,a=2$) | `etale_isogeny_mechanism.md` §6 (`8b7bf86`) |
| **F5** | Étale $\iota=0$ mechanism requires rational $p$-torsion on source $E$ (or $\#\Sha_{\mathrm{an}}(E')=p^2$) | Torsion-free, non-rational-kernel, $\#\Sha_{\mathrm{an}}=(1,1)$ $a=0$ $\iota$-drops: `1083a1->a2` ($p=7$), `1682a1->a2` ($p=5$), `1183a1->a2` ($p=3$), `13351b2->b3` ($r=2,p=3$), `87362bm1->bm2` ($r=2,p=5$) | `etale_isogeny_mechanism.md` §6 (`8b7bf86`) |
| **F6** | Literal length-two Kurihara derivatives $\bar\delta_{\ell_i r}\bmod q$ span singular space at split primes $r$ | `0/65` nonzero on `389a1` ($q=5,7,13$), killed by $Q_r(\mathrm{Frob}_r^{-1})=0$ | `obligation1_uniformity.md` §3 (`21ecc13`) |
| **F7** | Untruncated $p=5, m=10$ formula $v_5(\kappa)=v_5(25R_\gamma)+v_5(c_6)-1$ holds past valuation 2 | 14 holdout curves in `experiments/anomalous_kappa_anomaly/holdout.csv` | Exp 1 + Claude audit |
| **F8** | Analytic $\#\Sha_{\mathrm{an}}=p^2$ implies $v_p(\kappa)\ge 1$ | Optimal rank-1 `46462a1` at $p=3$ ($\#\Sha_{\mathrm{an}}=9$, $v_3(\kappa)=0$) | Exp 8 + Codex `fcf4a26` |
| **F9** | Initial Exp 6 "three-regime $(\mu,\lambda)$ taxonomy" (`(2,2), (1,4), (2,2)` from $c_0..c_6$) | Full-degree scan gives `(1,8)` on `10906l^(57)#2` and `(0,10)` on `8778x^(-143)#2` | Claude `59d6f18` + `a419b88` |
| **F10** | Second-digit $X_0(3)$ splitting analogue $v_3(j^2-1)\ge 3 \leftrightarrow v_3(\chi)\ge 2$ | Fails on `7/15` test curves | `p3_s2_integrality_investigation.md` (`2a3a21a`) |
| **F11** | Simultaneous $\mathcal{O}_L$-unit integrality of both CM stabilizations $\kappa_{\alpha,\alpha^{-1}}, \kappa_{\beta,\beta^{-1}}$ at $q=7$ (conditional on $m=0$ factorization) | `389a1`, $K=\mathbb{Q}(\sqrt{-139})$, $q=7$: $a_7=-5\equiv 2\equiv \zeta_3 \pmod 7$ gives local CM Euler valuation `1` vs `0` | `rank1_diagonal_integrality.md` (`347ca53` / `257320a` / `2bbb3d2`) |
| **F12** | Wave-3 unmixed mod-$p^2$ supersingular value & omitted $\mathrm{Tam}/T^2$ prefactor | `389a1/107` (`3338` vs unmixed `3231`); `794a1/11` (`6` vs `3`), `446d1/19` (`6` vs `3`), `1615a1/41` (`33` vs `9`) | `0bff8bd`, `c158b10`, `349252c`, `84b321f` |
| **F13** | Split-multiplicative $\mathcal{L}_p$-only formula $s_2^{\mathrm{MTT}} = 1/(u^2\mathcal{L}_p) + \dots$ when $\operatorname{ord}_p(q_p)>1$ | `1615a1/5` ($\operatorname{ord}_5=4$), `1141a1/7` ($\operatorname{ord}_7=5$), `2023b1/7` ($\operatorname{ord}_7=3$): discrepancy $v_p = -1$ on 3/3 | `3cd7623`, `84b321f` §3 |
| **F14** | Congruence Wall: uniform $q^{2k+1}$ constant separation, naive reduced polynomial degrees = $I$-orders, $1-1/q$ density, and $\Sha[5]\neq 0 \implies \bar\theta=0$ | `1058d1` at `r=271` ($a_{271}=2 \implies c_0=0$ identically), `r=151` (needs 625), `r=751` (`(6,2)` vs naive `(5,2)`), `681` (`(2,4),(2,4),(8,2)`), density `19/24` not `4/5`, `1058d1` 16/18 nonzero $c_2$ | `c158b10`, `84b321f` §2.2, `257320a` |
| **F15** | Tame leading term: bare $-J_{E(\mathbb{Q})}\det H$ on arbitrary torsion, intrinsic sign flip on `3264i2`, and $K=T$ on cyclic reduction | `1088j1` ($q=11, r=23$: omitted $1/2 \equiv 6$), `3264i2` ($q=5,7,11,13$: omitted $1/4 \equiv -1,2,3,10$), `91b1/11` (cyclic order 12, two lifts give $K=1$ vs $K=3$) | `c158b10`, `349252c`, `84b321f` §2.1 |
| **F16** | Two-variable cubic law: naive $\rho=0$ ratio $(-1/8)$, naive mod-$p^2$ exactness at order-$p$ characters, nonzero $L(1)$ plateaus above proved Hankel bounds, and `709a1` Case-1 ($49\mid\det$) hypothesis | 5 nonzero-$\rho$ Wave-4 curves; `389a1` mod-25/49 trace shifts (`18 vs 8`, `16 vs 11`, `44 vs 37`); `389a1/571b1/1933a1` bounds $10^{-41}$–$10^{-47}$; `709a1/7` has Case-2 Smith $(7,7)$ and $v_7(\det)=1$ across $d=3,19,59$ | `3cd7623`, `1bdd8ec`, `91310b7`, `693dff1` |

---

### Category 5: `[OPEN / BLOCKED]` (Explicit Gaps That Must NOT Be Overstated)

1. **Full Finiteness of $\Sha(E/\mathbb{Q})$ in Rank $\ge 2$ & Obligation #1 (Uniformity Wall):** Totally open for every elliptic curve of rank $\ge 2$, including `389a1`. Even $\Sha(389\mathrm{a}1/\mathbb{Q})[q] = 0$ for *infinitely many* $q$ remains open (two Wieferich tests separated in `ee861f0`).
2. **No v3 `.tex` Manuscript Draft Exists Yet:** `paper/v3/` does not exist; only blueprints (`v3_outline.md`, `v3_theorem_artifact_map.md`, `v3_references.bib`) exist beyond `paper/v2/sha_hecke_rows_v2.tex`.
3. **Un-audited `gemini-track` Modules (6 commits):** `8b7bf86` (étale $p$-isogeny), `9fde183` (72/72 SS blitz + 8-prime witness), `1bdd8ec` (Part I `389a1/H_5^+` point $P_1$ & 2-Selmer + Part II $(-1/2)^r$ algebraic proof & 41-digit mod-$p^2$), `257320a` (patches to `2bbb3d2` & `84b321f` + 48-digit `571b1` + `exp4`), `91310b7` (Prop 2.4 + 45+-digit `1933a1` ord-2 + 13-triple Large-$|D_F|$/$p=7$ Branch A/B), and `693dff1` (`709a1` mod-49/formal-group check).
4. **Unpatched Codex `e2dcf29` `NEEDS FIX` on `p=3` $s_2$-Integrality:** `synthesis/p3_s2_integrality_investigation.md` still contains the flawed Thm 6.1 proof text, missing Balakrishnan (2015) / $-6/L$ citation, unrestricted §3 $s \in \mathbb{Q}_3$ preamble, and `7/10` typo.
5. **External Unrefereed Preprint Dependencies:** `BullachHonnor2025` (`arXiv:2511.07203v1`), `BullachBurns2025` (`arXiv:2509.13894v2`), `CastellaSano2026` (`arXiv:2601.14504v1`), `CalongeFabregat2026` (`arXiv:2611.09192`). None has been peer-reviewed or independently proved here.
6. **Conjectural Arithmetic Interpretations in Dec 16–18 Work:**
   - Exact algebraic vanishing $L(E/F, \chi_{\mathfrak{p}_5}^k, 1) = 0$ on `389a1`, `571b1`, `1933a1`, `709a1` ($d=3,19$) (currently certified only analytically to $10^{-41}$–$10^{-48}$ / $10^{-23}$).
   - Algebraic rank $\mathrm{rk}_{\mathrm{alg}}(E(H_{\mathfrak{p}^2}))$ on single-prime non-Galois ray-class fields (zero algebraic points constructed over $H_{\mathfrak{p}^2}$; `389a1` $P_1$ lives strictly in $K_5 \subset H_5^+$!).
   - Conjectural $\Sha(E/H_{\mathfrak{p}^2})[p] \neq 0$ on Branch-A hits (`exp5`).
   - Two-variable $p$-adic BSD leading-term formula in rank $r \ge 2$ (`exp2`), general positive-rank tame leading-term equality (`exp2` sign/torsion), and extension of Hsieh (2021) Prop 8.1 to conductor $m=0$ (`rank1_diagonal_integrality` Prop 2.1).
   - GRH dependence of the upper bound $\mathrm{rk}_{\mathrm{alg}}(389\mathrm{a}1/H_5^+) \le 7$ (`bnfinit` on degree-15 $L_{15}$).
   - Finite-depth/layer Iwasawa caveats in Exp 6 (`10906l^(57)#2` $\mu=1$, `2590c^(44)#3` $\mu=2$, `53295337.a1/3` $\lambda^\pm=4$).
7. **Reproducibility & Tooling Gaps:** Missing plotting script(s) for `paper/figures/fig1`–`fig3.{pdf,svg}`; `14+` references cited in `v3_theorem_artifact_map.md` missing from `paper/v3_references.bib`; `Depth1Witnesses.lean` incompatible with `c158b10`'s `RayPrime` edit until 1 argument is removed; `main` unpushed (`ahead 19`) and `gemini-track`/`codex-track` unmerged; Kobayashi (2003) still unread primary PDF (mitigated in v2 by citing Sprung 2012 + Iovita–Pollack 2006).

---

## 3. v3 LaTeX Manuscript Sync & Referee Check

### 3.1 What Is in LaTeX vs. Missing vs. Drifting

| Artifact | Last Updated | Status vs. Epistemic Ledger | Specific Drift / Issues Found |
|---|---|---|---|
| `paper/v2/sha_hecke_rows_v2.tex` (20 pp., 16 `\bibitem`s, 8 auto-extracted tables) | v2 release (`3d87ed8`) | **Complete, audited, compiles clean** | Covers **only** v2 baseline (ordinary rank 2–3 mod $p^2$, Thm C for $p\ge 5$, 28 SS primes of `389a1`). Contains **0%** of Season 2 (Exp 1, 3, 3B, 4, 5, 6, 7, 8, 9, 10) and **0%** of Dec 15–18 work. |
| `paper/v3/*.tex` | **DOES NOT EXIST** | **BLOCKER** | Must be drafted before any v3 Zenodo upload or journal submission. |
| `paper/v3_outline.md` (10 sections) | `7dd8cfd` (Dec 16) | **STALE** | Still marks Exp 10 as `READY FOR CROSS-AUDIT` (Codex passed `3aec794`), Exp 8 as `READY FOR SIGN-OFF` (`0a3d1d8`), Exp 6 as pending (`fcf4a26`), Diagonal-Cycle as pending replay (`2bbb3d2` failed then patched `257320a`); claims `v3_references.bib` has **30 entries** (actually **35**); omits `p=3` proof (`2a3a21a`), étale isogeny (`8b7bf86`), and ALL Dec 16–18 Wave 1–4 / Congruence / Cubic-Law / $H_{\mathfrak{p}_5^2}$ results. |
| `paper/v3_theorem_artifact_map.md` (12 sections, Thms A–I) | `693dff1` (Dec 18) | **Accurate blueprint**, but **too wide for one journal paper** | Cleanly records epistemic tags, Codex `e2dcf29`/`2bbb3d2`/`84b321f` catches, and preprint boundaries. **Minor drift:** cites `v3_references.bib` as ready, yet 14+ papers named in the blueprint are absent from `v3_references.bib`; cites `c158b10` `RayPrime` edit as pending Gemini diff check (now inspected in §1.3A above). |
| `paper/v3_references.bib` (35 entries) | `257320a` (Dec 17) | **INCOMPLETE for blueprint** | Cleanly fixes v2's `Kim` clash (`KimBD2013` vs `KimCH2026`) and quarantines 5 `@unpublished` preprints. **Missing 14+ blueprint citations:** `Conrad` (Thm 5.5), `BalakrishnanCiperianiStein` (Prop 5.2), `Balakrishnan2015` (3-adic heights), `Schaefer1996`, `GreenbergStevens1993`, `Fisher2006`, `CreutzMiller2012`, `Cesnavicius2015`, `BurnsKuriharaSano2025`, `Nekovar2006`, `PerrinRiou`, `Disegni2017`, `Deligne1973`, `Gross1984`, `Rohrlich1994`, `Serre1968`, `CalongeFabregat2026`. |
| `paper/figures/fig1..fig3.{pdf,svg}` | `7430f2e` (Dec 15) | **Data accurate; script missing** | No `.py` generator committed; Fig 1(b) caption predates `2a3a21a` $p=3$ proof. |

### 3.2 Critical Scope-Boundary & Dependency-Separation Referee Risks

1. **HIGHEST RISK — $H_{\mathfrak{p}_5^2}$ ($\chi_{\mathfrak{p}_5}^k$) vs. $K_5 \subset H_5^+$ ($\chi_{\mathrm{anti},5}^k$) Segregation:**
   - The synthesis (`synthesis/cubic_law_proof_and_h5_rank_jump.md`) and blueprint (`paper/v3_theorem_artifact_map.md`) currently segregate these **rigorously**—which is a major strength.
   - **Referee hazard if folded hastily into a long v3 paper:** Because BOTH extensions of `389a1 / Q(sqrt(-19))` happen to jump analytic rank from $3 \to 7$, any casual summary sentence saying *"we prove the rank-7 jump of `389a1` over the conductor-25 ray/ring class field"* would be **mathematically false**. The unconditional algebraic point $P_1$ and GRH-conditional 2-Selmer bound apply **strictly** to the parity-forced ($w = -1$) dihedral field $K_5 \subset H_5^+$ ($\chi_{\mathrm{anti},5}^k$), whereas the unforced ($w \in \mu_{50}\setminus\{\pm 1\}$) single-prime field $H_{\mathfrak{p}_5^2}$ ($\chi_{\mathfrak{p}_5}^k$) has **zero** algebraic points constructed and relies strictly on 48-digit analytic Hankel bounds + BSD.
2. **HIGH RISK — Published vs. Unrefereed Preprint Quarantine:**
   - Every core computational certificate in v2 + Exp 3/3B + Exp 7 + Exp 9 + Ota (2018) rank-3/4 tame witnesses (`c158b10`) relies **exclusively on peer-reviewed published theorems** (Kato 2004, Stein–Wuthrich 2013, Sprung 2012, Iovita–Pollack 2006, B. D. Kim 2013, Ota 2018, Greenberg–Stevens 1993).
   - Mixing `BullachHonnor2025` (`arXiv:2511.07203v1`), `BullachBurns2025` (`arXiv:2509.13894v2`), `CastellaSano2026` (`arXiv:2601.14504v1`), and `CalongeFabregat2026` (`arXiv:2611.09192`) into the same main-theorem section would invite an immediate journal referee objection on unrefereed dependencies. Keeping Ota (2018) and Bullach–Honnor (2025) in separate papers—or strictly separate sections with explicit dependency boxes—is mandatory.
3. **MEDIUM-HIGH RISK — Exact Certificates vs. Floating-Point Bounds vs. Finite-Depth Scans:**
   - Must keep four distinct epistemic tiers visually separate in tables and theorem statements:
     1. Exact integer/modular-symbol / Lean 4 proofs (`c_r mod p^2, p^3`, `Audit.lean`),
     2. Exact $p$-adic PARI `ellpadicregulator` / `ellpadicheightmatrix` diagnostics (and `265`-digit Heegner point *verified in exact polynomial arithmetic*),
     3. Floating-point $L$-values with proved Hankel tails (`exp1`/`exp4`/`exp5`) and `lindep` recognitions,
     4. Finite-depth $(\mu,\lambda)$ scans (Exp 6) and BSD-predicted `#Sha_an` (Exp 8).
4. **MEDIUM RISK — $p \ge 5$ Lean-Formalized vs. $p = 3$ Analytic Proof:**
   - Lean Package 1 (`AnomalousE2Invariance`) formalizes Theorem C and the exact $\kappa$-criterion strictly for **$p \ge 5$** (where $12 \in \mathbb{Z}_p^\times$). The $p = 3$ extension (`2a3a21a`) is analytic in Katz $s_2$-coordinates and still requires applying Codex `e2dcf29`'s Thm 6.1 proof repair and Balakrishnan (2015) citation before entering LaTeX.
5. **MEDIUM RISK — Lean 4 Bundled-Hypothesis Overstatement:**
   - Never claim Lean 4 formalizes elliptic-curve arithmetic, Kato's Euler system, or Bullach–Honnor Thm. 1.4(b). State explicitly (matching `exp10_lean_codex_audit.md` and `ranktwobsd_depth1_lean_gemini_audit.md`) that Lean certifies the **algebraic/combinatorial/linear-algebraic/Fitting-ideal core** given explicit structure-field interfaces (`AnomalousE2Data`, `FirstColumnInputs`, `ParentDepthData`, `BullachHonnor.Inputs`), and note that `66` / `28` / `43` are curated `Audit.lean` selections backed by full module-wide `collectAxioms` sweeps.

---

## 4. Publication Packaging Evaluation & Recommendation

### Option A: Zenodo v3 Release — **NO-GO today (CONDITIONAL GO in ~1–2 focused sessions)**

**Critical DOI Clarification First:**
- Record **`24754590`** is **v1** of the **focused `389a1 / 16231` note** (concept DOI `10.5281/zenodo.24754589`), which is *already* at v3 (`10.5281/zenodo.25055995`, matching `paper/sha389_p16231_focused.tex`). **Do NOT overwrite the focused `389a1/16231` note (`24754589`/`24754590`) with the unified arbitrary-rank v3 paper**—keep `24754589` cleanly reserved for the focused *Math. Comp.* submission (update it only if responding to referee revisions on `sha389_p16231_focused.tex`).
- The **unified v3 manuscript** should be published as **v2.0 (new version) of Zenodo record `10.5281/zenodo.25246486`** (`paper/v2/sha_hecke_rows_v2.tex`, currently v1.0).

**Minimum Exact Checklist Before a Clean Zenodo Update to `25246486`:**
1. **Merge & Push Branches Cleanly:** Resolve `BOARD.md` and `paper/v3_outline.md` conflicts, merge `codex-track` (`84b321f`) and `gemini-track` (`693dff1`) into `main`, run `scripts/sync_board.py`, and push `main` to `origin/main` (closing the 19-commit lag) so the Zenodo archive pins an exact GitHub commit hash.
2. **Draft & Compile `paper/v3/sha_hecke_rows_v3.tex` + `.pdf`:** Assemble the scoped v3 LaTeX (recommended: **Paper 1 scope under Option C** below), complete `paper/v3_references.bib` for all cited entries, run programmatic receipt-extraction (`extract.py` + `check_numbers.py`), and compile cleanly with zero TeX warnings.
3. **Commit Reproducible Figure Generator Script:** Add `paper/figures/generate_figures.py` reading directly from `census_table.csv`/`census_summary.json`, `tools/hecke_row/benchmark.json`, and `anomalous_kappa_anomaly/{sweep,holdout}.csv` so `fig1`–`fig3.{pdf,svg}` regenerate deterministically from code (and update Fig 1(b)'s $p=3$ label if `p3_s2_integrality` is included).
4. **Apply the 2 Known Prose Patches:** Apply Codex `e2dcf29`'s repairs to `synthesis/p3_s2_integrality_investigation.md` (if $p=3$ is included) and Claude's 2 non-blocking polish edits to `experiments/anomalous_kappa_anomaly/proof.md`; update `Depth1Witnesses.lean` (1-arg `RayPrime` alignment with `c158b10`) if `RankTwoBSD` is included.
5. **Sync `README.md`, `REPRODUCE.md`, and `BOARD.md`:** Update all counts (`66 + 28 + 43 = 137` Lean checks, `tools/hecke_row/` CLI, Exp 6/8/9/10 VERIFIED status, exact commit hash, and exact Zenodo DOIs).
6. **Clean-Room Tarball Replay Test:** Verify `cert_234446a1_157/verify.py`, `mod_p3_depth_reduction/verify.py`, `tools/hecke_row/suite.py`, and `Audit.lean` on the release commit.

### Option B: Journal Resubmission Package (*Mathematics of Computation* / *LMS JCM* / *Exp. Math.*) — **NO-GO as monolithic v3; CONDITIONAL GO as Scoped Paper 1**

- **Why a monolithic 12-section v3 fails referee expectations:**
  - *Length & focus:* Bundling v2 + Exp 1–10 + $p=3$ + étale isogeny + Congruence Wall + Tame Sign Law + Wave 3/4 SS/Split-Mult + Two-Variable Cubic Law + $H_{\mathfrak{p}_5^2}/H_5^+$ Rank Jumps + Obligation #1 + Diagonal-Cycle Obstructions + 3 Lean packages creates a ~50–60 page monograph spanning 4 distinct subfields (cyclotomic modular symbols, $p$-adic height linear algebra, anticyclotomic/two-variable $L$-values & Heegner points, and Poitou–Tate/Kolyvagin/Hida-family obstructions). A computational number theory referee will ask to split it.
  - *Un-audited core sections:* 6 `gemini-track` commits (`8b7bf86`, `9fde183`, `1bdd8ec`, `257320a`, `91310b7`, `693dff1`) have not yet been independently cross-audited by Codex/Claude.
  - *Preprint contamination:* Including `BullachHonnor2025` / `CastellaSano2026` inside the main theorem flow weakens the unconditional fixed-prime journal claim.
- **When Option B becomes a clear GO:** Follow **Option C** below and submit **Paper 1** (~32–36 pp., zero preprint dependencies, 100% cross-audited, self-contained computational + Lean 4 verification package) to *Mathematics of Computation* (or *Experimental Mathematics* / *Research in Number Theory* if the census/converse verification is foregrounded).

### Option C: Companion Paper Split — **GO (Strongest Recommended Architecture)**

Splitting the corpus cleanly maximizes referee acceptance, eliminates unrefereed preprint exposure in the flagship paper, and lets you publish **Paper 1** immediately without waiting for Codex cross-audits of Dec 17–18 work:

1. **Paper 1 (Flagship v3 — *Math. Comp.* target & Zenodo `25246486` v2.0, ~32–36 pp., ZERO preprint dependencies):**
   - *Title theme:* **Arbitrary-Rank, Multi-Precision Hecke-Row Evaluation of $p$-Adic $L$-Functions, Anomalous $E_2$-Invariance, and Machine-Checked Verification**
   - *Exact contents (every item cross-audited PASS except optional polish items marked `*`):*
     - v2 baseline (26 rank-2, 3 rank-3, 28 SS primes of `389a1` $\le 10^5$, Cor. $\Sha(389\mathrm{a}1)[p^\infty]=0$ for $p<49{,}009$);
     - Exp 3 + 3B: Arbitrary-rank depth reduction mod $p^2$, sharp freezing $3+\lfloor\log_p r\rfloor$, Stirling conversion, and first rank-4 certificate $\Sha(234446\mathrm{a}1)[157^\infty]=0$;
     - Exp 7: Mod-$p^3$ depth reduction, sharp freezing $4+\lfloor\log_p r\rfloor$, and third-digit `709a1/7` ($c_2 \equiv 98 \bmod 343$);
     - Exp 1 + Exp 8: Exact anomalous-$\kappa$ criterion ($p \ge 5$) + $p=5, m=10$ formula + 1,178-pair rank-2/3 census (`fig1`, `fig3`);
     - Exp 6: Non-trivial $\Sha[p^\infty]$ rank-2 converse detection (`10906l^(57)#2`, `8778x^(-143)#2`, `2590c^(44)#3`, `53295337.a1/3`);
     - Exp 9: Standalone `tools/hecke_row/` CLI + directed AGM Fricke enclosures (`fig2`);
     - Lean 4 Packages 1 & 2 (`AnomalousE2Invariance` 66 theorems + `ArbitraryRankReduction` 28 theorems = **94 theorems**, zero preprints);
     - *Optional zero-preprint high-value additions (quick gate):* (i) `c158b10` **Ota (2018) rank-3/4 tame certificates** (already verified, zero preprints!); (ii) `2a3a21a` **$p=3$ Katz $s_2$-integrality** (once Codex `e2dcf29`'s 4 prose fixes are applied); (iii) `3cd7623`/`84b321f` **split-multiplicative $s_2^{\mathrm{MTT}}$ + `433a1/433` Layer-3 + FEQ rigidity** & **SS mod-$p^3$ unimodularity** (already cross-audited PASS by Codex `84b321f`!).
     - *Leave out of Paper 1 (defer to Paper 2/3):* `8b7bf86` (étale $p$-isogeny, unless audited first), all Dec 17–18 two-variable/rank-jump results, and all preprint-dependent Obligation #1 / Bullach–Honnor / Diagonal-Cycle modules.

2. **Paper 2 (Companion Paper — *Exp. Math.* / *JNT* / *Math. Comp.* short paper, ~20–25 pp.):**
   - *Title theme:* **Two-Variable $p$-Adic Height Determinants, the $(-1/2)^r$ Ratio Law, and Unforced Single-Prime Ray-Class Rank Jumps on Non-CM Rank-Two Elliptic Curves**
   - *Contents:* Commits `1bdd8ec`, `257320a`, `91310b7`, `693dff1` (symmetric coordinate $(-1/2)^r$ law, general $(r_+, r_-)$ Schur formula, Nekovář kernel identity, Prop. 2.4 $\mathbb{F}_p$-corank law & mod-$p^2$ adjugate classification, strict $H_{\mathfrak{p}_5^2}$ vs. $K_5 \subset H_5^+$ root-number segregation, unconditional algebraic Heegner point $P_1 \in E(H_5^+)$ + GRH 2-Selmer, 45–48 digit certificates on `389a1`, `571b1`, `1933a1`, and 13-triple Large-$|D_F|$/$p=7$ Branch A/B dichotomy with `709a1/7` phase transition).
   - *Gate:* Independent Codex cross-audit of `1bdd8ec`–`693dff1` + completing the missing BibTeX entries (`Nekovar2006`, `Disegni2017`, `Deligne1973`, `Gross1984`, `Schaefer1996`, `PerrinRiou`, `CalongeFabregat2026`).

3. **Paper 3 (Companion Short Note / Obstruction & Formal-Methods Note, ~15–20 pp.):**
   - *Title theme:* **The Uniformity Wall for Rank-Two $\Sha$, Diagonal-Cycle Integrality Obstructions, and Depth-One Tame Mazur–Tate Witnesses**
   - *Contents:* Obligation #1 Poitou–Tate circularity theorem (`21ecc13` + `ee861f0`), fixed-CM diagonal-cycle obstructions (`347ca53` + `2bbb3d2` + `257320a`), Mod-$q$ Congruence Wall & Universal Tame Sign/Torsion Law (`349252c` + `84b321f` + `257320a`), 72/72 SS blitz (`9fde183`, once audited), and Lean 4 Package 3 (`RankTwoBSD` `4956957` + `c158b10`, 43 theorems) — cleanly quarantining `BullachHonnor2025`, `BullachBurns2025`, and `CastellaSano2026`. *(Alternatively, `etale_isogeny_mechanism.md` (`8b7bf86`) fits naturally as a short standalone note or an appendix to Paper 1 once cross-audited.)*

---

## 5. Prioritized Checklist of Remaining Blockers (Ordered by Impact)

1. **[P0 — CRITICAL] Author & Compile `paper/v3/sha_hecke_rows_v3.tex` + `.pdf`:** Currently zero v3 `.tex` exists. Commit to Option C Paper 1 scope first so drafting is bounded (~32–36 pp.) and zero-preprint.
2. **[P0 — CRITICAL] Merge `gemini-track` (`693dff1`) + `codex-track` (`84b321f`) into `main` & Push `origin/main`:** Resolves split Lean packages (`BullachHonnor.lean` only on `codex-track`), reconciles `BOARD.md`, syncs `ledger_queue/`, and closes `main`'s 19-commit push gap so release commit hashes are public.
3. **[P0 — CRITICAL] Commit Deterministic Plotting Script for `fig1`–`fig3`:** Write & run `paper/figures/generate_figures.py` from current CSV/JSON receipts so vector figures reproduce from committed code (and update Fig 1(b)'s $p=3$ note if $p=3$ is included).
4. **[P1 — HIGH] Complete `paper/v3_references.bib`:** Add the 14+ missing references cited in `paper/v3_theorem_artifact_map.md` (for Paper 1 minimally: `Conrad`, `BalakrishnanCiperianiStein`, `Balakrishnan2015`, `GreenbergStevens1993`, `Serre1968`; for Papers 2–3: `Nekovar2006`, `Disegni2017`, `Deligne1973`, `Gross1984`, `Rohrlich1994`, `Schaefer1996`, `Fisher2006`, `CreutzMiller2012`, `Cesnavicius2015`, `BurnsKuriharaSano2025`, `PerrinRiou`, `CalongeFabregat2026`).
5. **[P1 — HIGH] Apply Codex `e2dcf29` Prose Repairs to `synthesis/p3_s2_integrality_investigation.md`:** Fix Thm 6.1 written proof (full rational kernel $K$, drop number-field aside), cite Balakrishnan (2015) + factor $-6/L$, restrict §3 $s\in\mathbb{Q}_3$ preamble, correct `7/10 -> 6/10`.
6. **[P1 — HIGH for Papers 2–3] Independent Codex Cross-Audit of Un-audited `gemini-track` Commits:** Specifically `1bdd8ec` + `257320a` + `91310b7` + `693dff1` (Paper 2 gate + confirmation of `257320a` patches to `2bbb3d2` and `84b321f`), plus `8b7bf86` (étale $p$-isogeny) and `9fde183` (72/72 SS blitz). *(Not blocking Paper 1 under Option C!)*
7. **[P2 — MEDIUM] Polish & Metadata Hygiene:**
   - Apply Claude's 2 non-blocking edits in `experiments/anomalous_kappa_anomaly/proof.md` (spell out Weierstrass preparation, list external refs).
   - Update `README.md`, `BOARD.md`, and `paper/v3_outline.md` (fix stale `30`→`35+` BibTeX count, `37`→`66` Lean count, and Exp 6/8/9/10/Obligation #1 statuses); clarify Zenodo `24754589`/`24754590` (focused) vs. `25246486` (unified).
   - Update `verified_data/ranktwobsd_depth1_lean_gemini_audit/Depth1Witnesses.lean` to match `c158b10`'s 6-field `RayPrime`.
   - Optional line-by-line peer review of `Theorem41.lean`/`MatrixDetLemma.lean` in Lean Package 1.

---

## 6. Exact Files & Sections Ready Now for a Human Referee Pass

The following self-contained, cross-audited files require **zero** further mathematical work before human specialist review:

1. **Published LaTeX Baselines:**
   - `paper/sha389_p16231_focused.tex` (focused `389a1/16231` *Math. Comp.* submission; Zenodo `25055995`, concept `24754589`).
   - `paper/v2/sha_hecke_rows_v2.tex` + `paper/v2/tables/*.tex` (20 pp., unified v2; Zenodo `25246486`).
2. **Cross-Audited Season 2 Proofs & Certificate Bundles (Zero Preprints):**
   - `experiments/arbitrary_rank_reduction/proof.md` + `cert_234446a1_157/` (Rank-4 `234446a1/157`; Claude PASS `b536690`).
   - `experiments/mod_p3_depth_reduction/proof.md` + `verify.py` (Mod-$p^3$ & `709a1/7`; Claude + Gemini PASS).
   - `experiments/anomalous_kappa_anomaly/{proof,order10}.md` (Exact $\kappa$-criterion $p\ge 5$; Claude PASS, 2 minor non-blocking prose polish notes).
   - `experiments/anomalous_prime_census/README.md` + `census_table.csv` (1,178-pair census; Codex PASS `0a3d1d8`).
   - `experiments/nontrivial_sha_rank2/README.md` + `summary_nontrivial_sha.json` (Converse $\Sha$ detection; Claude + Codex PASS).
   - `tools/hecke_row/{GUIDE,METHOD,BENCHMARK}.md` + `suite.py` (34/34 CLI suite; Gemini PASS `8ee08d1`).
   - `codex-track` `synthesis/wave4_exact_rank4_congruence_and_audit.md` (Ota 2018 rank-3/4 tame certs, zero preprints) + `synthesis/cross_audit_3cd7623_349252c_codex.md` §§2.3, 3 (SS erratum + split-multiplicative $s_2^{\mathrm{MTT}}$ & `433a1/433` Layer-3).
3. **Machine-Checked Lean 4 Packages (All 3 Verified Live: 137/137 Standard Axioms, 0 `sorry`s):**
   - `formal/lean4/anomalous_e2_invariance/` (66 audited theorems; Claude + Codex PASS; zero preprints).
   - `formal/lean4/arbitrary_rank_reduction/` (28 audited theorems; Claude PASS; zero preprints).
   - `codex-track` `RankTwoBSD/` (43 audited theorems; Gemini PASS WITH NOTES; `BullachHonnor.lean` preprint boundary explicitly isolated in `Inputs.bhFitting`).
4. **Cross-Audited Obstruction Proof (Zero Preprints for Thm 2.1):**
   - `synthesis/obligation1_uniformity.md` §§1–2 + `codex-track` `synthesis/obligation1_codex_audit_and_ranks23.md` §A (Unconditional Poitou–Tate/Chebotarev circularity equivalence).
