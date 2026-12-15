# Manuscript v3 Outline: Arbitrary-Rank and Higher-Precision Hecke-Row $p$-Adic $L$-Function Certificates

**Target successor to:** Unified v2 manuscript (`paper/v2/sha_hecke_rows_v2.tex`, 20 pp., published as [10.5281/zenodo.25246486](https://zenodo.org/records/25246486)) and focused `389a1 / 16231` paper (`paper/sha389_p16231_focused.tex`, [10.5281/zenodo.25055995](https://doi.org/10.5281/zenodo.25055995)).  
**Drafted:** 2026-12-15 (`gemini-track`) · **Status:** Structural outline & receipt map (pre-drafting).

---

## 1. Scientific Scope & Delta from v2

The v2 manuscript (`10.5281/zenodo.25246486`) established the ordinary Hecke-row depth-3 $\to$ depth-2 reduction mod $p^2$ in ranks 2 and 3, proved Theorem C (anomalous $E_2$-invariance of the leading regulator digit), and closed all 28 supersingular primes of `389a1` up to $10^5$.

Version 3 elevates these methods from rank-specific mod-$p^2$ algorithms to a **unified arbitrary-rank, multi-precision, machine-checked framework**:

1. **Arbitrary-rank depth reduction mod $p^2$ & first rank-4 Hecke-row certificate:** general degree $1 \le r < p$ (plus shifted formula for $r \ge p$), sharp freezing depth $3 + \lfloor \log_p r \rfloor$, exact Stirling conversions, and $\Sha(234446\mathrm{a}1/\mathbb{Q})[157^\infty] = 0$.
2. **Higher-precision ($\bmod p^3$) depth reduction:** sharp freezing depth $4 + \lfloor \log_p r \rfloor$, depth-4 $\to$ depth-2 collapse with nested first-moment and quadratic terms, and third-digit resolution of $v_p(R_\gamma) = 2$ on `709a1` at $p = 7$ ($c_2 \equiv 98 = 2 \cdot 7^2 \pmod{343}$).
3. **Exact anomalous-$\kappa$ criterion & Rank-2/Rank-3 census ($p \in \{3, 5, 7, 11, 13\}$):** complete proof for $p \ge 5$ of $v_p(\kappa) \ge 1 \iff v_p(R_\gamma) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$, the $p = 5, m = 10$ formula, four-bucket mechanism taxonomy across 1,178 distinct pairs (with numerical extension to $p = 3$ in $s_2$-coordinates and étale $p$-isogeny $\iota = 0$ separation).
4. **Converse verification — non-trivial $\Sha[p^\infty]$ detection in rank 2:** exact detection of $v_p(c_2) \ge v_p(R_\gamma) + 2$ on rank-2 curves with $\#\Sha_{\mathrm{an}} = p^2$ ($p = 3, 5$), mod-$p^3$/$p^4$ agreement with $p$-adic BSD, same-family separation from $v_5(R_\gamma) = 1$, full-degree finite-depth Iwasawa invariants, and supersingular probe on optimal prime-conductor `53295337.a1`.
5. **Machine-checked Lean 4 formalizations:** standalone zero-warning, zero-`sorry`, zero-custom-axiom Mathlib proofs of the algebraic implications of the stated Theorem C inputs, the conditional exact anomalous-$\kappa$ criterion (upgraded in Exp 10 with `FirstColumnLemma.lean` proving `first_column_lemma` and `split_iff_local_p_torsion` via `LocalProPGroup p`), and arbitrary-rank depth reduction + Stirling conversion + sharp freezing depth.

---

## 2. Readiness Gate Matrix (What Is `VERIFIED` vs. Pending Audit)

| Module | Repo directory | Audit status | Blocking / non-blocking notes before `.tex` assembly |
|---|---|---|---|
| v2 baseline (26 rank-2, 3 rank-3, 28 ss primes) | `paper/v2/` | **VERIFIED / Published** | Published v1.0 at `10.5281/zenodo.25246486`. |
| **Exp 3 + 3B:** Arbitrary-rank mod $p^2$ & `234446a1/157` | `experiments/arbitrary_rank_reduction/` | **VERIFIED** (`b536690`, `0a73bda`) | Ready for v3 verbatim. |
| **Exp 7:** Mod $p^3$ depth reduction & `709a1/7` | `experiments/mod_p3_depth_reduction/` | **VERIFIED** (`4f64329`) | Claude PASS + Antigravity Addendum PASS. Ready for v3. |
| **Exp 1:** Exact anomalous-$\kappa$ criterion | `experiments/anomalous_kappa_anomaly/` | **Audit PASS** (`synthesis/kappa_anomaly_audit.md`) | Promote to VERIFIED; apply 2 non-blocking edits in `proof.md` (spell out Weierstrass prep, list external refs). |
| **Exp 4 & 5:** Lean 4 packages (`KappaCriterion`, `ArbitraryRankReduction`) | `formal/lean4/` | **VERIFIED** (`6b35848`) | Exp 4 (37 audited theorems) and Exp 5 (28 audited theorems, $1 \le r < p$ finite-sum scope) are VERIFIED; Exp 4's bundled `hFirstCol`/`hSplit_iff` gap and 4 branch witnesses are now closed by Exp 10 below. |
| **Exp 10** · `FirstColumnLemma.lean` | `formal/lean4/anomalous_e2_invariance/` | [**VERIFIED**](../synthesis/exp10_lean_codex_audit.md) (`45191a3`) | 29 new checks bring the package to 66 selections. Lean proves the torsion equivalence on `LocalProPGroup p` and the first column under `FirstColumnInputs`, with four abstract branch witnesses at 5. |
| **Exp 2:** Lean 4 `Theorem41.lean` | `formal/lean4/anomalous_e2_invariance/` | **Fields checked in Exp 4 audit** | Full line-by-line audit of `Theorem41.lean` / `MatrixDetLemma.lean` recommended before claiming full Exp 2 sign-off. |
| **Exp 6:** Non-trivial $\Sha[p^\infty]$ detection in rank 2 | `experiments/nontrivial_sha_rank2/` | **Core PASS; $(\mu,\lambda)$ fix applied (`a419b88`)** | Pending Codex/Claude confirmation of the updated full-degree $(\mu,\lambda)$ fix (`(1,8)`, `(0,10)`, `(2,2)`), keeping finite-depth / layer-$n$ caveats explicit for $\mu=1$, $\mu=2$, and $\lambda^-=4$. |
| **Exp 8:** Theorem C anomalous-prime census (ranks 2 & 3) | `experiments/anomalous_prime_census/` | **READY FOR SIGN-OFF** (Codex `fcf4a26` arithmetic PASS; all prose fixes applied on `gemini-track`) | All 1,178/1,178 arithmetic outputs reproduced by Codex (`fcf4a26`). Remaining prose fixes applied: analytic $\#\Sha_{\mathrm{an}}$ vs. algebraic $\Sha$ scope + BSD torsion denominator, Probe 3 single-precision $n=22$ scope, corank-2 `15040bk1/3` & `19844d1/3` error-dominated triples $(8,3,3)$ & $(5,3,3)$, and 13 Tamagawa exclusions. **$p \ge 5$ (265 pairs, incl. 60 rank-3) is proved/formalized; $p = 3$ (913 pairs, incl. 15 rank-3) is numerical evidence in $s_2$-coordinates.** |
| **Exp 9:** Standalone `hecke_row` CLI & certificate suite | `tools/hecke_row/` (`codex-track` `fe60dc7`) | **Audit PASS** ([audit](../synthesis/hecke_row_cli_gemini_audit.md)) | Directed AGM rounding (`fricke.py:51-62`) and CLI composite-prime guard (`hecke_row.py:77-80`) verified PASS: 20/20 Fricke curves + 4/4 mixed-rounding controls enclosed at 120 digits, 34/34 replays & `suite.py` PASS with zero modular-symbol or conclusion drift (only `omega_interval` refreshed in 17 Fricke certs). Ready to move to VERIFIED. |

---

## 3. Section-by-Section Architecture & Receipt Map

### Section 1 — Introduction & Main Theorems
- **Narrative:** Summarize the v1 (`16231`) $\to$ v2 (ranks 2–3, supersingular $\le 10^5$, Theorem C) $\to$ v3 (arbitrary rank, mod $p^3$, exact anomalous-$\kappa$ dichotomy, non-trivial $\Sha$ converse check, Lean 4 verification) arc.
- **Headline Theorems:**
  - **Theorem A (Arbitrary-Rank Depth Reduction mod $p^2$ & Rank-4 Certificate):** sharp freezing depth $3 + \lfloor \log_p r \rfloor$, depth-3 $\to$ depth-2 collapse for $1 \le r < p$, shifted formula for $r \ge p$, and $\Sha(234446\mathrm{a}1/\mathbb{Q})[157^\infty] = 0$.
  - **Theorem B (Higher-Precision Depth Reduction mod $p^3$):** sharp freezing depth $4 + \lfloor \log_p r \rfloor$, depth-4 $\to$ depth-2 collapse with nested/quadratic terms, and $c_2(709\mathrm{a}1, 7) \equiv 98 = 2 \cdot 7^2 \pmod{343}$.
  - **Theorem C (Anomalous $E_2$-Invariance & Exact $\kappa$-Criterion):** Theorem 4.1 from v2 upgraded with the First-Column Lemma and exact equivalence $v_p(\kappa) \ge 1 \iff v_p(R_\gamma) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$ for $p \ge 5$ (plus $p = 5, m = 10$ formula and numerical $p = 3$ evidence in $s_2$-coordinates).
  - **Theorem D (Supersingular Signed Certificates for `389a1` $\le 10^5$):** carried forward cleanly from v2 §5.
  - **Proposition E (Non-Trivial $\Sha[p^\infty]$ Converse Verification):** exact $v_p(c_2) = 2$ detection and mod-$p^3$/$p^4$ BSD match on engineered rank-2 $\#\Sha_{\mathrm{an}} = p^2$ targets.
  - **Formal Verification Statement:** exact scope of the two Lean 4 packages (`Audit.lean` axiom checks).

---

### Section 2 — Preliminaries, Normalization & Stein–Wuthrich Bound
- Condensed from v2 §2 (`paper/v2/sha_hecke_rows_v2.tex` lines 232–380): connected vs. full period $c_\infty$, Manin constant $p \nmid c_E$, ordinary and supersingular $p$-adic $L$-function normalizations, Kato divisibility + Stein–Wuthrich Thm. 6.1 / 7.3 (for good ordinary or multiplicative primes; no rank restriction).

---

### Section 3 — Arbitrary-Rank Depth Reduction Modulo $p^2$ & Rank-4 Certificate
- **Theory source:** [`experiments/arbitrary_rank_reduction/proof.md`](../experiments/arbitrary_rank_reduction/proof.md).
  - §3.1: Pointwise freezing at depth $3 + \lfloor \log_p r \rfloor$ and forward-difference sharpness proof.
  - §3.2: Division-free $(y^{\underline r}, (y^{\underline r})')$ recurrence, depth-3 $\to$ depth-2 parent collapse ($1 \le r < p$), $\pm b$ pairing, $b \mapsto b + kp^2$ lift invariance, and shifted-depth formula ($r \ge p$).
  - §3.3: Signed/unsigned Stirling conversion between $c_r$ and raw moments $M_j$, and lower-vanishing equivalence.
  - §3.4: Boundary tests & Wuthrich §9 $[1/27]^+$ discrepancy note ([`controls.txt`](../experiments/arbitrary_rank_reduction/controls.txt), [`boundary.json`](../experiments/arbitrary_rank_reduction/boundary.json)).
- **Rank-4 certificate (`234446a1` at $p = 157$):**
  - **Receipts:** [`cert_234446a1_157/certificate.json`](../experiments/arbitrary_rank_reduction/cert_234446a1_157/certificate.json), [`cert_234446a1_157/arithmetic.txt`](../experiments/arbitrary_rank_reduction/cert_234446a1_157/arithmetic.txt), [`cert_234446a1_157/hypotheses.md`](../experiments/arbitrary_rank_reduction/cert_234446a1_157/hypotheses.md), [`cert_234446a1_157/SHA256SUMS`](../experiments/arbitrary_rank_reduction/cert_234446a1_157/SHA256SUMS), [`audit.json`](../experiments/arbitrary_rank_reduction/audit.json), [`regulator.csv`](../experiments/arbitrary_rank_reduction/regulator.csv).
  - **Cross-audit:** [`synthesis/arbitrary_rank_reduction_claude_audit.md`](../synthesis/arbitrary_rank_reduction_claude_audit.md).
  - **Table 1 (Rank-4 small-prime audit + $p = 157$):** $p \in \{5, 7, 11, 13, 157\}$ ($c_4 \equiv 11, 21, 24, 11, 5338 = 34 \cdot 157 \pmod{p^2}$; $M_4 \equiv 3, 28, 63, 21, 9734 \pmod{p^2}$; 12,246 parent pairs).

---

### Section 4 — Modulo $p^3$ Hecke-Row Depth Reduction & Third-Digit Certificates
- **Theory source:** [`experiments/mod_p3_depth_reduction/proof.md`](../experiments/mod_p3_depth_reduction/proof.md).
  - §4.1: Sharp freezing depth $4 + \lfloor \log_p r \rfloor$ and scaled-derivative $p$-integrality $p^{km} F_r^{(k)}(y)/k! \in \mathbb{Z}_p$ for arbitrary $r \ge 1$.
  - §4.2: Depth-4 $\to$ depth-2 collapse (Equation (1)) with nested first-moment $Z_d$, quadratic moment $Y_d$, and $U = p/\log_p(1+p) \bmod p^2$ ($U \equiv 4 \bmod 9$ at $p = 3$); depth-4 $\to$ depth-3 one-step formula (Equation (2)); proof that evenness + additivity alone cannot recover the third digit.
  - §4.3: Cancellation analysis — centered digits ($T_1 = 0$), signed negative-lift carry $-k_0(a_p s_3 - s_2)$, old-square vanishing ($p \ge 5$ pointwise; $p = 3, r = 2$ globally when $s(0) = 0$), and non-cancellation of nested/quadratic terms in general.
  - §4.4: Continued-fraction Hecke-row extraction of $S_{1,d+1}(a) \bmod p$ (valid for arbitrary level $N$ given $\Gamma_0(N)\backslash\mathrm{SL}_2(\mathbb{Z})$ cosets; prime-level prototype [`integrator.gp`](../experiments/mod_p3_depth_reduction/integrator.gp)).
  - §4.5: Shifted higher-degree coefficients ($r = p, p+1$) and factorial precision loss in raw moments at $r \ge p$.
- **Receipts & cross-audits:**
  - [`experiments/mod_p3_depth_reduction/results.json`](../experiments/mod_p3_depth_reduction/results.json), [`parents.json`](../experiments/mod_p3_depth_reduction/parents.json), [`boundary.json`](../experiments/mod_p3_depth_reduction/boundary.json), [`timings_ms.json`](../experiments/mod_p3_depth_reduction/timings_ms.json).
  - [`synthesis/mod_p3_depth_reduction_claude_audit.md`](../synthesis/mod_p3_depth_reduction_claude_audit.md) (including Antigravity Addendum verifying `integrator.gp` signs/indexing and composite-level `446d1/5` CF rows).
  - **Table 2 (Mod $p^3$ benchmarks):** all 9 rank-2 pairs (`389a1` at $3,5,7,11$; `709a1` at $3,5,7$ featuring $c_2 = 98 = 2\cdot 7^2 \bmod 343$; `571b1/5`; `433a1/5`) + shifted $(c_p, c_{p+1})$ table + `709a1/7` six-term split $(336, 154, 49, 294, 294, 0)$.

---

### Section 5 — Anomalous $E_2$-Invariance, Exact $\kappa$-Criterion & Rank-2/Rank-3 Census
- **Theory sources:**
  - v2 §4 (`paper/v2/sha_hecke_rows_v2.tex` lines 720–890): Theorem C (affine $E_2$-shift, $v_p(R_\gamma) \ge -2\iota$, invariance of $p^{-2}$ digit).
  - [`experiments/anomalous_kappa_anomaly/proof.md`](../experiments/anomalous_kappa_anomaly/proof.md) & [`order10.md`](../experiments/anomalous_kappa_anomaly/order10.md): First-Column Lemma $\bar A e_1 = c \bar w$ (Miller-slope scalar $c$), exact identity $\kappa = d\chi + p^2 u^{\mathsf T}\operatorname{adj}(A)u$, equivalence $v_p(\kappa) \ge 1 \iff v_p(R_\gamma) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$, nonsplit $v_p(R_\gamma) = -1 \implies v_p(\kappa) = 1$, and order-ten formula $\min(2, v_5(\kappa)) = \min(2, v_5(25 R_\gamma) + v_5(c_6) - 1)$ (incorporating Claude's 2 non-blocking Weierstrass-prep & external-citation edits from [`synthesis/kappa_anomaly_audit.md`](../synthesis/kappa_anomaly_audit.md)).
- **Diagnostic Census & Boundary Phenomena:**
  - **Receipts:** [`experiments/anomalous_kappa_anomaly/sweep.csv`](../experiments/anomalous_kappa_anomaly/sweep.csv), [`holdout.csv`](../experiments/anomalous_kappa_anomaly/holdout.csv), [`split.csv`](../experiments/anomalous_kappa_anomaly/split.csv); [`experiments/anomalous_prime_census/census_table.csv`](../experiments/anomalous_prime_census/census_table.csv), [`census_results.json`](../experiments/anomalous_prime_census/census_results.json), [`census_summary.json`](../experiments/anomalous_prime_census/census_summary.json), [`exploratory_probes.json`](../experiments/anomalous_prime_census/exploratory_probes.json).
  - **Table 3 (Four-bucket mechanism census across ranks 2 & 3, $p \in \{3, 5, 7, 11, 13\}$):** 225 smallest-conductor primary pairs (150 rank-2, 75 rank-3) + 953 distinct probe pairs = **1,178/1,178** pass (0 exceptions).
  - **Subsection 5.4 ($v_p(\kappa) \ge 2$ drivers & $p = 3$ boundary):** exhaustive 4-mechanism breakdown (`pure_reg_vR_ge_0`, distinguishing true $d\chi$/error cancellation from individual-term divisibility and corank-2 error dominance on `15040bk1/3` $(8,3,3)$ and `19844d1/3` $(5,3,3)$, `pure_tor_deep_chi`, `both_mechanisms`, and étale $p$-isogeny $\iota = 0$, alongside Cremona generator-lift convention $\iota_{\mathrm{gen}}(B)$); refutation of sufficiency of the analytic marker $\#\Sha_{\mathrm{an}} = p^2$ on optimal `46462a1` ($p = 3$, $\#\Sha_{\mathrm{an}} = 9$, $v_3(\kappa) = 0$, without claiming algebraic $\Sha$ orders or statistical independence); and clear separation between the $p \ge 5$ formalized theorem (265 pairs, incl. 60 rank-3), the numerical $p = 3$ evidence in Katz $s_2$-coordinates (913 pairs, incl. 15 rank-3), and the 13 excluded $p \mid \mathrm{Tam}(E)$ primary candidates.

---

### Section 6 — Non-Trivial $\Sha[p^\infty]$ Detection in Rank 2 (Converse Check)
- **Source:** [`experiments/nontrivial_sha_rank2/README.md`](../experiments/nontrivial_sha_rank2/README.md) & [`synthesis/nontrivial_sha_rank2_claude_audit.md`](../synthesis/nontrivial_sha_rank2_claude_audit.md).
  - §6.1: Exhaustive Cremona $N < 500{,}000$ rank-2 scan ([`cremona_rank2_sha_gt1.json`](../experiments/nontrivial_sha_rank2/cremona_rank2_sha_gt1.json): 42 curves, all $\#\Sha_{\mathrm{an}} = 4$) and Tamagawa-drop twist construction for $\#\Sha_{\mathrm{an}} = p^2$ ($p = 3, 5$).
  - §6.2: Main 6-curve verification table (`10906l^(57)#2`, `8778x^(-143)#2`, `2590c^(44)#3` vs. controls `389a1`, same-family $v_5(R_\gamma)=1$ `10906l^(77)#2`, `563a1`): exact agreement across paired depth-2, raw-moment depth-2, direct depth-3, depth-4/5, and PARI $p$-adic BSD mod $p^2, p^3$ (and mod 81 at $p = 3$), highlighting nontrivial paired cancellation $10 + 15 \equiv 0 \pmod{25}$ on `8778x^(-143)#2`.
  - §6.3: Full-degree Iwasawa invariants (`(1, 8)` on `10906l^(57)#2`, `(0, 10)` on `8778x^(-143)#2`, `(2, 2)` on `2590c^(44)#3`) and supersingular $p = 3$ probe on optimal prime-conductor `53295337.a1` (`iso_size = 1`, $\#\Sha_{\mathrm{an}} = 9$, $\theta_2 = T^2(T^2 + 3T + 3)^2 = T^2\Phi_3(1+T)^2$, $\theta_3[2] = -2835 \equiv 0 \pmod{27}$, $\lambda^- = 4$ and $\lambda^+ = 4$ verified through layer $n = 4$ in Claude's audit). **Finite-depth / layer-$n$ caveat:** $\mu = 0, \lambda = 10$ on `8778x^(-143)#2` is exact once the first unit occurs at $k = 10 < p^{d-1}$, whereas $\mu = 1$ on `10906l^(57)#2` (checked to $k < 125$), $\mu = 2$ on `2590c^(44)#3` (checked to $k < 81$), and $\lambda^- = 4$ (and $\lambda^+ = 4$) on `53295337.a1` (layer-$n$ evidence through $n = 4$) are finite-depth / finite-layer evidence rather than full-tower proofs.
- **Receipts:** [`summary_nontrivial_sha.json`](../experiments/nontrivial_sha_rank2/summary_nontrivial_sha.json), [`receipt_10906l_D57_c2_p5.json`](../experiments/nontrivial_sha_rank2/receipt_10906l_D57_c2_p5.json), [`receipt_8778x_Dm143_c2_p5.json`](../experiments/nontrivial_sha_rank2/receipt_8778x_Dm143_c2_p5.json), [`receipt_2590c_D44_c3_p3.json`](../experiments/nontrivial_sha_rank2/receipt_2590c_D44_c3_p3.json), [`receipt_10906l_D77_c2_p5.json`](../experiments/nontrivial_sha_rank2/receipt_10906l_D77_c2_p5.json), [`probe_53295337_ss3.json`](../experiments/nontrivial_sha_rank2/probe_53295337_ss3.json), [`verified_data/nontrivial_sha_rank2_claude_audit/receipts/iwasawa_scan.json`](../verified_data/nontrivial_sha_rank2_claude_audit/receipts/iwasawa_scan.json).

---

### Section 7 — Supersingular Signed Certificates (`389a1`, $p \le 10^5$)
- Retained cleanly from v2 §5 (`paper/v2/sha_hecke_rows_v2.tex` lines 891–1145; receipts [`experiments/supersingular_389a1/gemini_results/summary_certificates.json`](../experiments/supersingular_389a1/gemini_results/summary_certificates.json) & [`verified_data/ss_theta1_reconciliation/table_ss49k.json`](../verified_data/ss_theta1_reconciliation/table_ss49k.json)).

---

### Section 8 — Machine-Checked Lean 4 Formalizations
- **Toolchain & axiom guarantee:** Lean `4.36.0` + Mathlib (`fc4f59e5`), zero errors, zero warnings (`-DwarningAsError=true Audit.lean`), zero `sorry`s, standard axioms `[propext, Classical.choice, Quot.sound]` only across all **94 exported audited theorems** (**66** in `AnomalousE2Invariance/Audit.lean` = 37 VERIFIED from Exp 4 + 29 VERIFIED from Exp 10; **28** VERIFIED in `ArbitraryRankReduction/Audit.lean`; plus Claude's pre-Exp-10 namespace-wide sweep of 205 declarations across Exp 4 & 5).
- **Package 1 — [`formal/lean4/anomalous_e2_invariance/`](../formal/lean4/anomalous_e2_invariance/README.md):**
  - [`MatrixDetLemma.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/MatrixDetLemma.lean): commutative-ring Matrix Determinant Lemma and affine shift identities.
  - [`PadicValuations.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/PadicValuations.lean): valuation bounds, cyclic index core ($p^\iota \mid m \implies \iota \in \{0, 1\}$).
  - [`Theorem41.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/Theorem41.lean): arbitrary-rank Theorem 4.1 (`anomalous_e2_invariance`), leading-part rank $\le 1$, mod-$p$ quadratic form criterion `anomalous_kappa_dvd_p_iff`.
  - [`KappaCriterion.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/KappaCriterion.lean): first-column adjugate expansion, exact $\mathbb{Z}_p$ identity $\kappa = d\chi + p^2(\det S)^2 u^{\mathsf T}\operatorname{adj}(A)u$, `anomalous_kappa_criterion`, `nonsplit_val_neg_one_imp_kappa_val_one`, `both_mechanisms_imp_kappa_val_ge_two`, `leading_part_zero_iff_split` (legacy `AnomalousKappaData` retained for backward compatibility and constructed from `FirstColumnInputs.toAnomalousKappaData`).
  - [`FirstColumnLemma.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/FirstColumnLemma.lean) (**Exp 10**, `45191a3`, VERIFIED): Miller power-series & char-$p$ log-derivative invariance (`charP_dlog_mul_pow_p`, `miller_product_coeff_one`, `isUnit_coeff_zero_one_of_miller_reduction`, `padicInt_unit_series_ratio_mod_p2`), concrete `LocalProPGroup p` with `HasLocalPTorsion G p` ($\exists T \in G,\; T \ne 0 \land p \cdot T = 0$), and machine-checked proofs of `FirstColumnInputs.first_column_lemma` and `FirstColumnInputs.split_iff_local_p_torsion`, used in the conditional `FirstColumnInputs.anomalous_kappa_criterion` and all 5 companion corollaries.
  - [`Examples.lean`](../formal/lean4/anomalous_e2_invariance/AnomalousE2Invariance/Examples.lean) & [`Audit.lean`](../formal/lean4/anomalous_e2_invariance/Audit.lean) (**66 audited theorems**: 37 VERIFIED from Exp 4 + 29 VERIFIED from Exp 10; includes concrete `LocalProPGroup 5` realizations `nonsplitProP5`/`splitProP5`, all four Theorem C branch witnesses `branch1Neither`–`branch4Both`, and `miller_reduction_example_p5`).
  - *Formal scope.* The torsion equivalence uses an abstract additive extension `LocalProPGroup p`. For $p \ge 5$, `FirstColumnInputs` supplies the `AnomalousE2Data`, anomalous index, distinguished point, symmetry, unit multiplier, group and log compatibility, two units, parameter and logarithm expansions, and polarization. Lean derives `hFirstCol` and `hSplit_iff`. The elliptic-curve realization, geometric Miller nonvanishing, division polynomials, PARI/GP computations and Iwasawa Main Conjecture inputs remain external.
- **Package 2 — [`formal/lean4/arbitrary_rank_reduction/`](../formal/lean4/arbitrary_rank_reduction/README.md):**
  - [`DepthReduction.lean`](../formal/lean4/arbitrary_rank_reduction/ArbitraryRankReduction/DepthReduction.lean): quadratic Taylor linearization, division-free $(y^{\underline r}, (y^{\underline r})')$ recurrence, depth-3 $\to$ depth-2 parent collapse mod $p^2$ ($1 \le r < p$), $\pm b$ pairing, lift invariance.
  - [`StirlingConversion.lean`](../formal/lean4/arbitrary_rank_reduction/ArbitraryRankReduction/StirlingConversion.lean): signed/unsigned Stirling expansions over any `CommRing`, exact two-way $c_r \leftrightarrow M_j$ conversion, lower-vanishing equivalence, rank-4 formula.
  - [`FreezingDepth.lean`](../formal/lean4/arbitrary_rank_reduction/ArbitraryRankReduction/FreezingDepth.lean): exact sharp freezing threshold `sharp_freezing_depth_iff` ($3 + \lfloor \log_p r \rfloor$).
  - [`Examples.lean`](../formal/lean4/arbitrary_rank_reduction/ArbitraryRankReduction/Examples.lean) & [`Audit.lean`](../formal/lean4/arbitrary_rank_reduction/Audit.lean) (28 audited theorems).
  - *Formal scope.* The torsion equivalence uses an abstract additive extension `LocalProPGroup p`. For $p \ge 5$, `FirstColumnInputs` supplies the `AnomalousE2Data`, anomalous index, distinguished point, symmetry, unit multiplier, group and log compatibility, two units, parameter and logarithm expansions, and polarization. Lean derives `hFirstCol` and `hSplit_iff`. The elliptic-curve realization, geometric Miller nonvanishing, division polynomials, PARI/GP computations and Iwasawa Main Conjecture inputs remain external.
- **Cross-audit & branch witnesses:** [`synthesis/lean4_exp4_exp5_claude_audit.md`](../synthesis/lean4_exp4_exp5_claude_audit.md), [`verified_data/lean4_exp4_exp5_claude_audit/ClaudeKappaWitnesses.lean`](../verified_data/lean4_exp4_exp5_claude_audit/ClaudeKappaWitnesses.lean), [`ClaudeParentWitness.lean`](../verified_data/lean4_exp4_exp5_claude_audit/ClaudeParentWitness.lean).

---

### Section 9 — Consolidated Tables, Reproducibility & External Dependencies
- Programmatic table extraction from JSON/CSV receipts (extending v2's `verified_data/manuscript_v2/extract.py` and `check_numbers.py`), paired with the standalone `tools/hecke_row/` certificate CLI (**Exp 9**, `codex-track` `fe60dc7`; Gemini cross-audit **PASS**: directed AGM rounding, 20/20 + 4/4 120-digit period enclosures, 34/34 replays with zero symbol/conclusion drift, 19/19 clean-room PARI/GP checks, and CLI composite-prime guard documented in [`synthesis/hecke_row_cli_gemini_audit.md`](../synthesis/hecke_row_cli_gemini_audit.md)).
- Explicit external-dependency & proof-boundary table separating:
  1. Separate elementary algebra (depth reductions mod $p^2$ and $p^3$, Stirling conversions and freezing depths) from the Lean implications for Theorem C and the exact anomalous-$\kappa$ criterion under the Section 8 hypotheses ($p \ge 5$). Keep Conrad Thm. 5.5, BCS Prop. 5.2 and Mazur–Tate $\sigma$/Katz $E_2$ integrality in the external arithmetic argument.
  2. Published Iwasawa-theoretic inputs for $\Sha[p^\infty] = 0$ certificates (Kato Thm. 12.5/17.4, Stein–Wuthrich Thm. 6.1/7.3/Prop. 7.2, Sprung 2012 Thm. 1.4/7.16, Iovita–Pollack 2006 Thm. 6.8, Kim 2013 Thm. 1.1, Mazur 1978 Cor. 4.1, Serre 1972);
  3. Numerical/diagnostic evidence clearly separated from unconditional proofs: `ellpadicregulator`, `lfun`, `#Sha_an`, Exp 6's finite-depth $(\mu,\lambda)$ and layer-$n$ $\lambda^\pm$ scans, and **Exp 8's $p = 3$ anomalous-prime census in $s_2$-coordinates** (913/913 pairs verified numerically, outside the $p \ge 5$ formalized proof pending a formal $p = 3$ $s_2$-integrality lemma).
- Target length: ~32–36 pp. in LaTeX (Tectonic build, zero warnings, full visual verification).
