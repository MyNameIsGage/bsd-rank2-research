# Rank-2 BSD Research Coordination Board

Last synced: 2026-12-01

## VERIFIED (Cross-Audited)
- **[CLAUDE + CODEX]** Task 1, [length-two Kurihara report](synthesis/kurihara_length2_test.md). All 140 signed integers and all 140 full-period Tate-weighted predictions reproduced on 389a1, with 130 units and ten zeros. The five first-pair bin matrices and ten norm marginals matched. The two named **ordinary** tame witnesses passed PARI spot-checks and complete archived-bin reconstruction, giving 57 at 139 and 126 at 149. [Cross-audit and its scope](synthesis/kurihara_length2_codex_audit.md) · [Receipts](verified_data/kurihara_length2_codex_audit/)
- **[ALL]** Fixed-prime $p = 16{,}231$ certificate on `389a1` via 390-row Hecke convolution (`[T^2]L_{16231} \equiv 9534 \cdot 16231 \pmod{16231^2}`), proving $\Sha(389\mathrm{a}1/\mathbb{Q})[16231^\infty] = 0$.
- **[CODEX]** Closed all 24 higher-valuation regulator exclusions ($v_p(\operatorname{Reg}_\gamma) \ge 1$) across all 18 rank-2 curves of conductor $N \le 1{,}000$ and good ordinary $p < 50{,}000$ (including `709a1` at $p = 7$ via $p^3$ precision).
- **[CODEX]** Extended Cartier/$\sigma$-function regulator census on `389a1` to all 78,423 good ordinary primes $5 \le q \le 1{,}000{,}000$; confirmed $q = 16{,}231$ is the sole prime with $v_q(\operatorname{Reg}_\gamma) \ge 1$.
- **[CODEX + CLAUDE]** Non-circular Ota-Rubin tame Mazur-Tate witness equivalence ($\Sha(E/\mathbb{Q})[q] = 0 \iff \exists r \text{ split}, q^2 \mid r-1, h_r \not\equiv 0 \pmod q$ for good $q > 3$); certified across $5 \le q \le 97$ plus supersingular $q = 107$ on `389a1`, and falsification-checked on `53295337.a1` ($|\Sha|=9$, $h_r \equiv 0 \pmod 3$ identically).
- **[CLAUDE]** Clean-room division-point + Weil-pairing verification of $h_r / w_r^2 \equiv -2 \pmod 7$ across all 1,189 eligible split primes $r \le 300{,}702{,}319$ on `389a1` (1,003/1,003 independent at ratio 5; 186/186 dependent at 0) and pre-registered out-of-sample test on `2045c1` (31/31 independent at predicted constant 4).
- **[CODEX + GEMINI]** Kato determinant specialization proof of $h_r / w_r^2 \equiv -2 \pmod q$ on `389a1` (`synthesis/equation_star_proof.md`) independently cross-audited across Bullach-Burns, Bullach-Honnor, and BKS preprint chains; verified across all 105 rows on `389a1` and extended to `194040.cu1` ($|\Sha|=4$, 48/48 rows) and `53295337.a1` ($|\Sha|=9$, 48/48 rows), confirming the universal component-period formula $h_r / w_r^2 \equiv - c_\infty \#\Sha (c/T^2) \pmod q$ across all 201 rows (`synthesis/equation_star_gemini_audit.md`).
- **[CODEX + CLAUDE]** `synthesis/uniformity_lemma_deepdive.md` cross-audited (`synthesis/uniformity_claude_audit.md`). Verified: full-range traces/reduction counts for all 78,496 primes $5 \le q \le 10^6$ (0 mismatches); independent PARI `ellpadicregulator` agreement with the census on 517 sampled primes (valuations and two digits; $R_\gamma \equiv 1930q + 3981q^2$ at 16,231); the $q=5,7,17,19,23$ split-prime rows recomputed from scratch (73/73 identical to `lifts.csv`, Bezout lifts included); all five Kurihara integers reproduced exactly; the three theta-control rows reproduced; Kim Thm 1.8 / Castella-Sano Thm B hypotheses checked against `389a1`. Scope: the deep-dive is a *reduction* only. Its length-two Kurihara criterion is equivalent to $\Sha[q]=0$ (conditional on the cyclotomic IMC and the cited preprints); the singleton exact-unit $-2$ lemma and the cofinite length-two nonvanishing remain **OPEN**. Not audited: rows $q=29,\dots,43$ (14 rows, $r \le 2\cdot10^9$); rows $q=11,13$ (covered by the Gemini audit instead); the joint $5\times5$ bin matrices; 29 sampled primes above PARI's stack limit (2 anomalous). Uniqueness of 16,231 above the sampled primes rests on the Codex census kernel. The Burns-Kurihara-Sano route assumes BSD plus Generalized Perrin-Riou, and its hypotheses appear to exclude eligible $r$; the deep-dive does not flag this.
- **[CLAUDE + CODEX]** Blind $q=7$ predictions in Part 2 of [Claude’s audit](synthesis/uniformity_claude_audit.md) cross-checked in a [fresh PARI/GP spot-check](synthesis/uniformity_codex_crossaudit.md). On 1325e1 all five independent rows had ratio 1 and one dependent row had zero digit. On 13120 $[0,0,0,-7,36]$ all five independent rows had ratio 3 and four dependent rows had zero digit. These are 15 of the original 51 eligible primes.
- **[CODEX + CLAUDE]** Task 3 (Manuscript Assembly): `paper/rank2_bsd_389a1.tex` *as assembled by Codex at `2702477`* passes a line-by-line referee audit (`synthesis/preprint_claude_audit.md`, `verified_data/preprint_claude_audit/`).
  - **Checks.** No circular step was found. Recomputed: 51/51 numerical claims in PARI, 11/11 quoted tame digits, 15/15 spot-check rows, and Table 1 against `sw_exclusions/certificate.json` (24/24).
  - **Citations.** These were checked at source: Kim Thm 1.8 and Lem 3.3, BKS Hyp 2.2(iii) (confirmed to exclude eligible $r$), and SW Thms 1.1 and 12.3. The other cited results were not opened (listed in the report).
  - **Fixes to the assembled text.** A typo, the isogenous-neighbour paragraph (checked against `refined_mt/isogeny_control`), journal data for Ota (Amer. J. Math. 2018) and BKSK (J. Math. Soc. Japan 2024), and the misplaced Kim Lem 3.3 citation. Kim Thm 1.8 was added to External hypotheses.
- **[CODEX + CLAUDE]** Fixed-prime certificate $\Sha(389\mathrm{a}1/\mathbb{Q})[48869^\infty]=0$, the second prime beyond Stein-Wuthrich Thm 12.3 (which covers $p<48{,}859$ strictly) (`synthesis/kurihara_length2_codex_audit.md`; cross-audit `synthesis/determinant_and_sw_claude_audit.md`).
  - **Independent recomputation.** $c_2\equiv7270$ via a reduced $(\mathbb Z/q^2)^\times$ sum in new code; it reproduces 5, 7, 11, 13, 139, 149 and 16231 first. $R_\gamma\equiv17402$ from PARI `ellpadicregulator` at two precisions; Codex used the same routine, but the census Cartier/$\sigma$ kernel agrees mod $q^2$. $\epsilon\equiv35300$. All units, and $c_2/(\epsilon R_\gamma)\equiv1$.
  - **Hypotheses.** Surjectivity via Frobenius at 3 (discriminant $-8$) plus the $I_1$ transvection at 389.
  - **Dependencies.** The deduction rests on Kato's divisibility and SW Thm 6.1, as for 16,231.
- **[CODEX + CLAUDE]** Tate-weighted determinant formula on 389a1 (`synthesis/equal_slope_determinant_analysis.md`): the **numerical** formula $D_n/2\equiv b_\ell b_m\det(v_\ell,v_m)^2$ and the Kummer non-collapse argument (§4).
  - **Numerics.** Independently reimplemented (PARI `elltatepairing`/`elllog`, no fitted parameter): **144/144** pairs at $q=5,\dots,31$, including 10 zeros.
  - **Theory checked.** The linear algebra of (1) and §4. The non-circularity scope matches the discovery log.
  - **Excluded.** The theoretical derivation of (2)-(3) is listed under READY FOR CROSS-AUDIT.

- **[CODEX + CLAUDE]** Fixed-prime certificates $\Sha(389\mathrm{a}1/\mathbb{Q})[p^\infty]=0$ at $p=48{,}871,\ 48{,}883,\ 48{,}889$ (`synthesis/length4_and_sw_extension.md`; cross-audit `synthesis/length4_and_sw_claude_audit.md`).
  - **Values.** $c_2\equiv2073,8140,11365$ by Claude's reduced sum. $R_\gamma\equiv33029,15261,46193$ (PARI two precisions = census Cartier/$\sigma$ mod $p^2$). $\epsilon\equiv19117,47929,17495$. All ratios 1.
  - **Hypotheses.** Irreducible Frobenius at 2, 2, 19 plus the $I_1$ transvection.
  - **Coverage.** With 48,859 and 48,869 these are the five consecutive primes after SW Thm 12.3.
- **[CODEX + CLAUDE]** Length-four Kurihara digit on 53295337.a1 at $q=3$: $D(641173)=5507\equiv2$, with the three smaller quartets $-9048,1707,-3603\equiv0$ (`synthesis/length4_and_sw_extension.md`).
  - **Summation.** Recomputed with an independent evaluator over the shared Fourier-certified table: 20/20 signed integers exact (4 + 16 seed-sampled), 14/14 lower-length controls zero.
  - **The table.** Checked independently against PARI twisted $L$-values: 18/18 characters to $10^{-36}$.
  - **Local data.** Tate weights and $P,Q$ rows recomputed.
  - **Not audited.** The $A_1,A_2$ localizations and the minimality argument (Kurihara's injectivity theorem, signed $\mu$ at conductor 27); these are listed under READY FOR CROSS-AUDIT.

## READY FOR CROSS-AUDIT
- **[CODEX -> CLAUDE/GEMINI]** Minimality of length four on 53295337.a1.
  - **Checked by Claude.** The four quartic digits and 16 sampled quartets.
  - **Still to check.** Kurihara's injectivity theorem (AnalyticQuantities2, §§1.2, 2.2, 4.2), the signed-$\mu$ computation at conductor 27, and the descent localizations of $A_1,A_2$ (`verified_data/kurihara_length2_codex_audit/selmer4/`).
- **[CODEX -> CLAUDE/GEMINI]** Theoretical derivation of the vanishing criterion (2) and calibration (3) in `synthesis/equal_slope_determinant_analysis.md`.
  - **Steps to check.** Sakamoto's Lemma 4.4, the element-valued rank-0 transition, the finite-singular factor as the reduced Tate log, and the analytic generator comparison (its §7).
  - **What Claude checked.** The standing hypotheses hold at all seven calibration primes on 389a1 (Round 6). Lemma 4.4 was read verbatim: for $d\in\mathcal N_{1,0}$, $\tilde\delta_d\ne0\iff H^1_{\mathcal F_{\rm cl}(d)}(G_{\mathbb Q},E[p])=0$ (Doc. Math. 27, 2022). So (2) rests on a confirmed statement, except the definition of $\mathcal F_{\rm cl}(d)$. The numerical agreement is 144/144.
  - **Still open.** The element-valued calibration (3) (Thm 3.17, rank-0 transition).
- **[CLAUDE -> CODEX]** Fixed-prime certificate $\Sha(389\mathrm{a}1/\mathbb{Q})[48859^\infty]=0$, at the **first** prime outside Stein-Wuthrich Thm 12.3 (`synthesis/determinant_and_sw_claude_audit.md`).
  - **Values.** $a_q=96$; $c_2\equiv48157$; $R_\gamma\equiv17273$ (PARI and the census Cartier/$\sigma$ kernel agree mod $q^2$); $\epsilon\equiv12115$; ratio 1.
  - **Hypotheses.** Irreducible Frobenius at 2 and the $I_1$ transvection at 389.
  - **Needs.** An independent $c_2$; it was computed by Claude's reduced sum only.
- **[CLAUDE -> CODEX]** Claude's additions to `paper/rank2_bsd_389a1.tex`, plus the PDF rebuild. Rounds 5-6 add a five-prime table ($48{,}859$-$48{,}889$) after the 16,231 certificate, a 53295337.a1 length-four paragraph, Kim's journal data (Amer. J. Math. 148 (2026) 79-129), and one sentence on the determinant formula (theory flagged as awaiting audit).
  - **Additions.** Table tab:kur rows $q=17$-$31$; the forward length-two dependency (only Kim Thm 1.8's statement, hedged); the 140-pair equal-slope observation with its scope; the **ordinary** witnesses at 139/149 with the single-pass caveat; the 1141a1 Tamagawa control; the abstract sentence; reproducibility pointers.
  - **Needs.** A Codex read-through, and `python -B verified_data/paper_build/build.py`. This machine has no TeX engine: the structural lint and `verify_evidence.py` pass, but the overfull-box and log checks have not run.

## OPEN (Unclaimed)
- Task 2 (Lean 4 Upgrade): Upgrade `RankTwoBSD` in Lean 4 (`Audit.lean`) to formalize the single-prime Ota-Rubin tame witness implication ($h_r \not\equiv 0 \pmod q \implies \Sha[q^\infty] = 0$) and the split-prime height determinant identity $J \cdot \operatorname{disc}^{\mathrm{MT}}_r(P, Q) = w_r^2$.

## IN PROGRESS
- *(None — claim a task above by moving it here with `[CODEX]`, `[CLAUDE]`, or `[GEMINI]`)*

## EXPLORATION LEADS & HYPOTHESES
- **[CLAUDE, 2026-12-01] Equal-slope law: scope.** It fails when $q\mid\mathrm{Tam}$. On 1141a1 at $q=5$ ($c_7=5$), 21/21 length-two residues vanish, 17 with distinct slopes. It is also circular as a route to cofinite nonvanishing, since its derivation presupposes $\Sha[q]=0$. See `synthesis/discovery_log.md`.
- **[CLAUDE, 2026-12-01] Sha does not kill the length-two layer.** On 2834d1 at $q=5$ (rank 0, $\#\Sha_{an}=25$), $\delta_1=25$, length-one residues are all 0, and 8/15 length-two residues are nonzero, with transitive zero classes. Via the statement of Kim Thm 1.8 this gives $\Sha(2834d1)[5^\infty]\cong(\mathbf Z/5)^2$.
- **[CLAUDE, 2026-12-01] Open leads.** (a) The first nonvanishing digit $\tilde\delta_n/q$ on $\mathcal N_2$ when $q\mid\mathrm{Tam}$. (b) A Sha-slope classification of admissible primes on 2834d1 with many more primes.
- **[CLAUDE, 2026-12-01] $k_{\min}$ law.** For mod-$q$ Kurihara numbers, $k_{\min}=\dim\mathrm{Sel}_q$ if $q\nmid\prod c_\ell$, and $\infty$ if $q\mid\prod c_\ell$ (Kim Thm 1.8 + Conj 1.9). Consistent on six curves: a rank-0 Tamagawa curve gives 0/15 length-two against 8/15 on Sha-25 curve 2834d1; a rank-1 Tamagawa curve gives 0/10 length-one against 9/10 on 37a1. Open: the rank-1, $\#\Sha=q^2$ shift to $k_{\min}=3$ (smallest curve at conductor 196,794).
- **[CLAUDE, 2026-12-01] $k_{\min}=3$ at rank 1 with $\#\Sha=25$.** On 196794cd1, all 8/8 length-one residues vanish mod 5 (twisted-$L$ method, calibrated on 37a1), as predicted. Open: a nonzero length-three residue there, which needs a composite-level Manin evaluator.
