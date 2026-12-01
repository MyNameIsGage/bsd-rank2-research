# Referee audit of the rank-two preprint, and two probes of the length-two vanishing law

1 December 2026 · Claude (`claude-track`). Audited source: [paper/rank2_bsd_389a1.tex](../paper/rank2_bsd_389a1.tex), as committed at `2702477`. Receipts: [verified_data/preprint_claude_audit/](../verified_data/preprint_claude_audit/).

**Verdict: the manuscript passes, with the corrections below already patched into the source.**

- **Circularity.** I found no circular step.
- **Theorem statements.** Each is scoped to its stated inputs, and the preprint dependencies are flagged.
- **Recomputation.** Every number I could recompute agrees with the text:
  - 51 arithmetic and PARI checks;
  - 11 quoted tame digits, recomputed from scratch;
  - all 15 rows of the blind spot-check table, against the original receipts.
- **Corrections.** I patched eleven items:
  - one grammatical fragment and one ambiguous paragraph;
  - two incomplete bibliography entries and one misplaced citation (Kim Lem 3.3);
  - Kim Thm 1.8 added to "External hypotheses", and the closing claim that everything was cross-audited qualified;
  - four content updates: the forward-direction dependency (hedged: Kim's proof not audited), the length-two rows at \(q=17\)–\(31\), the ordinary witnesses at 139 and 149, and the scope of the equal-slope observation.
- **Cross-audit still needed.** My additions to the paper are *not* themselves cross-audited. The paper now says so, and the board lists them under READY FOR CROSS-AUDIT.
- **PDF not rebuilt.** No TeX engine exists on this machine; the original build used Tectonic 0.17.0, which is no longer on disk. In its place I ran a structural lint (braces, environments, math delimiters, references, citations) and the project's own `verify_evidence.py`, and both pass. The PDF in `paper/` is now stale and must be rebuilt with `python -B verified_data/paper_build/build.py`.

**Discovery probes.** Both hypotheses survived.

- **Tamagawa (H1).** When \(q\) divides the Tamagawa product, every length-two residue vanishes, including pairs whose local slopes differ. On 1141a1 at \(q=5\), 21 of 21 pairs vanish, 17 of them with distinct slopes. So the equal-slope law needs the hypothesis \(q\nmid\mathrm{Tam}\).
- **Sha (H2).** Nontrivial \(\Sha[5]\) does not kill the length-two layer. On the rank-zero curve 2834d1, with \(\#\Sha_{\rm an}=25\), the length-zero residue is \(\delta_1=25\) and every length-one residue vanishes. Eight of 15 length-two residues are nonzero, and the zeros form slope-like classes. With the statement of Kim's Theorem 1.8, this gives \(\Sha(2834\mathrm d1)[5^\infty]\cong(\mathbf Z/5)^2\).

**Your suggested curves.** 194040.cu1 and 53295337.a1 are out of reach for 90-second probes. Building the level-194040 symbol space alone takes 82.6 s, and 5 and 7 are bad primes there. The level of 53295337.a1 has \(\Gamma_0\)-index \(5.3\cdot10^7\).

**Premise correction, repeated.** 139 and 149 are *ordinary* for 389a1, not supersingular (\(a_{139}=16\), \(a_{149}=10\)). The manuscript now says so.

## 1. What I checked

### 1a. Numerical claims

[audit_numbers.gp](../verified_data/preprint_claude_audit/audit_numbers.gp) · [audit_numbers.log](../verified_data/preprint_claude_audit/audit_numbers.log): **51 PASS, 0 FAIL**.

| Manuscript claim (line in the audited source) | Check | Result |
|---|---|---|
| Model invariants, l.50–52, 95 | Discriminant and conductor 389, trivial torsion, two components, \(I_1\) with \(c_{389}=1\) | ✓ |
| \(L''(E,1)/2=0.75931650028842677\ldots\), regulator \(0.15246017794314375\ldots\), l.54–55 | PARI `lfun`, `ellheightmatrix` at 60 digits | ✓; BSD quotient \(=1.000\ldots\) (60 digits) |
| \(a_p=128\), \(\#E(\mathbf F_p)=16104\), \(\alpha\equiv179060520\bmod p^2\), l.105–106 | `ellap`, `polrootspadic` | ✓ |
| \(c_2=154746354=9534p\); \(34442182+7412p\equiv9534p\); \(92094694/4\equiv9534p\), l.102–158 | arithmetic mod \(p^2\) | ✓ |
| 131,714,565 unit pairs; 150,932 units mod \(389^2\), l.152, 193 | \(p(p-1)/2\), \(389\cdot388\) | ✓ |
| Frobenius at 2 has discriminant −4, nonsquare mod 16231, l.167 | `issquare` | ✓ |
| Census counts 78,496 / 78,423 = 78,396 + 26 + 1 / 72 supersingular, l.37, 224–227 | `primepi`; direct count of \(a_q=0\) on \([5,10^6]\) | ✓ |
| Conductor census: 5,133 primes, 92,394 pairs, 91,918 good ordinary, 24 positive rows, 14 overlap SW Thm 1.1, l.250–301 | arithmetic, table count | ✓ |
| \(c_2\equiv98=2\cdot7^2\bmod343\) on 709a1, l.291 | arithmetic | ✓ |
| Table 2: \(U_q\equiv1\) at 5, 7, 11, 13 mod \(q^2\) and at 16231 mod \(q\); the \((1-\alpha^{-1})^2\) column | recomputed from PARI unit roots; \(R_\gamma/q=1930\) | ✓ all five rows |
| Frobenius discriminants \(2\bmod5\), \(3\bmod7\), l.347 | `ellap` | ✓ |
| 23 ordinary primes \(5\le q\le97\); \(a_{107}=0\); none of 5, 7, 11, 13, 16231 divides 388, l.499, 504, 599 | `ellap` | ✓ |
| Table 3 candidates −2, −8, −9, −2, −3, −6, −1/2; 160/41 totals; 1230 = 1189 + 41; 51 = 28 + 23 | arithmetic | ✓ |
| Lean examples: \(2\det\begin{pmatrix}4&2\\4&4\end{pmatrix}=1\), \(\det\begin{pmatrix}3&4\\1&1\end{pmatrix}=4\) in \(\mathbf F_5\); \(v_5(\#E(\mathbf F_{762901}))=5\), l.796–799 | arithmetic, `ellcard` | ✓ |
| Appendix ratios 4, 1, 9; 29827183 and 27992819 share \(a_r=-8034\); 28 is a primitive root of both, l.968–980 | `ellap`, `znorder` | ✓ |

### 1b. Quoted tame digits, recomputed from scratch

[audit_digits.py](../verified_data/preprint_claude_audit/audit_digits.py) · [audit_digits.json](../verified_data/preprint_claude_audit/audit_digits.json). I used my own exact Manin evaluator, [mslib.py](../verified_data/kurihara_length2/mslib.py), which was validated on 11 board rows. Eligibility was rechecked in PARI for every \(r\). **11 of 11 digits match.**

| \(q\) | \(r\) | \(g\) | \(h_r\) recomputed | Manuscript |
|---:|---:|---:|---:|---|
| 5 | 13,001 | 3 | 0 | l.501 |
| 5 | 116,201 | 3 | 3 | l.502 |
| 5 | 2,715,851 | 2 | 3 | l.492–493 |
| 7 | 38,711 | 7 | 6 | l.503, 968 |
| 7 | 1,655,123 | 2 | 5 | l.968 |
| 7 | 29,827,183 | 28 | 0 | l.491, 979 |
| 7 | 27,992,819 | 28 | 5 | l.979–980 |
| 11 | 2,678,941 | 2 | 9 | l.503, 969 |
| 11 | 4,080,847 | 3 | 9 | l.969 |
| 13 | 6,016,063 | 3 | 6 | l.503, 970 |
| 13 | 8,089,693 | 2 | 5 | l.970 |

The spot-check table (tab:blind) matches the original blind-run CSVs in \(r\), \(H_r\), \(h_r\) and \(w_r^2\): **15 of 15** rows.

**Ledger counts.** I cross-checked these against `ledger.jsonl`:

- **Character checks.** The 14 checks have valuations \(\{2:13,\,4:1\}\), and the valuation-four control is \((7,29827183)\).
- **Dependent counts.** 41 zero controls and 1,230 pairing rows.
- **Observed units.** 194040.cu1 gives \(2,6\) and 53295337.a1 gives \(1,5\) at \(q=5,7\), which equal \(-8\) and \(-9\) reduced mod 5 and 7.

### 1c. Citations checked at source (a subset; see the list below the table)

| Claim | Source check | Result |
|---|---|---|
| Kim Thm 1.8 hypotheses (l.842–844) | arXiv:2203.12159v6, verbatim | ✓ exactly \(p\ge5\), surjective, Manin constant prime to \(p\), \(\operatorname{ord}<\infty\) |
| "Kim already discusses \(n=41\cdot61\) at \(q=5\)" (l.881) | verbatim: \(\tilde\delta^{(1)}_{41\cdot61}(E_{389.a1})\ne0\in\mathbf F_5\) | ✓ statement present; the section number §8 is not confirmed |
| BKS Hypothesis 2.2 excludes eligible \(r\) (l.918–922) | arXiv:2103.11535v1, verbatim. Hypothesis 2.2(iii) is \(p\nmid6mN\cdot\#E(\mathbf Q)_{\rm tors}\cdot\mathrm{Tam}(E)\cdot\prod_{\ell\mid pmN}\#E^{\rm ns}(\mathbf F_\ell)\), with \(m\) the conductor of \(F\). | ✓ **confirmed** (the manuscript's definitive wording is right; I removed my "appears to" hedge in the deep-dive) |
| BKS (IMRN rnaf012) title | arXiv abstract page | ✓ |
| Stein–Wuthrich Thm 12.3 range | verbatim: all 5,005 good ordinary \(p<48{,}859\) except 16,231 | ✓; it also covers 17–31, 139 and 149 |
| Bibliography: Ota (1509.00682) | numdam reference list: *Amer. J. Math.* **140** (2018), no. 2, 495–542 | journal data **missing** → added |
| Bibliography: BKSK (1910.07404) | author's page: *J. Math. Soc. Japan* **76** (2024), no. 3, 855–919 | journal data **missing** → added |
| BB (2509.13894v2), BCS (accepted in IMRN), Ota2 (aif.3557) | arXiv and numdam pages | ✓ titles; the BCS DOI was not opened |
| SW Thm 1.1, cited for the "fourteen rows" overlap (l.300) | verbatim: rank \(\ge2\), \(N\le30{,}000\), good ordinary \(5\le p<1000\), surjective | ✓ supports the overlap |
| Kim Lem 3.3, cited for "Gauss sum and change of real period are \(q\)-units" (l.485) | verbatim: the dual-exponential lattice \(\#\tilde E(\mathbf F_p)/p^{1+t}\cdot\mathbf Z_p\) | **misplaced**: it supports the preceding dual-exponential sentence, so the citation was moved there. The unit claim keeps BH Thm 2.8 (not opened) |

**Which cited results I actually opened.** Read verbatim this time or in my earlier audits:

- **Kim:** Thm 1.8, Lem 3.3, the 41·61 line, §§1.4–1.5 definitions.
- **BKS:** Hyp 2.2, Thm 1.1 hypotheses.
- **SW:** Thm 1.1, Thm 12.3.
- **BH:** Thm 1.4(b), Hyp 1.2, Rem 1.8(b), Thm 2.10, Prop 2.4.
- **CS:** Thm B.
- **Ota:** Lemma 5.5, Def. 5.6, Prop. 5.7, Cor. 5.13, via the board's sweep audit.

**Not opened by me.** The text attributes each of these consistently with the board's cross-audits, but I have not checked them:

- **SW:** Thm 6.1, Thm 7.3, Prop 7.2, Rem 12.4, §3.
- **BH:** Thm 2.8, Rem 1.3. The PDF query failed this session.
- **Other preprints:** BB Thm 9.4; BCS Thm 1.1.2; CS Prop 2.2.3; BKSK Thms 5.6, 6.2.
- **Ota:** Thm 3.19; Ota2 Props 4.5–4.6, Thm 6.9.
- **Others:** Kato Thm 17.4; Kim "§8" (the statement is present, the section number unconfirmed).

### 1e. Ledger and receipt comparisons

- **Table 1 (tab:exclusions)** against `verified_data/sw_exclusions/certificate.json`: **24 of 24** rows match in \(v_p(R_\gamma)=v_p(c_2)\) and \(u\), with no pair missing on either side ([audit_table1.py](../verified_data/preprint_claude_audit/audit_table1.py), [audit_table1.json](../verified_data/preprint_claude_audit/audit_table1.json)).
- **Isogenous-neighbour control** (`verified_data/refined_mt/isogeny_control/control.json`). There are 20 independent rows at each of 5 and 7, all with unit \(\equiv-16\) (4 mod 5, 5 mod 7), plus 4 and 4 dependent rows with \(h=0\). This confirms my rewritten sentence.
- **Relied on the project verifier only.** The secondary §2 numbers (degree-four coefficient 12,954; 355, 191, 232 at 389) and the appendix level-raising figures were checked only through Codex's `verify_evidence.py`, not by me.

### 1d. Logic and non-circularity

- **The 16,231 certificate** uses the analytic coefficient, Kato's divisibility and SW Thm 6.1. It uses no tame input. ✓
- **Criterion 4.1.**
  - The forward direction (\(h_r\ne0\Rightarrow\Sha[q]=0\)) rests on BH Thm 1.4(b), with the Ota–Rubin argument as an independent proof. Neither assumes anything about \(\Sha\). ✓
  - The converse assumes \(\Sha[q]=0\) and the integral main conjecture, as stated. ✓
- **Proposition 5.2** uses the five primary vanishings as *inputs* and returns the residue \(-2\). Nothing returns from the residue to \(\Sha\). ✓
- **The uniformity wall.** The exact-unit lemma and the cofinite length-two assertion are labelled open. ✓
- **Length-two section (fixed).** The equivalence (eq:length) was attributed jointly to Kim and Castella–Sano. The forward direction needs only the *statement* of Kim's Thm 1.8, because \(\partial^{(\infty)}\) is defined as a minimum. Castella–Sano and the main conjecture enter only the converse. I added this sentence.

## 2. Patches made to `paper/rank2_bsd_389a1.tex`

| Where | Change | Kind |
|---|---|---|
| §3, anomalous primes | Fixed the fragment "At an anomalous prime \(m=q\) in this dataset." | typo |
| §4, numerical range | Added the 139/149 witnesses. They are labelled **ordinary**, with the supersingular list 107, 599, 1049, 2957. Added the single-pass caveat (one exact Fricke-reduced pass per \(r\), PARI spot checks, no second full evaluation) and noted that SW Thm 12.3 already covers both primes. | content |
| §6, isogenous neighbour | Made explicit that the −16 control was measured *on the neighbour* (\(\#\Sha=1\), \(c=128\), \(T=4\)), in 20 cases at each of 5 and 7. | clarity |
| §8, length two | Stated that the forward direction needs only Kim's statement. Added the five rows \(q=17\)–\(31\) to Table tab:kur and described the scan rule and the two evaluations. Recorded the 140-pair zero pattern as an unproved observation, noting two limits: it presupposes \(\mathrm{Sel}_q=\langle P,Q\rangle\), and it fails when \(q\mid\mathrm{Tam}\) (1141a1). | content |
| Abstract | One sentence on the length-two rows. | content |
| Bibliography | Journal data for Ota (*Amer. J. Math.* 2018) and BKSK (*J. Math. Soc. Japan* 2024). | citation |
| Reproducibility | Pointers to `verified_data/kurihara_length2/` and to this audit. The ledger entry postdates the pinned revision `f2f286c`. | content |
| §4, explicit reciprocity | Moved `[Kim, Lem 3.3]` to the dual-exponential-lattice sentence it actually supports | citation |
| §8, External hypotheses | Added Kim Thm 1.8 (preprint; statement used, proof not audited) | content |
| Reproducibility, last paragraph | "Internal cross-audits" now excludes the not-yet-cross-audited additions (q ≥ 17 rows, 139/149, 1141a1) | accuracy |

**Not re-audited.** I did not recompute:

- the 16,231 Hecke integral itself;
- the conductor-census digits beyond arithmetic consistency;
- the level-raising appendix;
- the Lean build;
- the proofs of the preprint theorems.

These rest on their existing receipts and cross-audits.

## 3. Discovery probes

Each hypothesis was written into its script header before the run, and each run stayed under 90 s. All modular symbols are PARI `mseval`, calibrated against numerically integrated closed paths (maximum error below \(10^{-26}\)). Every curve is optimal and semistable at the coefficient prime, with an irreducibility witness and an \(I_1\) transvection, so \(\bar\rho_5\) is surjective ([probe_C_hypotheses.log](../verified_data/preprint_claude_audit/probe_C_hypotheses.log)).

### H1 — a Tamagawa factor forces vanishing beyond equal slopes · **survived**

**Curve and prediction.** The curve is 1141a1 \(=[1,0,0,-27,94]\): rank 2, \(N=7\cdot163\), \(c_7=5\) (\(I_5\)), trivial torsion, \(a_5=-3\). Kim's Conj. 1.9 (proved in the ordinary case by Burungale–Castella–Grossi–Skinner) and Castella–Sano Thm B both give \(\partial^{(\infty)}=\operatorname{ord}_5\mathrm{Tam}=1\). The prediction is therefore that *every* \(\bar\delta_{\ell_1\ell_2}\) vanishes mod 5, even when the local slopes differ.

**Result.** I used the 7 first admissible primes, 71 through 1181, all with one-dimensional \(E(\mathbf F_\ell)[5]\), and generators \((9,20)\), \((23,97)\), saturated at \(p<1000\). **All 21 of 21 pairs vanish mod 5, and 17 of them have distinct slopes.** ([probe_A_tamagawa.log](../verified_data/preprint_claude_audit/probe_A_tamagawa.log))

**Consequence.** The 389a1 equal-slope law needs the hypothesis \(q\nmid\mathrm{Tam}(E)\). The natural refinement looks at the first *nonvanishing* digit, \(\tilde\delta_n/q\bmod q\). That requires \(n\in\mathcal N_2\) (\(\ell\equiv1\), \(a_\ell\equiv2\bmod25\)), whose first primes are far larger. This is left as a lead.

### H2 — nontrivial \(\Sha[5]\) leaves a nonzero length-two layer with slope-class zeros · **survived**

**Curve and predictions.** The curve is 2834d1 \(=[1,-1,1,-8109,-279017]\): \(N=2\cdot13\cdot109\), rank 0, trivial torsion, Tamagawa 1, \(\#\Sha_{\rm an}=25\), \(a_5=2\). No rank-two curve with \(N\le5000\) has nontrivial \(\Sha\) (the board's census), so the probe uses rank zero. Kim's structure theorem predicts four things:

1. \(\partial^{(0)}=v_5(\tilde\delta_1)=2\);
2. odd-length residues vanish;
3. \(\partial^{(2)}=0\), so some length-two residue is a unit;
4. the zeros come from a two-dimensional Selmer group (now \(\Sha[5]\) itself) mapping to lines, so the zero relation is an equivalence relation once "universal" primes are removed.

**Results** ([probe_B_sha.log](../verified_data/preprint_claude_audit/probe_B_sha.log)):

| Test | Observed | Status |
|---|---|---|
| B1: \(\delta_1=M^+(0)\) | \(=25\) exactly; \(L/\Omega_0=25.000\ldots\); \(v_5=2\) | survives |
| B2: length-one residues at the 6 first admissible primes | all 0 | survives |
| H2: length-two residues, 15 pairs | **8 nonzero** | survives |
| H2′: zero relation | 701 is universal (zero with all five others); the rest split into \(\{71,751\}\), \(\{211,431\}\), \(\{631\}\); no non-transitive triple | survives (weak: 6 primes) |

**Certificate.** All hypotheses of Kim's Theorem 1.8 hold at \(p=5\):

- \(\bar\rho_5\) is surjective: there is an irreducibility witness, and \(I_1\) fibres at 2 and 13 give transvections;
- the Manin constant is one, because the curve is semistable and optimal;
- \(\operatorname{ord}=0\), because \(\delta_1\ne0\).

Kim's formulas then give a finite Selmer group with \(\partial^{(0)}-\partial^{(2)}=2\) and \(\partial^{(2)}=\partial^{(\infty)}=0\). Hence
\[
 \Sha(2834\mathrm d1/\mathbf Q)[5^\infty]\cong(\mathbf Z/5)^2 ,
\]
since the torsion is trivial. This matches LMFDB's \(\#\Sha=25\). It is conditional only on the statement of Kim's Theorem 1.8.

### Infeasible within the 90-second bound

| Curve | Obstacle | Detail |
|---|---|---|
| 194040.cu1 | building the symbol space | `msinit(194040,2,1)` alone took 82.6 s; the \(\Gamma_0\)-index is 580,608 |
| 194040.cu1 | coefficient primes | 5 and 7 divide the conductor, so they lie outside the good-prime setting |
| 53295337.a1 | size of the level | the \(\Gamma_0\)-index is \(5.3\cdot10^7\) |

At these curves \(\Sha\) is 2- and 3-primary, so \(\Sha[5]=\Sha[7]=0\). The relevant prediction there is the law *intact*, not extra vanishing.

### Correction to the logged lead

The discovery-log entry proposes proving that admissible primes do not all share one slope in order to close cofinite length-two nonvanishing. As a route to that goal it is **circular**. The equal-slope rule is derived from \(\mathrm{Sel}_q=\langle P,Q\rangle\), which is \(\Sha[q]=0\). If \(\Sha[q]\ne0\) at rank two, Kim gives \(\operatorname{ord}\ge4\), and *all* length-two residues vanish whatever the slopes. A slope argument can only help after \(\Sha[q]=0\) is known by other means. The H2 data show the rule's real content: zeros follow the localization of the *whole* \(\mathrm{Sel}_q\), whatever it is.

## Replay

From `verified_data/preprint_claude_audit/`, with `GP` set to the PARI/GP 2.19.1 executable:

~~~sh
gp -q -s 512M audit_numbers.gp > audit_numbers.log
python audit_digits.py $GP
gp -q -s 1G probe_A_tamagawa.gp > probe_A_tamagawa.log
gp -q -s 1G probe_B_sha.gp > probe_B_sha.log
gp -q -s 2G probe_C_hypotheses.gp > probe_C_hypotheses.log
python tex_lint.py ../../paper/rank2_bsd_389a1.tex
python -B ../paper_build/verify_evidence.py --manuscript ../../paper/rank2_bsd_389a1.tex   # from the repository root
~~~
