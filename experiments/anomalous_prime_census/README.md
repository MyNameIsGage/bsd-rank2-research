# Season 2 Experiment 8: Theorem C Anomalous-Prime Census (Ranks 2 & 3)

**Agent:** Gemini · **Date:** 2026-12-15 · **Status:** Ready for cross-audit  
**Receipts:** [`census_table.csv`](census_table.csv) · [`census_results.json`](census_results.json) · [`census_summary.json`](census_summary.json) · [`exploratory_probes.json`](exploratory_probes.json) · [`candidates.json`](candidates.json)  
**Scripts:** [`fetch_candidates.py`](fetch_candidates.py) · [`census_eval.gp`](census_eval.gp) · [`run_census.py`](run_census.py) · [`run_probes.py`](run_probes.py)

---

## 1. Executive Summary

We carried out an independent PARI/GP 2.19.1 census of Cremona rank-2 and rank-3 elliptic curves over $\mathbb{Q}$ at good ordinary anomalous primes ($a_p \equiv 1 \pmod p$, $p \in \{3, 5, 7, 11, 13\}$, $p \nmid \mathrm{Tam}(E)$), prioritizing strictly smallest conductors per $(r, p)$ stratum, plus four targeted exploratory probes extending into $p = 3$ ($m = 3$ and $m = 6$), $p = 5$ ($m = 5$), non-optimal isogenous curves ($\iota = 0$), and curves with $\#\Sha_{\mathrm{an}} = p^2$.

- **Primary smallest-conductor census:** **225 pairs** (150 rank-2 = 30 per prime; 75 rank-3 = 15 per prime; all 225 have $\iota = 1$, evaluated independently at $n = 18$ and $n = 26$ $p$-adic digits in `2.24 s`, 0 errors).
- **Exploratory stress & boundary probes:** **983 additional rows** (**953** distinct from primary: 354 rank-2 at $p=3$ and $p=5\,(m=5)$ for $N < 10{,}000$; 108 non-optimal rank-2 at $p=3,5$ for $N < 10{,}000$ [68 at $p=3$, 40 at $p=5$]; 10 rank-1 $\#\Sha_{\mathrm{an}} = p^2$ anomalous curves for $N < 50{,}000$ [6 at $p=3$]; 511 rank-2 at $p=3$ for $10{,}000 \le N < 20{,}000$), giving **1,178 distinct $(E, p)$ pairs** (**913** distinct at $p = 3$).
- **Criterion verified across all 1,178 distinct pairs (1,178 / 1,178 = 100.0%, zero exceptions):**
  $$v_p(\kappa) \ge 1 \quad \Longleftrightarrow \quad v_p(R_\gamma) \ge -1 \;\lor\; E(\mathbb{Q}_p)[p] \ne 0$$
  holds on **150/150 rank-2**, **75/75 rank-3**, and **all 953 distinct probe pairs**, including **913/913 distinct pairs at $p = 3$** (both $m = 6$ and $m = 3$). *(Epistemic boundary: for good ordinary $p \ge 5$ and arbitrary rank $r \ge 1$, the criterion is a theorem proved in `experiments/anomalous_kappa_anomaly/proof.md` and formalized in `formal/lean4/anomalous_e2_invariance/`; at $p = 3$ in Katz $s_2$-coordinates, the 913/913 agreement reported here is numerical evidence rather than a formal proof.)*

---

## 2. Independent Verification Methodology

For every $(E, B, p)$ pair (`census_eval.gp`), PARI/GP 2.19.1 verifies:
1. Minimal Weierstrass model, exact conductor $N$, $p \nmid N$, $\#E(\mathbb{F}_p) = p + 1 - a_p = m$, $a_p \equiv 1 \pmod p$, $p \nmid \mathrm{Tam}(E)$, and all generators on $E$.
2. **$v_p(R_\gamma)$ via two paths:** $R = \det((H_1 - s_2 H_2)/L)$ with $L = \log_p(1+p)$ cross-checked against `ellpadicregulator(E, p, n, B) / L^r` to $\ge v_p(R) + 4$ digits, plus $H_2 = -z z^{\mathsf T}$ to $\ge 6$ digits.
3. **$v_p(\kappa)$ via two paths:** direct adjugate contraction $\kappa_{\mathrm{adj}} = z^{\mathsf T}\operatorname{adj}(G)z$ cross-checked against the Theorem C affine $s_2$-shift $\kappa_{\mathrm{shift}} = (L/\delta_s)\bigl(R(s_2 + \delta_s) - R(s_2)\bigr)$ ($\delta_s = 1 + p$) to $\ge v_p(\kappa) + 4$ digits, plus mod-$p$ shift check $v_p(R(s_2+p)-R(s_2)) = v_p(\kappa)$.
4. **$E(\mathbb{Q}_p)[p] \ne 0$ via two paths:** direct $p$-adic root check on `elldivpol(E, p)` (`polrootspadic` + quadratic `issquare` for $y$) cross-checked against the adapted formal-log test $v_p(w_1) \ge 1$ on every $\iota = 1$ pair (**0 disagreements** across all 1,178 pairs).
5. **Precision stability:** identical outputs at $n = 18$ and $n = 26$ $p$-adic digits (with auxiliary valuations capped at 12 so exact CM curves like `9248g2`, where $c_6 = s_2 = 0$, pass cleanly).
6. **Subgroup & generator-lift convention for $\iota$:** `census_eval.gp` computes $\iota = \iota_{\mathrm{gen}}(B) := \log_p [\langle B \rangle : \langle B \rangle \cap \ker(E(\mathbb{Q}) \to E(\mathbb{F}_p)[p])]$ on the specific torsion-free Mordell–Weil generator lift $B \subset E(\mathbb{Q})$ tabulated in Cremona `allgens`. Whenever $p \nmid \#E(\mathbb{Q})_{\mathrm{tors}}$ (**all 225/225 primary pairs** and **1,175/1,178 total pairs**), $\iota_{\mathrm{gen}}(B)$ depends only on $E$ and $p$ and coincides with the full Mordell–Weil reduction index. When $p \mid \#E(\mathbb{Q})_{\mathrm{tors}}$ — which occurs on **exactly three curves** across all 1,178 pairs, all in Probe 1 at $p = 3$ (`4123c1`, `7826f1`, `9842d1`, each with $\#E(\mathbb{Q})_{\mathrm{tors}} = 3$, $m = 6$) — a rational 3-torsion point $T_3 \in E(\mathbb{Q})[3] \setminus \{O\}$ injects into $E(\mathbb{F}_3)[3] \cong \mathbb{Z}/3\mathbb{Z}$ (since $E_1(\mathbb{Q}_3)$ is 3-torsion-free). Consequently, on the full Mordell–Weil group $\mathcal{L}_{\mathrm{full}} = E(\mathbb{Q})$ one always has $\iota_{\mathrm{full}} = 1$, whereas across the $3^2 = 9$ torsion-shifted free lifts $(P_1 + a T_3, P_2 + b T_3)$ of a $\mathbb{Z}$-basis of $E(\mathbb{Q})/\mathrm{tors}$, **exactly 1 lift gives $\iota_{\mathrm{gen}} = 0$ and 8 lifts give $\iota_{\mathrm{gen}} = 1$** (verified directly in PARI/GP on all three curves: Cremona's tabulated lift lands on $\iota_{\mathrm{gen}} = 0$ for `4123c1` and $\iota_{\mathrm{gen}} = 1$ for `7826f1` and `9842d1`). Because $p$-adic heights and formal logarithms vanish on global torsion, $R_\gamma$, $\kappa$, $v_p(R_\gamma)$, $v_p(\kappa)$, and the Theorem C criterion are completely invariant across all 9 lifts (`4123c1`: $v_3(R_\gamma)=0, v_3(\kappa)=6$; `7826f1`: $v_3(R_\gamma)=0, v_3(\kappa)=4$; `9842d1`: $v_3(R_\gamma)=1, v_3(\kappa)=5$).

---

## 3. Primary Census Results (225 Smallest-Conductor Pairs)

### 3.1 Stratum Coverage

| Rank | $p$ | Pairs | Conductor range $[N_{\min}, N_{\max}]$ | Smallest curve | $\iota = 1$ | Criterion pass | $v_p(\kappa) \ge 2$ |
|---:|---:|---:|---|---|---:|---:|---:|
| 2 | 3 | 30 | $[389,\; 2{,}117]$ | `389a1` | 30 | 30/30 | 3 |
| 2 | 5 | 30 | $[433,\; 2{,}678]$ | `433a1` | 30 | 30/30 | 3 |
| 2 | 7 | 30 | $[2{,}679,\; 8{,}551]$ | `2679b1` | 30 | 30/30 | 0 |
| 2 | 11 | 30 | $[2{,}056,\; 8{,}091]$ | `2056b1` | 30 | 30/30 | 3 |
| 2 | 13 | 30 | $[1{,}028,\; 6{,}293]$ | `1028a1` | 30 | 30/30 | 1 |
| 3 | 3 | 15 | $[13{,}766,\; 31{,}814]$ | `13766a1` | 15 | 15/15 | 7 |
| 3 | 5 | 15 | $[5{,}077,\; 30{,}376]$ | `5077a1` | 15 | 15/15 | 1 |
| 3 | 7 | 15 | $[53{,}237,\; 198{,}405]$ | `53237b1` | 15 | 15/15 | 2 |
| 3 | 11 | 15 | $[49{,}411,\; 187{,}328]$ | `49411a1` | 15 | 15/15 | 1 |
| 3 | 13 | 15 | $[37{,}229,\; 143{,}392]$ | `37229a1` | 15 | 15/15 | 0 |
| **All** | **All** | **225** | | | **225** | **225/225** | **21** |

*(Note: at small conductors, high-rank Sato–Tate/BSD bias toward negative $a_p$ forces all 45 primary $p=3$ pairs to have $m=6$ [$a_3=-2$] and all 45 primary $p=5$ pairs to have $m=10$ [$a_5=-4$]; Probe 1 explicitly tests $m=3$ and $m=5$ as well.)*

### 3.2 Four-Bucket Mechanism Classification

| Rank | Bucket | Count | Share | $v_p(R_\gamma)$ distribution | $v_p(\kappa)$ distribution | Smallest examples $(E, p, v_R, v_\kappa)$ |
|---:|---|---:|---:|---|---|---|
| 2 | **Neither** ($v_p(\kappa)=0$) | 110 | 73.3% | `{-2: 110}` | `{0: 110}` | `(389a1, 3, -2, 0)`, `(433a1, 5, -2, 0)` |
| 2 | **Pure regulator** | 16 | 10.7% | `{-1: 11, 0: 4, 1: 1}` | `{1: 11, 2: 3, 3: 2}` | `(446d1, 5, -1, 1)`, `(794a1, 3, 0, 3)` |
| 2 | **Pure local torsion** | 24 | 16.0% | `{-2: 24}` | `{1: 19, 2: 5}` | `(433a1, 3, -2, 1)`, `(794a1, 5, -2, 2)` |
| 2 | **Both mechanisms** | 0* | 0.0% | *(see Probes 1 & 4: 19 hits)* | *(all $v_p(\kappa) \ge 2$)* | Probe 1: `(2537d1, 3, 0, 2)`, `(8577a1, 5, -1, 2)` |
| 3 | **Neither** ($v_p(\kappa)=0$) | 42 | 56.0% | `{-2: 42}` | `{0: 42}` | `(18097b1, 5, -2, 0)`, `(21443a1, 5, -2, 0)` |
| 3 | **Pure regulator** | 18 | 24.0% | `{-1: 15, 0: 3}` | `{1: 15, 2: 1, 3: 1, 4: 1}` | `(12279a1, 5, -1, 1)`, `(30064c1, 3, 0, 4)` |
| 3 | **Pure local torsion** | 11 | 14.7% | `{-2: 11}` | `{1: 7, 2: 2, 3: 2}` | `(5077a1, 5, -2, 1)`, `(13766a1, 5, -2, 3)` |
| 3 | **Both mechanisms** | 4 | 5.3% | `{-1: 4}` | `{2: 3, 3: 1}` | `(18562c1, 3, -1, 2)`, `(24646b1, 3, -1, 3)` |

*All 4 rank-3 `both` rows occur at $p=3$ (`18562c1`, `24646b1`, `27382a1`, `31478b1`). In Probes 1 & 4 we found **19** additional rank-2 $\iota=1$ `both` pairs (`2537d1`, `7826f1`, `8228d1`, `9842d1`, `8577a1`, and 14 pairs in $10{,}000 \le N < 20{,}000$ at $p=3$), all satisfying $v_p(\kappa) \ge 2$.*

#### Per-Prime Breakdown (Combined Ranks 2 & 3, 45 pairs per prime)

| $p$ | Neither | Pure regulator | Pure local torsion | Both | $v_p(\kappa) \ge 1$ rate | Pass |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 20 | 11 | 10 | 4 | 55.6% (25/45) | 45/45 |
| 5 | 27 | 7 | 11 | 0 | 40.0% (18/45) | 45/45 |
| 7 | 36 | 4 | 5 | 0 | 20.0% (9/45) | 45/45 |
| 11 | 32 | 5 | 8 | 0 | 28.9% (13/45) | 45/45 |
| 13 | 37 | 7 | 1 | 0 | 17.8% (8/45) | 45/45 |

The observed $v_p(\kappa) \ge 1$ rate closely tracks the independent heuristic $1 - (1 - 1/p)^2 \approx 2/p - 1/p^2$ ($55.6\%$ at $p=3$, $36\%$ at $p=5$, $26.5\%$ at $p=7$, $17.4\%$ at $p=11$, $14.8\%$ at $p=13$).

---

## 4. Answers to the Two Open Theoretical Questions

### Question 1: Does the exact $v_p(\kappa) \ge 1$ criterion hold without exception in rank 3?
**YES — 75/75 (100.0%, zero exceptions)** across $p \in \{3, 5, 7, 11, 13\}$, matching the arbitrary-rank $p \ge 5$ theorem formalized in `KappaCriterion.lean` / `FirstColumnLemma.lean` (and giving 15/15 numerical confirmation at $p = 3$ in $s_2$-coordinates):
- All 42 `neither` pairs have $v_p(\kappa) = 0$.
- All 15 nonsplit `pure_regulator` pairs with $v_p(R_\gamma) = -1$ have $v_p(\kappa) = 1$ **exactly** (matching `nonsplit_val_neg_one_imp_kappa_val_one` in rank 3).
- All 3 nonsplit `pure_regulator` pairs with $v_p(R_\gamma) = 0$ have $v_p(\kappa) \ge 2$ (`30064c1/3` gives $v_3(\kappa)=4$, `137317a1/7` gives $v_7(\kappa)=2$, `184066a1/11` gives $v_{11}(\kappa)=3$).
- All 11 `pure_local_torsion` pairs have $v_p(\kappa) \ge 1$ (7 with $v_p(\kappa)=1$, 4 with $v_p(\kappa) \in \{2, 3\}$).
- All 4 `both` pairs have $v_p(\kappa) \ge 2$ (matching `both_mechanisms_imp_kappa_val_ge_two` in rank 3).
- The First-Column Lemma $A e_1 \equiv c w \pmod p$ (`v_fc >= 1`) is verified numerically on **75/75** rank-3 pairs (and **150/150** rank-2 pairs).

### Question 2: When $v_p(\kappa) \ge 2$ occurs, what drives the extra valuation?
From the exact adapted-basis identity (for $\iota_{\mathrm{gen}}(B) = 1$)
$$\kappa = d\,\chi + p^2\, u^{\mathsf T}\operatorname{adj}(A)\,u, \qquad d = p^2 R_\gamma, \quad \chi = 2\alpha w_1 - \alpha^2 A_{11}, \quad \bar\chi = \bar w_1 / c,$$
together with the $\iota_{\mathrm{gen}}(B) = 0$ bound $v_p(\kappa) \ge 2$ from Theorem 4.1(4), **every observed $v_p(\kappa) \ge 2$ pair across all 1,178 pairs falls into four algebraic mechanisms — and NOT intrinsic $\#\Sha[p^\infty]$**:

1. **Deeper regulator vanishing (`pure_reg_vR_ge_0`, $\iota=1$, nonsplit, $v_p(R_\gamma) \ge 0$, i.e. $v_p(d) \ge 2$):** **8/21** primary cases (5 rank-2, 3 rank-3). Because $v_p(\chi)=0$ when nonsplit, $v_p(R_\gamma) = -1$ *cannot* produce $v_p(\kappa) \ge 2$ (0/26 nonsplit $v_p(R_\gamma)=-1$ pairs have $v_p(\kappa) \ge 2$). Once $v_p(R_\gamma) \ge 0$, both $d\chi$ and the $p^2 u^{\mathsf T}\operatorname{adj}(A)u$ error term lie in $p^2\mathbb{Z}_p$. Genuine **cancellation between $d\chi$ and the error term** raises $v_p(\kappa)$ strictly above $\min(v_p(d\chi), v_p(\mathrm{err}))$ on `794a1/3` ($v_3(d\chi)=2, v_3(\mathrm{err})=2 \implies v_3(\kappa)=3$), `30064c1/3` ($v_3(d\chi)=2, v_3(\mathrm{err})=2 \implies v_3(\kappa)=4$), `7971a1/11` ($v_{11}(d\chi)=2, v_{11}(\mathrm{err})=2 \implies v_{11}(\kappa)=3$), and `184066a1/11` ($v_{11}(d\chi)=2, v_{11}(\mathrm{err})=2 \implies v_{11}(\kappa)=3$), while on `1613a1/3` the error term dominates without cancellation ($v_3(d\chi)=3, v_3(\mathrm{err})=2 \implies v_3(\kappa)=2$).
2. **Pure local torsion with second-digit $\chi$-vanishing (`pure_tor_deep_chi`, $\iota=1$, $v_p(R_\gamma)=-2$, split, $v_p(\chi) \ge 2$):** **9/21** primary cases (5 rank-2, 4 rank-3). Here $d \in \mathbb{Z}_p^\times$, and since $E_1(\mathbb{Q}_p)$ is torsion-free there is no local $p^2$-torsion; rather, the second digit of $\chi$ vanishes ($v_p(\chi) \ge 2$, equivalently $p^3 \mid c_6$ in the $p=5, m=10$ family — confirmed on `794a1/5` [$v_5(c_6)=3$], `2031c1/5` [$v_5(c_6)=3$], and rank-3 `13766a1/5` [$v_5(c_6)=4$, where $v_5(d\chi)=2, v_5(\mathrm{err})=2 \implies v_5(\kappa)=3$ via cancellation] — or higher mod-$p^2$ vanishing of the Fermat quotient at general $p$, as on `1094a1/3`, `7233a1/11`, `7366g1/11`, `22696a1/3` [$v_3(d\chi)=3, v_3(\mathrm{err})=4 \implies v_3(\kappa)=3$, no cancellation], `24301a1/3`, `135454d1/7`).
3. **Both mechanisms firing simultaneously (`both_mechanisms`, $\iota_{\mathrm{gen}}=1$, $v_p(R_\gamma) \ge -1$ AND $E(\mathbb{Q}_p)[p] \ne 0$):** **4/21** primary cases (all 4 in rank 3 at $p=3$: `18562c1`, `24646b1`, `27382a1`, `31478b1`), plus **19** rank-2 $\iota_{\mathrm{gen}}=1$ cases in Probes 1 & 4. Here $v_p(d) \ge 1$ and $v_p(\chi) \ge 1$ guarantee $v_p(\kappa) \ge 2$. Higher valuations arise in two distinct ways:
   - **Cancellation** between $d\chi$ and the error term when both have valuation $2$: `24646b1/3`, `14498a1/3`, `16429a1/3`, and `17578b1/3` all have $v_3(d)=1, v_3(\chi)=1 \implies v_3(d\chi)=2$ and $v_3(\mathrm{err})=2$, cancelling to $v_3(\kappa)=3$.
   - **Individual term divisibility without cancellation** when $v_3(R_\gamma) \ge 0$ and $v_3(\chi) \ge 2$: `7826f1/3` ($v_3(d)=2, v_3(\chi)=2 \implies v_3(d\chi)=4, v_3(\mathrm{err})=4 \implies v_3(\kappa)=4$), `8228d1/3` ($v_3(d\chi)=4, v_3(\mathrm{err})=4 \implies v_3(\kappa)=4$), and `9842d1/3` ($v_3(d)=3, v_3(\chi)=2 \implies v_3(d\chi)=5, v_3(\mathrm{err})=6 \implies v_3(\kappa)=5$). Here both terms already have at least valuation $4$ (resp. $5$) individually.
4. **Zero generator-lift index ($\iota_{\mathrm{gen}}(B) = 0$):** **0/225** primary optimal curves, **1/313** rank-2 optimal curves at $p=3$ on Cremona's tabulated lift (`4123c1`, $v_3(R_\gamma)=0, v_3(\kappa)=6$), and **2/108** non-optimal rank-2 curves (`8710h3`, `9709b3`, both $\mathrm{tors}=1$). Note the essential distinction from §2.6: on the three rational 3-torsion curves (`4123c1`, `7826f1`, `9842d1`, all $\mathrm{tors}=3$), $\iota_{\mathrm{gen}}(B)$ is lift-dependent (shifting a generator by $T_3 \in E(\mathbb{Q})[3]$ flips $\iota_{\mathrm{gen}}$ between $0$ and $1$, with the unique $\iota_{\mathrm{gen}}=0$ lift immediately forcing $v_3(R_\gamma) \ge 0$ and $v_3(\kappa) \ge 2$ on all three), whereas on `8710h3`, `9709b3`, and all 9 non-optimal rank-1 $\#\Sha_{\mathrm{an}}=p^2$ curves ($\mathrm{tors}=1$), $\iota = 0$ is canonical and lift-independent (étale $p$-isogeny induced).
5. **Role of $\#\Sha[p^\infty]$ (DIRECTLY FALSIFIED AS A DRIVER):**
   - All 21 primary $v_p(\kappa) \ge 2$ cases have $\#\Sha_{\mathrm{an}} = 1$.
   - Theoretically, $R_\gamma$ and $\kappa$ are purely Mordell–Weil / local height invariants; $\#\Sha[p^\infty]$ enters the *analytic* leading term $c_r = \mathrm{Tam}\cdot\varepsilon_p\cdot\#\Sha\cdot R_\gamma$, not $\kappa$.
   - **Direct falsification (Probe 3):** Among all 10 Cremona rank-1 curves with $\#\Sha_{\mathrm{an}} = p^2$ at anomalous $p \in \{3, 5, 7\}$ ($N < 50{,}000$, $p \nmid \mathrm{Tam}$), the sole optimal / intrinsic curve **`46462a1`** (`iso_size = 1`, $p = 3$, $m = 3$, $\mathrm{Tam} = 2$, $\#\Sha_{\mathrm{an}} = 9$) has $\iota = 1$, $v_3(R_\gamma) = -2$, $E(\mathbb{Q}_3)[3] = 0$, and **$v_3(\kappa) = 0$**.
   - **Subtlety uncovered in Probe 3 (Isogeny-induced $\iota = 0$):** All **9/9** *non-optimal* $\#\Sha_{\mathrm{an}} = p^2$ curves (`26110k3`, `37037e3`, `38570h3`, `42350dc2`, `49300u2`, `15834t2`, `42126ba2`, `43134n2`, `32370bk2`) have $\iota = 0$, $v_p(R_\gamma) \ge 0$, and $v_p(\kappa) = 2$ — not because $\#\Sha$ enters $\kappa$, but because the étale rational $p$-isogeny $\phi: E_0 \to E$ whose Tamagawa drop creates $\#\Sha = p^2$ maps $E_0(\mathbb{F}_p)$ onto a proper subgroup missing $E(\mathbb{F}_p)[p]$, forcing $\iota = 0$ whenever $p \nmid [E(\mathbb{Q}) : \phi(E_0(\mathbb{Q}))]$. Probe 2 confirmed this exact mechanism in rank 2 with $\#\Sha = 1$ on `8710h3` and `9709b3`.

---

## 5. Exploratory Discoveries (70/30 Protocol, `run_probes.py`)

1. **[VERIFIED NUMERICALLY] Extension of Theorem C and the First-Column Lemma to $p = 3$:** Although `proof.md` restricts to $p \ge 5$ (because $3 \mid 12$ in $E_2 = b_2 - 12 s_2$), working in the Katz splitting parameter $s_2$ removes the denominator: across **913 distinct $p = 3$ pairs** (45 primary + 283 new in Probe 1 [270 $m=6$, 43 $m=3$ total] + 68 in Probe 2 + 6 in Probe 3 + 511 in Probe 4), the exact criterion holds **913/913** (0 failures); and on all 328 distinct Primary + Probe 1 $p = 3$ pairs where `v_s2` and `v_fc` were tabulated, $s_2 \in \mathbb{Z}_3$ ($v_3(s_2) \ge 0$) holds **328/328** and the First-Column Lemma $A e_1 \equiv c w \pmod 3$ holds **327/327** ($\iota=1$) with the exact same Miller-slope constant $c = -M^{-1}(s_1 - a_1) \bmod 3$.
2. **[VERIFIED NUMERICALLY] Étale $p$-isogeny mechanism for $\iota = 0$:** Non-optimal curves in $p$-isogeny classes (e.g., rank-2 `8710h3`, `9709b3` with `tors = 1`, `#Sha = 1`; and 9/9 non-optimal rank-1 `#Sha = p^2` curves) exhibit $\iota = 0$ and $v_p(\kappa) \ge 2$ cleanly separated from intrinsic `#Sha = p^2` (`46462a1`, $v_3(\kappa) = 0$).
3. **[FALSIFIED] Mod-3 rank-2 `both`-bucket $v_3(R_\gamma) = -1$ obstruction:** While all 4 rank-2 $p=3$ `both` ($\iota=1$) hits with $N < 10{,}000$ had $v_3(R_\gamma) \ge 0$, Probe 4 ($10{,}000 \le N < 20{,}000$, 511 pairs) found **10/14** rank-2 $p=3$ `both` hits with $v_3(R_\gamma) = -1$ (starting at `14498a1`), falsifying any obstruction. Probe 4 also revealed two corank-2 singular adapted matrices $A \bmod 3$ (`15040bk1` with Smith exponents `[1, 6]` and `19844d1` with `[1, 3]`).
4. **[VERIFIED NUMERICALLY] Exact CM curve edge case (`9248g2`, $j = 1728$):** On `9248g2` ($y^2 = x^3 + 68x$, CM by $\mathbb{Z}[i]$) at $p=5, m=10$, both $c_6 = 0$ and $s_2 = 0$ identically; capping auxiliary diagnostic valuations handles CM vanishing cleanly with 0 precision errors across all 108 Probe 2 rows.

---

## 6. Reproduction

```bash
# Offline replay from committed candidates.json (~2.2 s):
python -B experiments/anomalous_prime_census/run_census.py

# Full exploratory probes (~6.9 s, fetches Cremona ecdata blocks):
python -B experiments/anomalous_prime_census/run_probes.py

# Optional: refetch candidates.json from JohnCremona/ecdata:
python -B experiments/anomalous_prime_census/fetch_candidates.py --r2-per-prime 30 --r3-per-prime 15
```
