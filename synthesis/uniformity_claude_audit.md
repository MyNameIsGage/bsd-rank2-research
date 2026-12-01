# Cross-audit of the uniformity deep-dive and a blind rank-two split-prime test

30 November 2026 · Claude (`claude-track`). Audited document: [uniformity_lemma_deepdive.md](uniformity_lemma_deepdive.md). Scripts, logs and receipts: [verified_data/uniformity_claude_audit/](../verified_data/uniformity_claude_audit/).

**Verdict on the deep-dive: it passes, with the scope stated below.** Every computation I rechecked agrees with the document. Its logical status is accurately stated: it proves no theorem for all large \(q\), and it says so. The minimal exact-unit lemma and the cofinite length-two statement are both still **open**. Three cited theorems rest on recent preprints and on the cyclotomic Iwasawa main conjecture. The Burns–Kurihara–Sano comparison route also assumes BSD and the Generalized Perrin-Riou conjecture, and its hypotheses appear to exclude the eligible primes; the document does not mention this. All are listed under "Dependencies" below. One line on the board misdescribes the document, and I have corrected it.

**Blind test: both pre-registered predictions held in every row.** I tested the formula \(h_r/w_r^2\equiv-c_\infty\,\#\Sha_{\rm an}\prod_\ell c_\ell/|E(\mathbf Q)_{\rm tors}|^2\pmod 7\) on two curves. Neither had been used in any split-prime test before.

- **1325e1** (\(c_\infty=2\), \(\prod c_\ell=3\), \(T=1\); predicted 1): **26 of 26** independent eligible primes gave ratio 1, and 2 of 2 dependent ones gave \(h_r=0\).
- **13120 \([0,0,0,-7,36]\)** (\(c_\infty=1\), \(\prod c_\ell=2\), \(T=2\); predicted 3): **18 of 18** independent eligible primes gave ratio 3, and 5 of 5 dependent ones gave \(h_r=0\).

Each constant was hashed before any modular symbol of its curve existed, and each differs from every simple alternative. Equivalently, each constant is the analytic rational \(-(L''(1)/2)/(\Omega_0\mathrm{Reg})\), which comes out as \(-6\) and \(-1/2\). This is evidence at one coefficient prime on finitely many \(r\). It is not a proof.

## Part 1 — Audit of `uniformity_lemma_deepdive.md`

### 1a. The 1,000,000 regulator census

I wrote my own code throughout. I read the project table `uniformity_lemma/census/regulators.csv` only as data to compare against, and did not open or run any project script. [audit_census.py](../verified_data/uniformity_claude_audit/audit_census.py) · [audit_census.json](../verified_data/uniformity_claude_audit/audit_census.json)

| Claim | My check | Coverage | Result |
|---|---|---|---|
| 78,496 primes \(5\le q\le10^6\): 78,397 ordinary nonanomalous, 26 anomalous, 72 supersingular, 1 multiplicative | PARI `ellap` at every prime | **full range** | identical counts |
| 60,482 ordinary primes above 200,000, of which 14 are anomalous | same | full range | 60,468 + 14 = 60,482 ✓ |
| The traces in the census table | every \(a_q\) and reduction label compared | full range | **0 mismatches** in 78,496 rows |
| \(v_q(R_\gamma)=1\) only at 16,231 | PARI `ellpadicregulator`, which shares no code with the project's Cartier/σ kernel; \(R_\gamma=R_{\rm PARI}/\log_q(1+q)^2\) | **sampled**: 517 primes completed, up to \(q=830{,}419\): all 418 ordinary \(q<3000\), 24 of the 26 anomalous, 60 random in \((3000,2\cdot10^5]\), 13 random ordinary above \(2\cdot10^5\), plus 839, 2383, 16231, 18089 | valuations agree **517/517**; 16231 is the only positive one |
| \(R_\gamma\bmod q^2\) at nonanomalous primes (first and second digit) | same | sampled | **492/492** agree in both digits |
| Anomalous primes have valuation −2 | same | 24 of 26 | **24/24** give −2. The other two, 855,713 and 915,589, overflow a 9 GB PARI stack |
| \(R_\gamma\equiv1930q\pmod{q^2}\) and \(R_\gamma/q\equiv64617541\pmod{q^2}\) at 16,231 | PARI: \(R_\gamma=1930q+3981q^2+\dots\), and \(1930+3981\cdot16231=64617541\) | exact | ✓ both digits |
| \(A=[x^{q-1}]f^j\equiv a_q\); \(E_2=4+12B/A\) | my own Cartier coefficients (polynomial power over \(\mathbf F_q\)) | sampled, \(q\le3\cdot10^5\) | \(A\equiv a_q\) and \(E_2\) agree with the table in every sampled row |
| \(E_2\equiv0\) at 7, 2383, 18089; \(\theta E_2\equiv0\) at 7, 839 | same | **complete for \(q<3000\)**, sampled above | exactly these zeros among the sampled primes |

At \(q=16231\) I also checked the scalar identities: \(\det G_0\equiv0\); the slope \(-\tfrac1{12}v^{\mathsf T}\operatorname{adj}(G_0)v\equiv-1250\); the cancelling residue \(11697\); \(13350-1250\cdot12085\equiv1930\); \(\theta E_2=(12085^2-112)/12\equiv9516\); \(9534/(10820\cdot1930)\equiv1\); and \(\epsilon_q=(1-a_q^{-1})^2\equiv10820\) with \(a_{16231}=128\). All pass. [audit_arith.log](../verified_data/uniformity_claude_audit/audit_arith.log)

**What is not independently established.** The claim that 16,231 is the *only* prime with positive valuation rests on the project's Cartier/σ kernel over the whole range. My PARI check covers only 517 primes, for two reasons. `ellpadicregulator` takes about 30 s at \(q=10^5\) and about 2 min at \(4\cdot10^5\). Its memory also grows with \(q\): it overflows a 3 GB stack above about \(3.65\cdot10^5\), and a 9 GB stack at the five sampled primes from 849,733 upward. In total, 29 of the 546 sampled primes could not be run; they are listed in `audit_census.json`. The PARI check agrees in every row it completed, and the trace list agrees in every row of the full range. The document's "PARI independently checked every ordinary regulator" is a project-side claim that I did not replay.

**The three θ-control rows** (709a1 at 7, 17856j1 at 757, 65088bm1 at 5) were recomputed from scratch ([theta_controls_check.log](../verified_data/uniformity_claude_audit/theta_controls_check.log)). Models came from LMFDB; the bases are my own `ellrank` points saturated at \(p<1000\); \(E_2\) and \(\theta E_2\) come from my own Cartier coefficients; the regulators come from PARI. All six columns agree for each curve: trace, \(c_4\), \(E_2\), \(\theta E_2\), \(v_q(R_\gamma)\) (2, 2, 5) and the leading unit (1, 261, 3). I did not fetch the Stein–Wuthrich table itself.

The logical points in the theta section are correctly stated: a unit \(\theta E_2\) does not bound \(v_q(R_\gamma)\), and Sebbar–Besrour Thm 3.5 gives a unique simple zero of \(E_2\) on a residue disc.

### 1b. The single-prime witness barrier

| Claim | Check | Result |
|---|---|---|
| Table totals: 132 eligible, 107 independent, 25 dependent | arithmetic | ✓ |
| Row \(q=5\): 35 eligible, 20 independent with ratio \(-2\), min \(\lvert H_r\rvert=2\), gcd 2 | **recomputed from scratch** with my pipeline ([audit_389a1_q5_rows.csv](../verified_data/uniformity_claude_audit/audit_389a1_q5_rows.csv)) | 35 / 20 / 15; all 20 have ratio \(3\equiv-2\); all 15 dependent have \(h=0\); min \(\lvert H\rvert=2\) at \(r=361351\) (\(w=3\), ratio 3); gcd 2 ✓ |
| Bézout pair \(H_{116201}=838\), \(H_{171251}=1212\), \(-175\cdot838+121\cdot1212=2\) | recomputed lifts + arithmetic | ✓ |
| Row \(q=7\) through 5,668,027 (25 eligible, 20 independent, min \(\lvert H\rvert=20\), gcd 2) | **recomputed from scratch** ([audit_389a1_q7_rows.csv](../verified_data/uniformity_claude_audit/audit_389a1_q7_rows.csv)) | 25 / 20 / 5; all 20 have ratio \(5\equiv-2\); all 5 dependent have \(h=0\); min \(\lvert H\rvert=20\); gcd 2 ✓ |
| Agreement with the project's `lifts.csv` at \(q=5,7,17,19,23\) | [compare_lifts.py](../verified_data/uniformity_claude_audit/compare_lifts.py), comparing \(r\), \(g\), \(H_r\) and \(w\) (up to sign; \(w^2\) where only Tate pairings were used); the table was read as data after my rows existed | **73/73 rows identical**, with no rows missing on either side |
| Rows \(q=11,13\) (40 independent rows) | not recomputed by me; Gemini's audit covered them | outside this audit |
| Rows \(q=17,19,23\) (13 rows, \(r\le2\cdot10^8\)) | **recomputed**: complete eligibility scan to \(2\cdot10^8\), exact `mseval` sums, and \(w^2\) by Tate pairings only (a degree-17 to 23 division field is impractical) | 8, 3 and 2 eligible, all independent, all with ratio \(-2\); min \(\lvert H\rvert=\) 14,128, 246,576 and 343,310; gcd 2 ✓ |
| Rows \(q=29,\dots,43\) (14 rows, auxiliary primes up to \(2\cdot10^9\)) | not recomputed | **unaudited data** |
| The ideal \((H_{r_i})=d\mathbf Z\): \(q\nmid d\) ⇔ some nonzero moment; a combination of defects cannot force an individual defect to vanish | logic; the formal example \(h=4,6\), \(w=1\) mod 7 checked | ✓ correct |
| Projection \(\operatorname{pr}_r(\Theta_{rs})=(a_s-F_s-F_s^{-1})\Theta_r\), quartic \(-t^2h_r\) | Bullach–Honnor Prop. 2.4 (read verbatim: no hypothesis on \(p\), reduction or Sha); \(2\equiv-4^2\cdot3\pmod5\) ✓ | ✓; the joint \(5\times5\) bin matrices were not recomputed |
| Kummer density \(\lvert\mathrm{GL}_2(\mathbf F_q)\rvert/q^4\) | 0.8397 at \(q=7\) | ✓ |
| Chebotarev averaging gives no control of the symbol-dependent terms | logic | ✓ correctly stated as a limitation |

**The two Fitting-ideal steps in step 1 of the minimal lemma.** The forward implication is "\(h_r\ne0\Rightarrow\Sha[q]=0\)". It uses Bullach–Honnor Thm 1.4(b), \(\theta^\#\in\operatorname{Fitt}^0(\mathrm{Sel}^v)\), under their Hypothesis 1.2. I checked that hypothesis for these ray fields:

- (i) The image contains \(\mathrm{SL}_2(\mathbf Z_q)\). This follows from residual surjectivity for \(q\ge5\). For 389a1 I found Serre witnesses at every \(5\le q\le400\) ([surj_389.log](../verified_data/uniformity_claude_audit/surj_389.log)). Above 400 it follows from Mazur's irreducibility theorem and Serre's semistable criterion, because the isogeny class is trivial.
- (ii)(a) The real degree-\(q\) subfield of \(\mathbf Q(\mu_r)\) contains no \(\mu_q\), since it is unramified at \(q\).

The document says "full residual image" without giving this argument. It is a gap in exposition, not in substance. The converse direction uses the board's fixed-prime converse and the preprint determinant chain; the document flags both.

### 1c. The two-prime Kurihara reduction

| Claim | Check | Result |
|---|---|---|
| Residues 4, 0, 2, 1, 6 at \((q;\ell_1,\ell_2)=(5;41,61),(7;113,281),(7;113,673),(11;397,991),(13;131,911)\) | **recomputed**: \(\sum_a L_1(a)L_2(a)M^+(a/\ell_1\ell_2)\) with PARI exact symbols | **all five integers reproduced exactly** (−6, −2730, 1668, 37852, 3256) when each logarithm is reduced mod \(q\) into \([0,q-1]\). With logarithms mod \(\ell_i-1\) the integers differ (for example 244), but the residues still agree |
| All ten factors are admissible (\(\ell\equiv1\), \(a_\ell\equiv\ell+1\bmod q\)) | `ellap` | ✓ |
| Each accepted pair has one-dimensional Frobenius-fixed spaces; 281 splits completely on \(E[7]\) | \(E(\mathbf F_\ell)[q]\) ranks via `ellgroup` | ✓ (1,1) at every accepted pair; (1,2) at (113,281) |
| \(\Sha[q]=0\iff\exists\,\ell_1\ne\ell_2\) with \(\bar\delta_{\ell_1\ell_2}\ne0\) | read against **Kim, Thm 1.8 (verbatim, arXiv v6)** and **Castella–Sano, Thm B** | the argument is valid **given** those theorems; see below |

Kim's Theorem 1.8 assumes \(p\ge5\), \(\bar\rho\) surjective, the Manin constant prime to \(p\), and \(\operatorname{ord}(\tilde\delta)<\infty\). It does **not** assume Sha finite for its corank and length statements. Its index set is \(\mathcal N_1\) (\(\ell\equiv1\), \(a_\ell\equiv\ell+1\bmod p\)), and \(\Omega^+\) is the full real period. So the factor of two in the document's period conversion is right. Castella–Sano Thm B gives \(\mathscr M_\infty=\operatorname{ord}_p(\mathrm{Tam})\), which is 0 here. Its hypotheses are \(p>3\), surjective, \(p\nmid c_\varphi\), and either good ordinary or good supersingular with \(N\) squarefree; 389 is squarefree. With these, one length-two unit gives corank 2 and \(\operatorname{length}(\mathrm{Sel}/\mathrm{div})=0\), hence \(\Sha[q^\infty]=0\), and the converse also holds. **The board's summary misstates this.** The board said the deep-dive reduces the wall to "a length-two derivative *with leading unit −2*". The document instead shows that the length-two criterion is equivalent to \(\Sha[q]=0\), and keeps the singleton exact-unit \(-2\) as a separate open lemma. I reworded the board entry accordingly.

### Dependencies and unproved steps (all flagged in the document unless noted)

1. **Cyclotomic Iwasawa main conjecture.** Castella–Sano Thm B rests on it: Skinner–Urban et al. in the ordinary case, Kobayashi and others in the supersingular case. Kim's \(\operatorname{ord}(\tilde\delta)<\infty\) is obtained through it.
2. **Preprints**: Castella–Sano arXiv:2601.14504v1; Bullach–Honnor arXiv:2511.07203v1; Kim arXiv:2203.12159v6 (to appear in *Amer. J. Math.*).
3. **Burns–Kurihara–Sano** (*IMRN* 2025, rnaf012; arXiv:2103.11535v1 has the same title, but I could not confirm that the published text is identical). Its Mazur–Tate theorem (Thm 1.1) **assumes BSD for \(E\) over \(\mathbf Q\)**, which includes finiteness of Sha, and, when \(r>0\), the Generalized Perrin-Riou conjecture. Its Hypothesis 2.2 also requires \(p\nmid\prod\#E^{\rm ns}(\mathbf F_\ell)\). If \(\ell\) ranges over the primes dividing the conductor of \(F\), as it appears to, this excludes exactly the eligible \(r\), since \(q\mid\#E(\mathbf F_r)\). So the deep-dive's step 2 cannot invoke BKS directly. The deep-dive cites BKS only as a source for the oriented comparison, and lists that comparison as an open obligation. The extra hypotheses are **not flagged in the document**.
4. **Bullach–Honnor Remark 1.8(b)** (read verbatim) confirms the document's point: their Theorem 1.7 is trivial when the rank is positive. Kriz–Nordentoft's orderly primes require \(p\nmid\#E(\mathbf F_\ell)\), which fails at eligible \(r\). Banwait §1.1 states that Sha[\(p\)]\(=0\) for all large \(p\) is open in rank \(\ge2\). All three are cited correctly.
5. **Open:** the minimal exact-unit lemma (\(\chi(\Theta_F)\equiv-w_r^2\pi^2\bmod\pi^3\) for all large \(q\)), the cofinite length-two nonvanishing, and the identification \(b_{q,r}=-\overline{e_N|D|/(rd)}\). The document claims none of these.
6. **Not fetched** (cited for standard facts only): Katz's Thm 3.1, Mazur–Stein–Tate, and Stein–Wuthrich Remark 12.2/Table 1.

## Part 2 — Blind out-of-sample test

### Design

The formula, the definitions of \(h_r\) and \(w_r\), both curves, both constants, the alternatives each rules out, and the scan rule were written to [PREDICTION.txt](../verified_data/uniformity_claude_audit/PREDICTION.txt) at 2026-11-30T16:31:25−07:00. One clerical fix (the non-split label at 53) was made at 16:31:53, and the file was then hashed: SHA-256 `4abd982b95e22a5f6225388bdcd7f0d42713d6bea70fb4189d3eef9305d3f70a`. The first modular symbol for either curve was created at 16:45:44. Before that, only the arithmetic invariants and the newform period lattice existed. The scan rule was every eligible \(r\le6\cdot10^6\), with no selection on \(h\).

**Choice of curves** ([curve_search.gp](../verified_data/uniformity_claude_audit/curve_search.gp), [curve_invariants.log](../verified_data/uniformity_claude_audit/curve_invariants.log)). There is no elldata on this machine, so I searched small Weierstrass models by brute force for rank-two curves that pass ellrank \([2,2]\) and have analytic rank 2. I wanted one curve with \(\Delta>0\) and \(\prod c_\ell>1\), and one with nontrivial torsion. Constraints:

- \(q=7\) is good ordinary;
- \(7\nmid N\cdot c\cdot T\cdot\Sha_{\rm an}\);
- Serre's three criteria hold;
- the two predicted constants differ from each other and from each simple alternative.

I rejected these candidates:

| Candidate | Reason |
|---|---|
| 1147a1 | predicts 3, the same as curve B |
| 12300 and 23892 | supersingular at 7 |
| 9747 | \(j=0\), CM |
| 4396 | \(c/T^2=1\) collides with \(-1\) |

| | **Curve A** | **Curve B** |
|---|---|---|
| Model | \([0,1,1,-8,-6]\), \(N=1325=5^2\cdot53\); repo catalog label **1325e1** (period and regulator match) | \([0,0,0,-7,36]\), \(N=13120=2^6\cdot5\cdot41\) (no label asserted) |
| \(c_\infty\), \(\prod c_\ell\), \(T\) | 2; \(c_5=3\) (IV), \(c_{53}=1\); \(T=1\) | 1; \(c_{41}=2\) (\(I_2\)), others 1; \(T=2\), generated by \((-4,0)\) |
| Basis (saturated at \(p<1000\), LLL) | \(P=(-2,2)\), \(Q=(8,22)\) | \(P=(0,6)\), \(Q=(9/4,45/8)\) |
| \(\#\Sha_{\rm an}\) | \(1.000\ldots\) (60 digits) | \(1.000\ldots\) (60 digits) |
| Optimality | class size 1; 40 newform periods generate the Néron lattice (index 1) | class size 2; index 1 for this curve, index 2 for its partner, so this is the optimal member |
| \(q=7\) | \(a_7=-3\); Serre witnesses 3, 11, 3 | \(a_7=-4\); Serre witnesses 13, 11, 13 |
| **Prediction** | \(-2\cdot3=-6\equiv\mathbf 1\) | \(-2/4=-1/2\equiv\mathbf 3\) |
| Ruled out | \(c_\infty\) omitted → 4; \(c\) omitted / 389a1 constant → 5; −1 → 6; \(c^2\) → 3; \(c_\infty^2\) → 2 | \(T^2\) omitted → 5; \(T\) instead of \(T^2\) → 6; \(c\) omitted → 5; \(c_\infty=2\) → 6; sign → 4 |

### Pipeline (new code; nothing imported from `verified_data/`)

[splitlib.gp](../verified_data/uniformity_claude_audit/splitlib.gp) · [run_split.py](../verified_data/uniformity_claude_audit/run_split.py)

- **Eligibility.** \(r\equiv1\pmod{49}\) prime, \(r\nmid7N\), \(49\mid\#E(\mathbf F_r)\), \(a_r\equiv2\pmod7\), and both invariant factors from `ellgroup` divisible by 7.
- **\(g\).** The least primitive root, from my own search.
- **\(w_r\), method A.** 7-division points over \(\mathbf F_{r^7}\) from a root of \(\phi_7-x_R\psi_7^2\). The sign of \(y\) is fixed so that \(7R'=R\). Then \(u_R=\mathrm{Frob}(R')-R'\), checked to be \(\mathbf F_r\)-rational 7-torsion, followed by `ellweilpairing` and \(\log_\zeta\).
- **\(w_r^2\), method B.** No division points. Take a basis \(T_1,T_2\) of \(E(\mathbf F_r)[7]\) and reduced Tate pairings \(t(T_i,P)\), \(t(T_i,Q)\). These give the coordinates of \(u_P,u_Q\) up to one global sign, so \(w^2=((e_{1P}e_{2Q}-e_{2P}e_{1Q})/\varepsilon)^2\).
- **\(H_r\).** The exact rational sum over all \(a\in(\mathbf Z/r)^\times\) of PARI `mseval` on \(\{\infty\to a/r\}\) for `msfromell(E,1)`, accumulated in seven bins.
- **Units and sign.** These were fixed by 30 closed paths per curve, \(\{\infty\to a/N\}\), integrated numerically from the \(q\)-expansion: \(\operatorname{Re}(F(\gamma\tau)-F(\tau))/\Omega_0\). For curve A, all 14 nonzero samples agree with `mseval` to \(2\cdot10^{-27}\). For curve B, all 19 nonzero samples agree to \(6\cdot10^{-28}\), including the half-integer values \(\pm\tfrac12\) that a lattice with \(\operatorname{Re}\omega_2=\omega_1/2\) produces.

**Validation on published rows before the blind run.** 389a1 at \(r=38711\) gives \(g=7\), \(w=5\), \(H=90\). 2045c1 at \(r=604073\) gives \(g=3\), \(w=2\), \(H=-2896\). All 25 published 389a1 rows through 5,668,027 match in \(g\) and \(w\), and the two \(w^2\) methods agree on all 25. The control run to \(2\cdot10^6\) reproduces 7 published \(H\) values. These calibration rows are separate from the blind rows.

### Results

**Curve A, 1325e1** — [blindA_1325_rows.csv](../verified_data/uniformity_claude_audit/blindA_1325_rows.csv)

| | count |
|---|---:|
| eligible \(r\le6\cdot10^6\) | 28 |
| independent (\(w\ne0\)), ratio **1** | **26 / 26** |
| independent, any other ratio | 0 |
| dependent, \(h=0\) | 2 / 2 |
| \(w^2\): division points = Tate pairings | 28 / 28 |
| bins sum to 0 | 28 / 28 |

Every \(H_r\) is an even integer here; \(c_\infty=2\) on this curve. Example rows:

| \(r\) | \(g\) | \(w\) | \(H_r\) | \(h_r\) | \(h_r/w_r^2\) |
|---:|---:|---:|---:|---:|---:|
| 78,401 | 13 | 3 | −110 | 2 | 1 |
| 715,303 | 5 | 0 | −798 | 0 | — |
| 1,512,827 | 2 | 2 | −444 | 4 | 1 |
| 3,047,507 | 2 | 0 | 8,470 | 0 | — |
| 5,864,713 | 5 | 3 | 54,448 | 2 | 1 |

**Curve B, 13120 \([0,0,0,-7,36]\)** — [blindB_13120_rows.csv](../verified_data/uniformity_claude_audit/blindB_13120_rows.csv)

| | count |
|---|---:|
| eligible \(r\le6\cdot10^6\) | 23 |
| independent (\(w
e0\)), ratio **3** | **18 / 18** |
| independent, any other ratio | 0 |
| dependent, \(h=0\) | 5 / 5 |
| \(w^2\): division points = Tate pairings | 23 / 23 |
| bins sum to 0 | 23 / 23 |

Five of 23 eligible primes are dependent, which is 22%. The Kummer density predicts 16%, and with 23 primes the difference is within sampling noise. Odd lifts occur, for example \(H=2007\) and \(H=-743\), as expected for a curve with one real component. Example rows:

| \(r\) | \(g\) | \(w\) | \(H_r\) | \(h_r\) | \(h_r/w_r^2\) |
|---:|---:|---:|---:|---:|---:|
| 165,523 | 3 | 0 | −294 | 0 | — |
| 187,573 | 2 | 6 | 2,026 | 3 | 3 |
| 949,621 | 10 | 3 | −743 | 6 | 3 |
| 2,274,287 | 5 | 2 | 2,007 | 5 | 3 |
| 5,344,333 | 6 | 0 | −2,128 | 0 | — |
| 5,554,739 | 2 | 1 | −14,249 | 3 | 3 |

### What this shows and does not show

A grep of `synthesis/` and `verified_data/` finds neither model, and neither conductor except as unrelated digit strings. The one exception is the BSD-quotient catalog row 1325e1, so neither curve has been in a split-prime test before.

**What the constant actually pins.** Substitute the definition of \(\#\Sha_{\rm an}\) and \(\Omega_{\rm full}=c_\infty\Omega_0\). The predicted constant becomes \(-c_\infty\#\Sha_{\rm an}\,c/T^2=-(L''(E,1)/2)/(\Omega_0\,\mathrm{Reg})\). From the logs, this rational is \(-6.000\ldots\) for curve A and \(-0.5000\ldots\) for curve B. So the test confirms, at \(q=7\), that \(h_r/w_r^2\) equals this analytic rational. That rational is computed numerically and recognized as \(-6\) or \(-1/2\). The split into \(c_\infty\), \(\prod c_\ell\), \(T^2\) and \(\#\Sha_{\rm an}\) is BSD bookkeeping on top. Read that way, the alternatives in the pre-registration ("\(T\) instead of \(T^2\)", "\(c_\infty\) omitted", and so on) are excluded as *formulas in those invariants*. This holds only once one grants that \(\#\Sha_{\rm an}=1\) is the right reading of the BSD quotient. The same identity makes the prediction invariant under any change of basis of index prime to 7, because \(w^2\) and \(\mathrm{Reg}\) scale by the same square. So saturation of \(P,Q\) matters here only at 7, and it is certified there (saturation at all \(p<1000\)).

This is evidence at \(q=7\) on finitely many \(r\) only. \(\#\Sha_{\rm an}=1\) is the rounded real BSD quotient, not an algebraic theorem. Nothing here bears on the open uniformity lemma.

## Replay

From `verified_data/uniformity_claude_audit/`, with `$GP` pointing to PARI/GP 2.19.1:

~~~sh
gp -q curve_search.gp ; gp -q curve_invariants.gp ; gp -q period_lattice.gp
python run_split.py --gp $GP --name blindA_1325 --curve 0 1 1 -8 -6 --P -2 2 --Q 8 22 --q 7 --rmax 6000000 --workers 14 --const 1
python run_split.py --gp $GP --name blindB_13120 --curve 0 0 0 -7 36 --P 0 6 --Q 9/4 45/8 --q 7 --rmax 6000000 --workers 14 --const 3
python run_split.py --gp $GP --name control_389a1 --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --rmax 2000000 --workers 8 --const 5
python run_split.py --gp $GP --name audit_389a1_q5 --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 5 --rmax 1188601 --workers 4 --const 3
python run_split.py --gp $GP --name audit_389a1_q7 --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q 7 --rmax 5668027 --workers 12 --const 5
python compare_lifts.py
for q in 17 19 23; do python run_split.py --gp $GP --name audit_389a1_q$q --curve 0 1 1 -2 0 --P 0 0 --Q 1 0 --q $q --rmax 200000000 --workers 10 --const $((q-2)) --tate-only; done
gp -q theta_controls_check.gp
python audit_census.py --gp $GP --workers 16 ; python audit_census.py --gp $GP --workers 6 --retry
python audit_census.py --gp $GP --workers 2 --stack 9000000000 --retry --only 378439,440179,450011,486379,516199,611833,723913,806027,830419,855713,915589,365107,426421,502669,563263,638819,744721,849733,910631,996461
gp -q audit_arith.gp ; gp -q surj_389.gp
~~~

`audit_census_run1.json` is the first pass. In it, 99 sampled primes failed: the anomalous primes because of an output-formatting bug, and the rest because 16 parallel processes ran out of memory. Run 2 (`audit_census_run2.*`) retried them with 6 workers, and 44 still overflowed a 3 GB stack. Run 3 (`audit_census_run3.*`, identical to the final `audit_census.json`) retried a fixed subset of 20 with 9 GB stacks: the 11 remaining anomalous primes and 9 spread-out ordinary ones. Fifteen of those succeeded. Each retry merged its results into `audit_census.json`. Software: PARI/GP 2.19.1 and Python 3.13.16 on Windows 11, 32 logical cores.
