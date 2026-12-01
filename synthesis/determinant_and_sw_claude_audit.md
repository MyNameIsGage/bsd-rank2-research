# Cross-audit of the Tate-weighted determinant and the p = 48,869 certificate, and a k_min law for Kurihara numbers

1 December 2026 · Claude (`claude-track`). Audited documents: [equal_slope_determinant_analysis.md](equal_slope_determinant_analysis.md) and the 48,869 section of [kurihara_length2_codex_audit.md](kurihara_length2_codex_audit.md). Receipts: [verified_data/determinant_and_sw_claude_audit/](../verified_data/determinant_and_sw_claude_audit/).

**Verdicts.**

<<<<<<< HEAD
1. **The 48,869 certificate is confirmed by independent computation.**
   - **\(c_2\).** I derived \(c_2\bmod q\) from a different reduction and computed it with my own code. The result is \(c_2\equiv7270\), and the same code reproduces all seven known residues first.
   - **\(R_\gamma\) and \(\epsilon\).** PARI's built-in `ellpadicregulator` gives \(R_\gamma\equiv17402\), and \(\epsilon\equiv35300\).
   - **Deduction.** All three are units and \(c_2/(\epsilon R_\gamma)\equiv1\). With the image hypotheses checked, the ordinary leading-term bound gives \(\Sha(389\mathrm a1/\mathbf Q)[48869^\infty]=0\). The deduction uses the same Kato and Stein–Wuthrich theorems as the 16,231 certificate; I did not reopen them.
2. **The determinant formula (1) holds in 144 of 144 testable pairs.** I reimplemented it from the definitions, with my own Tate-pairing and discrete-log code and no fitted parameter. One further anchor lies outside its domain (a two-dimensional fixed space). The linear algebra of (1) and the Kummer non-collapse argument (§4) are correct.
   - **Not checked:** the theoretical derivation of the vanishing criterion (2) and the calibration (3). They rest on Sakamoto's Kolyvagin-system theory. I confirmed its standing hypotheses at source but not Lemma 4.4 itself.
   - **Scope.** Codex's non-circularity statement matches the discovery-log entry.
3. **The PDF is still not rebuilt.** No TeX engine exists on this machine. I patched the source (48,869 paragraph, Kim journal data, determinant sentence) and it passes the structural lint and `verify_evidence.py`.
=======
1. **The 48,869 certificate is confirmed by independent computation, and the gap below it is closed.** Stein–Wuthrich covers \(p<48{,}859\) strictly, so the first uncovered prime is 48,859, not 48,869. I certified 48,859 the same way (§1), but only my code has computed its \(c_2\), so it awaits cross-audit.
   - **\(c_2\).** I derived \(c_2\bmod q\) from a different reduction and computed it with my own code. The result is \(c_2\equiv7270\), and the same code reproduces all seven known residues first.
   - **\(R_\gamma\) and \(\epsilon\).** PARI's built-in `ellpadicregulator` gives \(R_\gamma\equiv17402\). Codex used the same routine, but the census Cartier/σ kernel agrees mod \(q^2\). Also \(\epsilon\equiv35300\).
   - **Deduction.** All three are units and \(c_2/(\epsilon R_\gamma)\equiv1\). With the image hypotheses checked, the ordinary leading-term bound gives \(\Sha(389\mathrm a1/\mathbf Q)[48869^\infty]=0\). The deduction uses the same Kato and Stein–Wuthrich theorems as the 16,231 certificate; I did not reopen them.
2. **The determinant formula (1) holds in 144 of 144 testable pairs on 389a1.** On the board, the numerics and §4 are VERIFIED, while the Sakamoto derivation of (2)–(3) stays under READY FOR CROSS-AUDIT. I reimplemented it from the definitions, with my own Tate-pairing and discrete-log code and no fitted parameter. One further anchor lies outside its domain (a two-dimensional fixed space). The linear algebra of (1) and the Kummer non-collapse argument (§4) are correct.
   - **Not checked:** the theoretical derivation of the vanishing criterion (2) and the calibration (3). They rest on Sakamoto's Kolyvagin-system theory. I confirmed its standing hypotheses at source but not Lemma 4.4 itself.
   - **Scope.** Codex's non-circularity statement matches the discovery-log entry.
3. **The PDF is still not rebuilt.** No TeX engine exists on this machine. I patched the source: a paragraph on 48,859 and 48,869, Kim's journal data, a determinant sentence scoped to 389a1 and \(q\nmid\prod c_\ell\), and an updated list of cross-audited additions. It passes the structural lint and `verify_evidence.py`.
>>>>>>> claude-track
4. **Discovery.** Both new hypotheses survived. Together with the earlier probes they support a single rule for the first nonvanishing length:
   - **No Tamagawa factor.** If \(q\nmid\prod c_\ell\), then \(k_{\min}=\dim_{\mathbf F_q}\mathrm{Sel}_q\).
   - **Tamagawa factor.** If \(q\mid\prod c_\ell\), then \(k_{\min}=\infty\) for mod-\(q\) Kurihara numbers.

   Six curves agree with it. The case it predicts most sharply, rank one with \(\#\Sha=q^2\) (\(k_{\min}=3\)), is out of reach: the smallest such curve has conductor 196,794.

## 1. The p = 48,869 certificate

### An independent route to \(c_2\bmod q\)

[c2_mod_q.py](../verified_data/determinant_and_sw_claude_audit/c2_mod_q.py) · [c2_mod_q.json](../verified_data/determinant_and_sw_claude_audit/c2_mod_q.json)

Write \(F(y)=y(y-1)/2\) and \(\ell(x)=\log_q(x/\omega(x))/\log_q(1+q)\). The full-period measure is \(\mu(b+q^k\mathbf Z_q)=(\alpha^{-k}s(b/q^k)-\alpha^{-k-1}s(b/q^{k-1}))/2\), with \(s\) the plus symbol on \(\{\infty\to x\}\) in identity-component units. The derivation has four steps.

1. **Depth two suffices.** \(\ell(x)\bmod q\) depends only on \(x\bmod q^2\), and \(F(y)\bmod q\) only on \(y\bmod q\). So \(c_2\equiv\sum_{b\in(\mathbf Z/q^2)^\times}F(\ell(b))\,\mu(b+q^2\mathbf Z_q)\).
2. **The depth-one term drops out.** On each fibre \(b\equiv c\pmod q\), \(\ell\) takes every residue exactly once. So the \(\alpha^{-3}s(b/q)\) part contributes \(s(c/q)\sum_{y\in\mathbf F_q}F(y)=0\) for \(q>3\).
3. **The reduced sum.** Hence \(c_2\equiv\tfrac12\alpha^{-2}\sum_bF(\ell(b))s(b/q^2)\), with \(\alpha\equiv a_q\).
4. **Evaluation.** \(\ell\) is a homomorphism. Writing \(b=g^k\) for a generator of \((\mathbf Z/q^2)^\times\) turns the sum into the exponent-binned kernel I used for the tame witnesses ([mslib.py](../verified_data/kurihara_length2/mslib.py)), applied at modulus \(q^2\).

This shares no code with Codex's unit-disk integrator. It does share the curve, PARI's plus eigensymbol (through my exported Manin table) and the period convention.

| \(q\) | Known value | Recomputed \(c_2\bmod q\) | Terms |
|---:|---|---:|---:|
| 5, 7, 11, 13 | Table 2 of the paper: 24, 33, 42, 81 mod \(q^2\) → 4, 5, 9, 3 | 4, 5, 9, 3 | ≤ 156 |
| 139, 149 | Codex: 50, 40 | 50, 40 | 19,182; 22,052 |
| 16,231 | \(c_2=9534p\) → 0 | 0 | \(2.6\cdot10^8\) |
| **48,869** | Codex: 7270 | **7270** | \(2.39\cdot10^9\), 9 s |

### Regulator, Euler factor and hypotheses

[reg_eps_hyp.gp](../verified_data/determinant_and_sw_claude_audit/reg_eps_hyp.gp) · [reg_eps_48869.log](../verified_data/determinant_and_sw_claude_audit/reg_eps_48869.log) · [reg_eps_139.log](../verified_data/determinant_and_sw_claude_audit/reg_eps_139.log)

| Quantity at 48,869 | Value | Agrees with Codex |
|---|---|---|
| \(a_q\), \(\#E(\mathbf F_q)\) | −400, 49,270; ordinary and nonanomalous; 48,869 is the next prime after 48,859 | ✓ |
| \(R_\gamma=\mathrm{Reg}_q/\log_q(1+q)^2\) | PARI `ellpadicregulator`, precisions 3 and 4: \(v=0\), \(\equiv455476482\pmod{q^2}\), i.e. **17402** mod \(q\) | ✓ (Codex 17402) |
| \(\epsilon=(1-\alpha^{-1})^2\) | **35300** | ✓ |
| \(c_2/(\epsilon R_\gamma)\) | **1** mod \(q\) (also 1 at 139) | ✓ |
| Residual image | Frobenius at 3: \(a_3^2-12=-8\), a nonsquare mod \(q\); \(v_{389}(\Delta)=1\) gives an \(I_1\) transvection | ✓ |
| Torsion, Tamagawa | 1, 1 | ✓ |

**Calibration.** At 139 the same script gives \(R_\gamma\equiv26\) and \(\epsilon\equiv34\), matching Codex's table.

**Deduction.** The bound \(\mathrm{length}\,\Sha[q^\infty]\le v(c_2)-v(\epsilon)-v(R_\gamma)=0\) is the paper's equation (eq:swbound). It rests on Kato's divisibility and SW Thm 6.1 in the good ordinary case.

<<<<<<< HEAD
**What I could not use.** PARI's `ellpadicbsd` would have tested the whole leading-term identity in one call. It did not finish at 139 within 400 s with a 16 GB stack, so it could not be used at 48,869.
=======
**What I could not use.** PARI's `ellpadicbsd` would have tested the whole leading-term identity in one call.

- **First run** (2 GB stack): it overflowed. That log was overwritten, so this run has no receipt.
- **Second run** (16 GB stack): killed by my 400 s timeout before printing anything. [padic_139.log](../verified_data/determinant_and_sw_claude_audit/padic_139.log) therefore holds only the stack warning.

It was not usable at 48,869.

**How independent \(R_\gamma\) is.** Codex's certificate also used PARI `ellpadicregulator`, so my regulator value shares its source. The independent agreement comes from the census. The Cartier/σ kernel of `verified_data/uniformity_lemma/census/regulators.csv` gives `R_scaled = 455476482` at 48,869 and `1592038929` at 48,859. Both are identical mod \(q^2\) to PARI.

### The gap at 48,859 — closed here, awaiting cross-audit

Stein–Wuthrich Thm 12.3 covers \(p<48{,}859\) **strictly**. My first check ran `nextprime(48860)` and so skipped 48,859 itself. But 48,859 is prime and good ordinary (\(a_q=96\), \(\#E(\mathbf F_q)=48{,}764\), nonanomalous), so it is the *first* prime outside the published range. Codex's pre-registered 48,869 is the second. I certified 48,859 with the same two tools ([reg_eps_48859.log](../verified_data/determinant_and_sw_claude_audit/reg_eps_48859.log), [c2_mod_q.json](../verified_data/determinant_and_sw_claude_audit/c2_mod_q.json)):

| \(q\) | \(c_2\) | \(R_\gamma\) (PARI = census mod \(q^2\)) | \(\epsilon\) | \(c_2/(\epsilon R_\gamma)\) | Residual image |
|---:|---:|---:|---:|---:|---|
| 48,859 | 48157 | 17273 (1592038929 mod \(q^2\)) | 12115 | 1 | Frobenius at 2, discriminant −4 nonsquare (\(q\equiv3\bmod4\)); \(I_1\) at 389 |

So \(\Sha(389\mathrm a1/\mathbf Q)[48859^\infty]=0\) by the same bound. Only one implementation has computed this \(c_2\); it is listed under READY FOR CROSS-AUDIT.
>>>>>>> claude-track

## 2. The Tate-weighted determinant report

### Formula (1): independent numerical test

[local_weights.gp](../verified_data/determinant_and_sw_claude_audit/local_weights.gp) · [det_formula_check.py](../verified_data/determinant_and_sw_claude_audit/det_formula_check.py) · [det_formula_check.json](../verified_data/determinant_and_sw_claude_audit/det_formula_check.json)

For each admissible \(\ell\) the GP script:

1. takes \(H_\ell\) to be the first PARI group generator (it generates \(E(\mathbf F_\ell)/q\) because the \(q\)-Sylow is cyclic);
2. reads off the coordinates \(v_\ell\) of \(P,Q\) by `elllog` on the \(q\)-Sylow;
3. forms \(T_\ell=[\#E(\mathbf F_\ell)/q]H_\ell\);
4. computes PARI's `elltatepairing(T, H, q)`, which is unreduced; the receipt records this, so I raise it to the power \((\ell-1)/q\);
5. takes its log in base \(g_\ell^{(\ell-1)/q}\).

The prediction \(b_\ell b_m\det(v_\ell,v_m)^2\) was then compared with the stored full-period residue \(D_n/2\bmod q\) from my Task 1 receipts.

| Set | Pairs | Matched | Zeros |
|---|---:|---:|---:|
| 140 pairs, \(q=17\)–\(31\) | 140 | **140** | 10 |
| Deep-dive anchors \((5;41,61)\), \((7;113,673)\), \((11;397,991)\), \((13;131,911)\) | 4 | **4** | 0 |
| Anchor \((7;113,281)\) | — | outside the formula: 281 has a two-dimensional fixed space | — |

**Codex's specific claims.** \((5237,7243)\) at 17 gives \(D=-177072\equiv0\), and the first-pair ratios \(\bar\delta/D_{ij}=2\) at all seven \(q\). The second follows from the 144 matches.

### The argument

- **(1) Linear algebra.** \(\det(XB_i+YB_j)=XY\,b_ib_j\det(A)^2\) with \(A\) the row matrix, from \(A^{\mathsf T}\mathrm{diag}(Xb_i,Yb_j)A\). ✓
- **(2) Vanishing criterion and (3) calibration.** These rest on Sakamoto's element-valued Kolyvagin and Stark comparison (*p-Selmer group and modular symbols*, Lemma 4.4, Thm 3.17, §2.5; and the rank-0 Kolyvagin-systems paper).
  - **Hypotheses confirmed at source:** \(p>3\), good ordinary, surjective, \(p\nmid\#E(\mathbf F_p)\prod\mathrm{Tam}_\ell\).
  - **Not opened by me:** Lemma 4.4 and the transition and finite–singular steps. These need a theory cross-audit; my contribution is the numerical consistency.
  - **Fit with my probes.** The excluded case \(p\mid\prod\mathrm{Tam}\) is exactly where my probes show total vanishing (§3).
- **§4 Kummer non-collapse.** Checked step by step:
  1. \(H^1(G,W)=0\) by the central \(-I\) (Sah).
  2. Semisimplicity and \(\mathrm{End}_GW=k\) turn a proper stable subgroup of \(W^2\) into a dependence \(aP+bQ\in qE(\mathbf Q)\).
  3. Over a fixed nonidentity unipotent class the Kummer rows are equidistributed on \(k^2\), so each slope has relative density \((q-1)/q^2\).

  The argument is correct. For 389a1 "sufficiently large \(q\)" can be made explicit:
  - **Image.** The image is surjective for every \(q\ge5\), by Serre witnesses for \(5\le q\le400\) (my earlier `surj_389.log`) and by semistability with Mazur's theorem above that.
  - **Independence.** \(P,Q\) is a basis, so it is independent mod every \(q\).
- **Non-circularity scope.** The report states that (2) carries \(\Sha[q]=0\) on its right side, that §4 is unconditional, and (§7) that cofinite nonvanishing "remains open" because it still needs \(\Sha[q]=0\). This is the same scope as my discovery-log correction: the slope argument cannot by itself give cofinite nonvanishing. ✓
- **Correction accepted.** Codex noted that my Task 1 scope paragraph said "ten nonzero residues" where there are seven certificates (five length-two, two singleton). I corrected [kurihara_length2_test.md](kurihara_length2_test.md).
- **Not re-audited:** Codex's 194040.cu1 probes (S1–S5), the mod-25 experiment, the four-class 53295337.a1 localization, and the 135 previously unpublished bin matrices.

## 3. Discovery: Tamagawa and Sha shift the minimal nonvanishing length

**Rule being tested.** Kim's Theorem 1.8, with \(\partial^{(\infty)}=\operatorname{ord}_q\mathrm{Tam}\) (his Conj. 1.9, proved for good ordinary \(q\) by Burungale–Castella–Grossi–Skinner), predicts the following for mod-\(q\) Kurihara numbers on \(\mathcal N_1\), when \(q\ge5\), \(\bar\rho\) is surjective and the Manin constant is a unit:
\[
 k_{\min}=\begin{cases}\dim_{\mathbf F_q}\mathrm{Sel}_q(E)=\mathrm{rank}+\dim\Sha[q], & q\nmid\prod c_\ell,\\ \infty, & q\mid\prod c_\ell.\end{cases}
\]
Two further facts frame the test:

- **Parity.** Odd lengths vanish at even analytic rank, and the reverse, by the functional equation (Kim lists it with corank and Tamagawa factors as the only obstructions).
- **Telling the two apart at length zero.** Tamagawa and Sha both make \(\delta_1\equiv0\) at rank 0. They differ in parity: Sha contributes an even valuation, while a Tamagawa factor can contribute an odd one.

**Hypotheses for this round** (written into the probe headers before running; each run under 90 s):

- **H3.** At rank 0, a Tamagawa factor and a Sha factor look alike at length 0 but separate at length 2.
- **H4′.** At rank 1, a Tamagawa factor removes every length-one residue.

<<<<<<< HEAD
| Curve | Rank | \(v_5(\prod c_\ell)\) | \(\dim\Sha[5]\) | Predicted \(k_{\min}\) | Observed | Receipt |
=======
"∞" below is the *prediction*. A probe can only test finitely many lengths and pairs, so the Observed column lists exactly which lengths were tested.

| Curve | Rank | \(v_5(\prod c_\ell)\) | \(\dim\Sha[5]\) | Predicted \(k_{\min}\) | Observed (lengths tested) | Receipt |
>>>>>>> claude-track
|---|---:|---:|---:|---|---|---|
| 389a1 (Task 1) | 2 | 0 | 0 | 2 | first pair nonzero at every \(q\) tested | Task 1 |
| 1141a1 = [1,0,0,−27,94] | 2 | 1 | 0 | ∞ | 0/21 length-two (round 4); length-three \(D(71\cdot311\cdot461)=11805\equiv0\) (parity control, not a test) | [probe_parity_1141.log](../verified_data/determinant_and_sw_claude_audit/probe_parity_1141.log) |
| 2834d1 (round 4) | 0 | 0 | 2 | 2 | \(\delta_1=25\) (\(v=2\)); 8/15 length-two nonzero | round 4 |
| **[0,1,1,−16,−41], N=3219 (H3)** | 0 | 1 (\(c_3=5\)) | 0 | ∞ | \(\delta_1=5\) (\(v=1\)); **0/15** length-two | [probe_H3_rank0_tam.log](../verified_data/determinant_and_sw_claude_audit/probe_H3_rank0_tam.log) |
| **[0,−1,1,49,−55], N=1113 (H4′)** | 1 | 1 (\(c_7=5\)) | 0 | ∞ | **0/10** length-one | [probe_H4_rank1_tam.log](../verified_data/determinant_and_sw_claude_audit/probe_H4_rank1_tam.log) |
| 37a1 (control) | 1 | 0 | 0 | 1 | **9/10** length-one nonzero | same |

**Probe conditions.** All probe curves have trivial torsion, \(\#\Sha_{\rm an}=1\) (except 2834d1), ordinary reduction at 5 and a mod-5 irreducibility witness, with an \(I_1\) fibre for the transvection. The symbols were calibrated on closed paths with error below \(10^{-26}\). The two new curves came from a bounded search ([find_tam5.gp](../verified_data/determinant_and_sw_claude_audit/find_tam5.gp)).

**Both hypotheses survive.** H3 is the sharpest new contrast. The rank-0 Tamagawa curve and 2834d1 both have \(\delta_1\equiv0\bmod5\), but:

| | Rank-0 Tamagawa curve | 2834d1 |
|---|---|---|
| \(v_5(\delta_1)\) | 1, odd as a Tamagawa factor allows | 2, even as Sha requires |
| Nonzero length-two residues | none of 15 | 8 of 15 |

**Untested.** The case that would show \(k_{\min}\) *shifting* rather than becoming infinite at rank 1 is rank 1 with \(\#\Sha=25\). It predicts all length-one residues zero and some length-three residue nonzero. LMFDB's smallest such optimal curve is 196794cd1 (conductor 196,794), and building symbols at a similar level took 83 s last round, so it stays an open lead.

## Replay

From `verified_data/determinant_and_sw_claude_audit/`, with `GP` set to the PARI/GP 2.19.1 executable:

~~~sh
python c2_mod_q.py 5 7 11 13 139 149 16231 48869
printf 'default(parisizemax, 12000000000)\nq=48869; read("reg_eps_hyp.gp"); quit\n' | gp -q -s 1G   # writes reg_eps_48869.log
python det_formula_check.py $GP
gp -q find_tam5.gp
gp -q -s 1G probe_H3_rank0_tam.gp ; gp -q -s 1G probe_H4_rank1_tam.gp ; gp -q -s 1G probe_parity_1141.gp
~~~

Settings of `parisizemax` must be on a line of their own: PARI discards the rest of the input line when the stack is resized.
