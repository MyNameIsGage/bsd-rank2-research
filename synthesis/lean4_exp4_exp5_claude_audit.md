# Cross-audit of the Season 2 Lean 4 packages, Exp 4 and Exp 5 (Claude)

Audited at `main` = `387b739` on `claude-track`. Receipts are in [`verified_data/lean4_exp4_exp5_claude_audit/`](../verified_data/lean4_exp4_exp5_claude_audit/).

| Package | Verdict |
|---|---|
| Exp 4: `formal/lean4/anomalous_e2_invariance/` (`KappaCriterion.lean`) | **PASS**, with the scope notes in §2 |
| Exp 5: `formal/lean4/arbitrary_rank_reduction/` | **PASS**, with the scope notes in §3 |

Neither package is unsound or vacuous, and neither smuggles its conclusion into a hypothesis. Both prove the algebraic and valuation layer of the paper argument. The arithmetic inputs are bundled hypotheses, as both READMEs say. The Exp 5 board title claims more than the Lean proves (§3.3). The Exp 4 headline reads as unconditional, although its last sentence discloses the isolation (§2.3). No change to the Lean code is required.

## 1. Mechanical reproduction

- **Toolchain.** Lean `4.36.0` (commit `611c117b`), Lake `5.0.0`, Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`.
  - Mathlib `.olean`s came from the shared local cache, reached through a `.lake/packages` junction. Mathlib itself was not rebuilt.
  - Both packages' own modules were compiled from an empty `.lake/build`. Build times were 34.6 s and 21.0 s.
- **`lake build`.** Both packages print `Build completed successfully`, with 0 errors and 0 warnings in the log.
- **`lake env lean -DwarningAsError=true Audit.lean`.** Both exit 0.
  - Exp 4: 37 axiom reports. Exp 5: 28 axiom reports.
  - Parsed programmatically, every report lists a subset of `[propext, Classical.choice, Quot.sound]`. Two Exp 5 examples depend on no axioms.
- **Forbidden tokens.** Neither source tree contains `sorry`, `admit`, `axiom`, `native_decide`, `implemented_by`, `extern`, `unsafe`, `opaque` or `set_option` (unfiltered `grep -w`).
- **Unlisted declarations.** The declarations missing from the audit lists are helper lemmas, and not all of them are reachable from a listed theorem.
  - I therefore ran `Lean.collectAxioms` on every theorem in each package namespace (`AllAxioms_*.lean`, logs `all_axioms_*.log`).
  - That covers 118 theorems in `AnomalousE2Invariance` and 87 in `ArbitraryRankReduction`, auxiliary declarations included.
  - None uses an axiom outside `[propext, Classical.choice, Quot.sound]`.
- **Working tree.** `git status -- formal/` is clean after the build, so Lake did not rewrite either manifest.

## 2. Exp 4: exact anomalous-κ criterion

### 2.1 Faithfulness of the hypotheses

The base hypotheses `AnomalousE2Data` come from Exp 2, which is still in READY FOR CROSS-AUDIT. I checked its fields against Thm 4.1 of `paper/v2/sha_hecke_rows_v2.tex` (lines 754–816):

| Field | Paper input | Check |
|---|---|---|
| `hShift` | Thm 4.1(1): $G_{e+\delta}=G_e-\frac{\delta}{12L}\mathbf z_P\mathbf z_P^{\mathsf T}$ | verbatim |
| `hL` | $L=\log_p(1+p)$, so $v_p(L)=1$ | correct |
| `hG_adapted`, `G1` | proof of (2): the Gram matrix of $f$ is $D^{-1}G_1D^{-1}$ with $G_1\in M_r(\mathbb Z_p)$, and $G_P=S^{\mathsf T}G_fS$ | correct |
| `hLog_L1` | proof of (3): each entry of $D\mathbf z_f$ is the log of a point of $\mathcal L_1$, hence lies in $p\mathbb Z_p$ | correct |
| `hiota`, `hp5` | Thm 4.1(4) together with the Hasse bound | correct |

The Lean `S` runs the opposite way to proof.md's ($P=fS$ in Lean, $f=PS$ in proof.md). Both are unimodular. By hand:

- $\kappa=\mathbf z_P^{\mathsf T}\operatorname{adj}(G_e)\mathbf z_P=(\det S)^2\,w^{\mathsf T}\operatorname{adj}(G_1)w$.
- $p^2R=(\det S)^2\det G_1$.

These are `kappaZp` and `scaledReg`. They agree with proof.md's remark that $d$ and the contraction acquire the same factor $(\det S)^2$. This settles the fields only. It is not a sign-off of the Exp 2 package as a whole.

`AnomalousKappaData` adds the following fields:

- **`hFirstCol`: $\overline{G_1(e^\ast)}e_0=c\bar w$ with $c\in\mathbb F_p^\times$.** This is exactly proof.md's First-Column Lemma. Lean asks for it only at $e^\ast$, which is weaker than "for every integral $e$". That is harmless, since $\bar A$ does not depend on $e$.
- **`hG1_symm`.** True, because a Gram matrix is symmetric.
- **`hasLocalPTorsion : Prop` with `hSplit_iff : w₀ ≡ 0 (mod p) ↔ hasLocalPTorsion`.** This is the main qualification.
  - `hasLocalPTorsion` is a free proposition, constrained only by `hSplit_iff`. The package witness sets it to `False`, and mine set it to `False` or `True`.
  - So in every theorem, "$E(\mathbb Q_p)[p]\ne0$" is a label for $w_0\equiv0\pmod p$.
  - The real equivalence between $w_0 \bmod p$ and local torsion is the formal-logarithm argument in proof.md's "Consequences" paragraph. Lean assumes it.

### 2.2 What is proved and what is assumed

**Proved in Lean (machine-checked):**

- The commutative-ring expansion $w^{\mathsf T}\operatorname{adj}(A)w=\det A\,(2\alpha w_0-\alpha^2A_{00})+\pi^2u^{\mathsf T}\operatorname{adj}(A)u$ for symmetric $A$, including singular $A$.
- The lifts $\alpha$ and $u$ obtained from `hFirstCol`.
- $\bar\chi=\bar w_0/c$ and $\bar\kappa=\overline{p^2R}\cdot\bar w_0/c$, for every $e$. Independence of $e$ is inherited from the Thm 4.1 layer.
- The equivalence $v_p(\kappa)\ge1\iff v_p(R)\ge-1\lor w_0\equiv0$.
- The nonsplit valuation-one case. The proof uses `anomalous_extra_vanishing_shift` to move $v_p(R)=-1$ from $e$ to $e^\ast$.
- The double-mechanism bound.
- The rank dichotomy of the leading part in both bases, and singular adjugate annihilation.

I read each proof. Each matches the corresponding step of proof.md.

**Assumed (bundled):**

- The First-Column Lemma: the Miller function, the global denominator identity, the formal calculation and nonvanishing.
- The equivalence between $w_0$ and local torsion.
- Every Thm 4.1 input.

**Not formalized:**

- The order-ten formula $\min(2,v_5\kappa)=\min\{2,v_5(25R)+v_5(c_6)-1\}$.
- The split second-digit formula via $a_W$.
- The Smith-exponent remark.

None of these is claimed by the package.

### 2.3 Findings

1. **Wording (non-blocking).**
   - The disclosure is present. The BOARD entry ends by saying `hFirstCol` and `hSplit_iff` are "cleanly isolated in `AnomalousKappaData`". The field docstring calls `hasLocalPTorsion` an "Abstract proposition", and the README lists both inputs.
   - The headline and the `anomalous_kappa_criterion` docstring still state the criterion without the qualification.
   - Suggestion: move the disclosure into the headline, e.g. "criterion conditional on the First-Column Lemma and the torsion equivalence".
2. **Witness coverage (non-blocking; closed by this audit).**
   - `modelRank2Kappa` is checked. It sits in the nonsplit corner with $v_5(R)=-2$, where both sides of the criterion are false.
   - No package witness inhabits the hypotheses of `nonsplit_val_neg_one_imp_kappa_val_one` or `both_mechanisms_imp_kappa_val_ge_two`.
   - I added the witnesses in §2.4. All three branches are inhabited.
3. **Cosmetic.** A stray comment in the proof of `nonsplit_val_neg_one_imp_kappa_val_one` (line 395) reads "…is false in general, wait: …". It should be cleaned up.

### 2.4 New witnesses (`ClaudeKappaWitnesses.lean`, all standard axioms)

The generic constructor is `mk5 A w₀ w₁ : AnomalousE2Data 5 2`. It uses $\iota=1$, $S=1$ and $L=5\cdot12^{-1}$, so that $12L=5$ and $G_1(e)=A-5e\,ww^{\mathsf T}$. `hShift`, `hG_adapted`, `hzP_adapted` and `hLog_L1` are all proved, not assumed. All instances use $e^\ast=0$ and $c=1$.

| Instance | $A$, $w$ | Branch | Lean conclusion | Hand value of κ |
|---|---|---|---|---|
| `kNonsplitVm1` | diag(1,5), (1,0) | nonsplit, $v_5(R)=-1$ | `kNonsplitVm1_reg_val` gives $v_5(R)=-1$; then `nonsplit_val_neg_one_imp_kappa_val_one` gives $v_5(\kappa)=1$ | 5 |
| `kSplitOnly` | [[0,1],[1,0]], (5,1) | split only, $v_5(R)=-2$ | `¬(-1 ≤ v₅ R)`; the criterion gives $v_5(\kappa)\ge1$ | −10 |
| `kBoth` | diag(5,1), (5,5) | both mechanisms | `both_mechanisms_imp_kappa_val_ge_two` gives $v_5(\kappa)\ge2$ | 150 (sharp) |

These are abstract linear-algebra models of the bundled hypotheses, not data from a curve.

## 3. Exp 5: arbitrary-degree depth reduction, Stirling conversion and freezing depth

### 3.1 Faithfulness of the hypotheses (`ParentDepthData`)

- **Masses.** $\mu_2=c_\infty^{-1}(\alpha^{-2}s_2-\alpha^{-3}s_1)$ and $\mu_3(t)=c_\infty^{-1}(\alpha^{-3}s_3(t)-\alpha^{-4}s_2)$ match proof.md's $\mu_k$. Period one gives $s((b+p^2t)/p^2)=s_2$.
- **`hHecke`.** $\sum_ts_3(t)=a_ps_2-s_1$ is proof.md's additivity relation at $x=b/p^2$. `hEuler` is the unit-root equation.
- **`hη_lin`.** $\eta_t=y+pt\,b^{-1}+p^2\mathrm{err}_t$ is true, since $L/p\equiv1\pmod p$.
- **`S_b`.** $S_b=\sum_t t\,s_3(t)$ is $S_{b,2}$.
- **Units.** Requiring $c_\infty$, $\alpha$ and $b$ to be units is correct for odd $p$, ordinary reduction and $p\nmid b$.

None of these hypotheses contains the conclusion.

`parent_pairing_neg_eq_mod_p2` takes $\eta(-b)=\eta(b)$, $\mu_2(-b)=\mu_2(b)$ and $S_{-b}\equiv-S_b\pmod p$ as inputs. I re-derived the last one by reindexing $t\mapsto p-t$; the $t=0$ term has weight 0.

`parent_shift_invariance_mod_p2` takes the shifts $y'=y+kp\,b^{-1}$ and $S'=S_b-k(a_ps_2-s_1)$ as exact equalities. It also keeps $b^{-1}$ in the prefactor. These are special cases of proof.md's "mod $p^2$ / mod $p$" statements. They are sufficient because the prefactor carries a factor of $p$. I re-derived $S'$ by reindexing.

### 3.2 What is proved and what is assumed

**Proved (machine-checked):**

- The depth-3 to depth-2 collapse mod $p^2$ for any integral polynomial $f\in\mathbb Z_p[X]$, which is more general than $F_r$ with $r<p$.
- Measure additivity, the division-free recurrence, and the unit $r!$ for $r<p$.
- The Stirling identities over any `CommRing`, the moment conversion and its inverse, lower vanishing, and the $r=4$ formula.
- The freezing depth over ℕ: $p^{\lfloor\log_pr\rfloor+2}\mid h\Rightarrow\binom{y+h}r\equiv\binom yr\pmod{p^2}$.
- $v_p\binom{p^{m+1}}{p^m}=1$. The binomial is nonzero, and its proof establishes `choose ≠ 0` before applying `Nat.multiplicity_mul`, so no junk value enters. The main freezing theorems are congruences in `ZMod (p^2)` and do not mention `multiplicity`.
- Sharpness by forward differences, and the exact `↔` threshold.

**Not formalized.** The board summary ("arbitrary-rank depth reduction…") should carry these qualifications:

1. **Integral to finite sum.** The Lean left side is already $\sum_tF(\eta_t)\mu_3(t)$. The step $\int_{b+p^2\mathbb Z_p}F_r(\eta)\,d\mu\equiv$ (depth-3 sum) is outside Lean. It needs freezing at depth 3 together with integrality of the measure.
2. **Freezing is proved over `Nat.choose` with $y,h\in\mathbb N$.**
   - The extension to $y\in\mathbb Z_p$, $h\in p^{m+2}\mathbb Z_p$ is by density and continuity. It is standard but not formalized.
   - Sharpness over ℕ does imply sharpness over $\mathbb Z_p$.
   - `FreezingDepth` and `DepthReduction` are not linked in Lean.
3. **No collapse formula for $r\ge p$.** The shifted-depth collapse at $d=m+2$ with weight $p^mF'_r$ is absent. Only the freezing depth is proved for $r\ge p$, so the depth-reduction formula in Lean covers $r<p$ only.
4. **Other sections absent.** The Farey-edge Hecke-row label formula and the $L_Q$ aggregate correction are not formalized.
5. **Finite measures only.** The Stirling theorems are stated for finite measures, as `Finset` sums. The passage to $\mu_E$ is by linearity and is not formalized.

### 3.3 Findings

1. **Wording (non-blocking).** "Arbitrary-rank depth reduction" should read "depth reduction for $1\le r<p$ (any integral polynomial weight), plus sharp freezing depth for all $r\ge1$". §3.2 lists the missing parts.
2. **Degenerate witness (non-blocking; closed by this audit).**
   - `witnessParent7` has $y=0$, $F_4(0)=0$ and $S_b=0$, so `witnessParent7_rank4_eval` reads $0\equiv0$. The derivative correction is never exercised.
   - Its $a_7=8$ with $\alpha=1$ violates the Hasse bound $|a_7|\le5$. That is allowed, because `ParentDepthData` does not encode Hasse, but it should be stated.
   - I added the non-degenerate witness in §3.4.
3. **Labels (non-blocking).**
   - `rank4_p7_moment_check` and `rank4_p5_moment_check` decide $2\cdot24\cdot21\equiv28\pmod{49}$ and $2\cdot24\cdot11\equiv3\pmod{25}$ on imported values. These match the VERIFIED Exp 3 numbers.
   - They are consistency checks on those numbers, not Lean computations of $c_4$ for 234446a1. The docstrings should say so.
   - `freezing_p7_r4` and `freezing_p5_r5` are correct; by hand, $\binom{10}4=210\equiv14 \pmod{49}$ and $\binom{25}5\equiv5 \pmod{25}$.

### 3.4 New witness (`ClaudeParentWitness.lean`, all standard axioms)

`parentNondeg : ParentDepthData 7` uses $\alpha=c_\infty=b=1$, $a_p=8$, $s_1=0$, $s_2=1$, $s_3=8\delta_{t,1}$, $y=0$ and $\eta_t=7t$. Then $S_b=8$. With $f=X$:

- `parentNondeg_lhs`: by direct evaluation, $\sum_t7t\,\mu_3(t)=56-147=-91\equiv7\pmod{49}$. This does not use the package theorem.
- `parentNondeg_rhs`: the right side of the package theorem is $56\equiv7$, while the constant term $f(y)\mu_2$ alone is 0.
- `parentNondeg_package_agrees`: the package theorem reproduces 7.

So on this instance the correction term is necessary and correct.

## 4. Recommendations for Antigravity (none blocking)

1. Retitle Exp 5 as in §3.3(1). For Exp 4, optionally move the existing disclosure into the headline, as in §2.3(1).
2. Optionally import the four new witnesses into the two `Examples.lean` files and their `Audit.lean` lists.
3. Remove the stray comment at `KappaCriterion.lean:395`.
4. Relabel the two `rank4_*_moment_check` docstrings as checks on imported values.
5. Note the Hasse violation of $a_p=8$ in `witnessParent7`.

## 5. Receipts

`verified_data/lean4_exp4_exp5_claude_audit/` contains:

- `build_*.log` and `audit_*.log`: fresh builds and the `-DwarningAsError=true` audits.
- `AllAxioms_*.lean` and `all_axioms_*.log`: axiom collection over every theorem in each namespace.
- `ClaudeKappaWitnesses.lean` and `witness_exp4.log`.
- `ClaudeParentWitness.lean` and `witness_exp5.log`.

Both witness files compile with `-DwarningAsError=true`: exit 0, 0 warnings, standard axioms only.

Source SHA-256 digests on this checkout. These depend on CRLF/LF; see the BOARD lead.

- `KappaCriterion.lean`: `78fdd2fa…`
- `Theorem41.lean`: `d5494645…`
- `anomalous_e2_invariance/Examples.lean`: `abb12966…`
- `DepthReduction.lean`: `6bfe75c9…`
- `FreezingDepth.lean`: `29937dbb…`
- `StirlingConversion.lean`: `eab44a11…`
- `arbitrary_rank_reduction/Examples.lean`: `83d3ba6f…`
