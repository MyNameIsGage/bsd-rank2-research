# Lean 4 Formalization of Theorem C (Theorem 4.1) & the Anomalous-$\kappa$ Criterion

Machine-checked Lean 4 + Mathlib formalization of the linear-algebraic, $p$-adic valuation, and Hasse-index core of **Theorem 4.1 (Theorem C: Anomalous $E_2$-Invariance)** from `paper/v2/sha_hecke_rows_v2.tex` together with the **Exact Anomalous-$\kappa$ Criterion** from `experiments/anomalous_kappa_anomaly/proof.md` (cross-audited in `synthesis/kappa_anomaly_audit.md`) for arbitrary rank $r \ge 1$ and lattice index $[\mathcal{L} : \mathcal{L}_1] = p^\iota$ ($\iota \in \{0, 1\}$).

- **Toolchain:** Lean `4.36.0` (`leanprover/lean4:v4.36.0`) and Mathlib commit `fc4f59e5` (identical to `RankTwoBSD/`).
- **Status:** Clean build with **0 errors**, **0 warnings**, **0 `sorry`s**, and **0 custom axioms** (all 66 audited theorems depend solely on subsets of `[propext, Classical.choice, Quot.sound]`).

[Experiment 10 audit](../../../synthesis/exp10_lean_codex_audit.md) · The 66 selections include 22 theorems from `FirstColumnLemma.lean`, four of them in `LocalProPGroup`. The group is an abstract additive extension. Curve notation below gives the intended interpretation. Realizing the fields on a curve, computing division polynomials, verifying PARI/GP runs and establishing Iwasawa Main Conjecture inputs are outside this Lean package. In particular, `FirstColumnInputs` takes the two units and the logarithm expansion as data.

## Build & Verify

```sh
cd formal/lean4/anomalous_e2_invariance
lake exe cache get        # skip if .lake/packages already points to a local Mathlib cache
lake build
lake env lean -DwarningAsError=true Audit.lean
```

## Module Layout

| File | Contents |
|---|---|
| [`AnomalousE2Invariance/MatrixDetLemma.lean`](AnomalousE2Invariance/MatrixDetLemma.lean) | Commutative-ring Matrix Determinant Lemma (`det_add_vecMulVec`, `det_sub_smul_vecMulVec`), rank-one shift invariance of $\kappa$ (`quadForm_adjugate_sub_smul_vecMulVec`), congruence identity (`quadForm_adjugate_congr`), and two-sided inverse adjugate formula (`adjugate_inv_mul_mul_inv`). Holds over any `CommRing R` and finite index type `n` with no invertibility or characteristic assumptions. |
| [`AnomalousE2Invariance/PadicValuations.lean`](AnomalousE2Invariance/PadicValuations.lean) | Equivalence of $x \in p^k \mathbb{Z}_p$, $\|x\| \le p^{-k}$, and $k \le v_p(x)$ in `WithTop ℤ`; proof that $12 \in \mathbb{Z}_p^\times$ for prime $p \ge 5$ (`isUnit_twelve_padicInt`); shift scalar valuation $\delta/(12L) \in p^{k-1}\mathbb{Z}_p$ (`div_twelve_mul_L_inPowZp`); and `ZMod p` / `ZMod (p^n)` residue congruence helpers. |
| [`AnomalousE2Invariance/Theorem41.lean`](AnomalousE2Invariance/Theorem41.lean) | Bundled arithmetic-input structure `AnomalousE2Data p r` and full proofs of Theorem 4.1(1)–(4), both anomalous ($\iota=1$) and non-anomalous ($\iota=0$) corollaries, Remark 4.2(b) leading-part rank $\le 1$, and the exact criterion $v_p(\kappa)\ge 1 \iff w^{\mathsf T}\operatorname{adj}(G_1(e))w \equiv 0 \pmod p$. |
| [`AnomalousE2Invariance/KappaCriterion.lean`](AnomalousE2Invariance/KappaCriterion.lean) | Pure commutative-ring first-column expansion (`quadForm_adjugate_of_first_col_approx`), bundled `AnomalousKappaData p r` interface, and full proofs of $v_p(\kappa)\ge 1 \iff v_p(R_\gamma)\ge -1 \lor E(\mathbb{Q}_p)[p]\ne 0$, exact $v_p(\kappa)=1$ in the nonsplit $v_p(R_\gamma)=-1$ case, $v_p(\kappa)\ge 2$ when both mechanisms occur, leading-part rank dichotomy, and singular adjugate annihilation. |
| [`AnomalousE2Invariance/FirstColumnLemma.lean`](AnomalousE2Invariance/FirstColumnLemma.lean) | **Season 2 Experiment 10:** Proves both structural hypotheses previously assumed in `AnomalousKappaData` — (1) Miller power-series & char-$p$ log-derivative invariance (`coeff_one_pow_charP`, `charP_dlog_mul_pow_p`, `miller_product_coeff_one`, `isUnit_coeff_zero_one_of_miller_reduction`, `unit_series_neg_quot_mod_sq`, `padicInt_unit_series_ratio_mod_p2`), (2) concrete group-theoretic local $p$-torsion equivalence `HasLocalPTorsion G p ↔ toZMod (logDivP (p • U)) = 0` on `LocalProPGroup p`, and (3) algebraic proof of the First-Column Lemma (`FirstColumnInputs.first_column_lemma`) and local-torsion equivalence (`split_iff_local_p_torsion`), wired into self-contained `FirstColumnInputs.anomalous_kappa_criterion` and all 5 companion corollaries. |
| [`AnomalousE2Invariance/Examples.lean`](AnomalousE2Invariance/Examples.lean) | Non-vacuity witnesses `modelRank2Anomalous`, `modelRank2Kappa`, concrete `LocalProPGroup 5` realizations (`nonsplitProP5`, `splitProP5`), four self-contained `FirstColumnInputs 5 2` branch witnesses covering all four Theorem C regimes (`branch1Neither`, `branch2PureReg`, `branch3PureTorsion`, `branch4Both`), a concrete Miller-product lift check (`miller_reduction_example_p5`), and the boundary Hasse check at $p = 5, m = 10$ (`boundary_p5_m10_index`). |
| [`Audit.lean`](Audit.lean) | Rechecks 66 selected theorem signatures across the package and five additional declarations and prints transitive axiom lists (`-DwarningAsError=true`). |

## Mapping to Theorem 4.1 (`paper/v2/sha_hecke_rows_v2.tex`)

| Paper statement | Lean declaration |
|---|---|
| **Thm 4.1(1a):** $R(e + \delta) = R(e) - \frac{\delta}{12L}\kappa(e)$ | `AnomalousE2Data.reg_add_eq` |
| **Thm 4.1(1b):** $\kappa = \mathbf{z}_P^{\mathsf T}\operatorname{adj}(G_e)\mathbf{z}_P$ is independent of $e$ | `AnomalousE2Data.kappa_const` |
| **Thm 4.1(2):** $p^{2\iota} G_e$ has entries in $\mathbb{Z}_p$, and $v_p(R(e)) \ge -2\iota$ | `AnomalousE2Data.gram_scaled_eq_map`, `gram_scaled_integral`, `reg_addValuation_ge`, `reg_valuation_ge` |
| **Thm 4.1(3):** $\kappa \in p^{2-2\iota}\mathbb{Z}_p$ and $R(e+\delta)-R(e) \in p^{v_p(\delta)+1-2\iota}\mathbb{Z}_p$ | `AnomalousE2Data.kappa_eq_pow_mul_zp`, `kappa_mem_pow_zp`, `reg_shift_mem_pow_zp`, `reg_shift_addValuation_ge` |
| **Thm 4.1(4) core:** Hasse bound $(m-(p+1))^2 \le 4p$ ($p \ge 3$) $\implies m < p^2$, so $p^\iota \mid m \implies \iota \in \{0, 1\}$ | `hasse_lt_sq`, `hasse_p_power_index_le_one` |
| **Cor. ($\iota = 1$):** $v_p(R(e)) \ge -2$, the $p^{-2}$ digit of $R(e)$ is identical for all $e \in \mathbb{Z}_p$, and $R(e) \bmod \mathbb{Z}_p$ depends only on $e \bmod p$ | `anomalous_reg_addValuation_ge`, `anomalous_leading_digit_invariant`, `anomalous_mod_Zp_of_congr_mod_p` |
| **Cor. ($\iota = 0$):** $v_p(R(e)) \ge 0$ and $R(e) \bmod p^2$ depends only on $e \bmod p$ | `nonanomalous_reg_integral`, `nonanomalous_mod_p2_of_congr_mod_p` |
| **Rem. 4.2(b) / RC-2 (3):** When $\iota = 1$, $p^2 G_f(e) \bmod p$ equals $(G_1(e)_{00} \bmod p) E_{00}$ (rank $\le 1$) | `adapted_scaled_gram_mod_p_rank_one` |
| **Season 2 extra-vanishing criterion ($\iota = 1$):** $v_p(\kappa) \ge 1 \iff w^{\mathsf T}\operatorname{adj}(G_1(e))w \equiv 0 \pmod p$, sharpening the shift bound to $R(e+\delta)-R(e) \in p^k \mathbb{Z}_p$ | `anomalous_kappa_dvd_p_iff`, `anomalous_extra_vanishing_shift` |
| **Exact first-column expansion (`proof.md`):** $\kappa = (p^2 R_\gamma)\chi + p^2(\det S)^2 u^{\mathsf T}\operatorname{adj}(A)u$, $\chi \equiv w_0 / c \pmod p$ | `quadForm_adjugate_of_first_col_approx`, `AnomalousKappaData.exact_kappaZp_identity`, `exact_kappa_identity`, `toZMod_chi`, `toZMod_kappaZp` |
| **Exact Anomalous-$\kappa$ Criterion:** $v_p(\kappa(e)) \ge 1 \iff v_p(R(e)) \ge -1 \lor E(\mathbb{Q}_p)[p] \ne 0$ | `AnomalousKappaData.anomalous_kappa_criterion` |
| **Nonsplit exact valuation-one & double-mechanism bounds:** nonsplit $v_p(R)=-1 \implies v_p(\kappa)=1$; both $\implies v_p(\kappa)\ge 2$ | `AnomalousKappaData.nonsplit_val_neg_one_imp_kappa_val_one`, `both_mechanisms_imp_kappa_val_ge_two` |
| **Leading-part rank dichotomy & singular annihilation:** $p^2 G_{e^\ast}\bmod p = 0 \iff E(\mathbb{Q}_p)[p]\ne 0$; singular $\bar A \implies \operatorname{adj}(\bar A)\bar w = 0$ | `AnomalousKappaData.adapted_leading_part_zero_iff_split`, `leading_part_zero_iff_split`, `singular_adjugate_mulVec_w_eq_zero` |
| **Miller char-$p$ log-derivative & unit-series ratio (`proof.md` lines 65–77):** logarithmic derivatives of $\bar F \bar\sigma^p$ and $\bar F$ agree at the origin, Miller product linear coeff $(\sum s_k) - a_1$, lift to $h_0, h_1 \in \mathbb{Z}_p^\times$, and $h(t^-)/h(t) = 1 - 2 h_1 h_0^{-1} t + p^2 \mathrm{err}$ | `coeff_one_pow_charP`, `charP_dlog_mul_pow_p`, `miller_product_coeff_one`, `isUnit_coeff_zero_one_of_miller_reduction`, `unit_series_neg_quot_mod_sq`, `padicInt_unit_series_ratio_mod_p2` |
| **Local $p$-torsion equivalence (`proof.md` line 81):** $\exists T \in \mathcal{P}\setminus\{0\},\; pT = 0 \iff \operatorname{logDivP}(pU) \equiv 0 \pmod p$ | `LocalProPGroup.hasLocalPTorsion_iff_toZMod_logDivP_eq_zero`, `FirstColumnInputs.split_iff_local_p_torsion` |
| **Proved First-Column Lemma & self-contained Theorem C:** $\overline{G_1(e^\ast)}\,e_0 = c\,\bar w$ with $c = -(M u_L)^{-1} h_1 h_0^{-1} \bmod p$, wired into the exact anomalous-$\kappa$ criterion and all 5 corollaries without assuming `hFirstCol` or `hSplit_iff` | `FirstColumnInputs.first_column_lemma`, `FirstColumnInputs.anomalous_kappa_criterion`, `nonsplit_val_neg_one_imp_kappa_val_one`, `both_mechanisms_imp_kappa_val_ge_two`, `adapted_leading_part_zero_iff_split`, `leading_part_zero_iff_split`, `singular_adjugate_mulVec_w_eq_zero` |

## Isolated Elliptic-Curve & Formal-Group Hypotheses (`AnomalousE2Data`)

Rather than formalizing formal groups of elliptic curves, Katz's $p$-adic $E_2$, and Mazur–Tate $\sigma$-functions from scratch in Mathlib, those analytic/arithmetic inputs are isolated cleanly as fields of `AnomalousE2Data p r`:

1. `hp5 : 5 ≤ p` and `hiota : iota = 0 ∨ iota = 1` (good ordinary prime $p \ge 5$, $p \nmid \mathrm{Tam}(E)$, Hasse bound).
2. `hL : ∃ u : ℤ_[p]ˣ, L = p * u` ($v_p(\log_p \gamma) = 1$).
3. `hShift`: $G_{e+\delta} = G_e - \frac{\delta}{12L}\mathbf{z}_P\mathbf{z}_P^{\mathsf T}$ (from $\sigma_e(z) = \sigma_{e^\ast}(z)\exp((e-e^\ast)z^2/24)$ and height polarization).
4. `S`, `hS_unit`, `G1`, `hG_adapted`: unimodular change of basis $S \in \mathrm{GL}_r(\mathbb{Z}_p)$ to an adapted basis $f_1,\dots,f_r$ with $G_e = S^{\mathsf T}(D^{-1} G_1(e) D^{-1}) S$ and $G_1(e) \in M_r(\mathbb{Z}_p)$ (from elementary divisors for $[\mathcal{L}:\mathcal{L}_1]=p^\iota$, Katz's $e^\ast \in \mathbb{Z}_p$, and Mazur–Tate's $\sigma_{e^\ast}(t)/t \in 1 + t\mathbb{Z}_p[[t]]$).
5. `zf`, `w`, `hzP_adapted`, `hLog_L1`: $D \mathbf{z}_f = p w$ with $w \in \mathbb{Z}_p^r$ (from $\lambda_E(\mathcal{L}_1) \subset p\mathbb{Z}_p$).

For the self-contained anomalous-$\kappa$ criterion (`FirstColumnInputs p r`), `hFirstCol` and `hSplit_iff` are **proved** rather than assumed, and `HasLocalPTorsion G p` is the concrete existential $\exists T \in G,\; T \ne 0 \land p \cdot T = 0$. The remaining primitive elliptic-curve / Mazur–Tate inputs isolated as fields of `FirstColumnInputs p r` are:

6. `hG1_symm`: symmetry of the integral height Gram matrix $G_1(e^\ast)$.
7. `loc : LocalProPGroup p`, `M : ℤ_[p]ˣ`, `hlog_U`: the local pro-$p$ subgroup $\mathcal{P} \subseteq E(\mathbb{Q}_p)$ with formal subgroup $E_1 \simeq \mathbb{Z}_p$ of cyclic index $p$ generated by $U = M f_1 \notin E_1$, compatible with $M w_0 = \operatorname{logDivP}(p U)$.
8. `h0 h1 : ℤ_[p]ˣ`, `tParam`, `ht_log`, `logDenom`, `hlogDenom`, `logSeriesQuot`, `hlogSeriesQuot`, `hPolarize`: unit constant and linear terms of $h(X) = F(X)\sigma(X+pU)\sigma(X)^{p-1}$ (the separate lemma `isUnit_coeff_zero_one_of_miller_reduction` requires a specified reduction, a unit constant factor and a nonzero slope sum minus $a_1$), formal-log linearization $t_i \equiv p M w_i \pmod{p^2}$, global denominator log integrality $\log_p(d_i) \in p\mathbb{Z}_p$, Iwasawa-log linearization of the unit-series ratio (whose ratio mod $p^2$ is proved by `padicInt_unit_series_ratio_mod_p2`), and the Mazur–Tate polarization identity $2 M^2 A_{i,0} = \frac{p}{L}\log_p(d_i) + \frac{1}{L}\log_p(h(-V_i)/h(V_i))$.

The legacy `AnomalousKappaData p r` interface in `KappaCriterion.lean` is retained unchanged for backward compatibility and is constructed via `FirstColumnInputs.toAnomalousKappaData`.
