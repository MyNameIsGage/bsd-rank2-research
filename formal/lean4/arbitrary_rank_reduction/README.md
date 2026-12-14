# Lean 4 Formalization of the Arbitrary-Rank Depth-Reduction Theorem

Machine-checked Lean 4 + Mathlib formalization of the core algebraic and $p$-adic results from `experiments/arbitrary_rank_reduction/proof.md` (independently cross-audited in `synthesis/arbitrary_rank_reduction_claude_audit.md`): depth-3 to depth-2 Hecke-row reduction for $1 \le r < p$, exact signed/unsigned Stirling-number raw-moment conversion, and the sharp uniform freezing depth $3 + \lfloor \log_p r \rfloor$ for $\binom{y}{r} \bmod p^2$.

- **Toolchain:** Lean `4.36.0` (`leanprover/lean4:v4.36.0`) and Mathlib commit `fc4f59e5` (identical to `RankTwoBSD/` and `formal/lean4/anomalous_e2_invariance/`).
- **Status:** Clean build with **0 errors**, **0 warnings**, **0 `sorry`s**, and **0 custom axioms** (all 28 audited theorems depend only on subsets of `[propext, Classical.choice, Quot.sound]`).

## Build & Verify

```sh
cd formal/lean4/arbitrary_rank_reduction
lake exe cache get        # skip if .lake/packages already points to a local Mathlib cache
lake build
lake env lean -DwarningAsError=true Audit.lean
```

## Module Layout

| File | Contents |
|---|---|
| [`ArbitraryRankReduction/StirlingConversion.lean`](ArbitraryRankReduction/StirlingConversion.lean) | Signed Stirling numbers of the first kind `stirling1` and second kind `stirling2`; polynomial basis-change identities `descPochhammer_eq_sum_stirling1` ($X^{\underline r} = \sum s(r,j) X^j$) and `X_pow_eq_sum_stirling2` ($X^j = \sum {j \brace i} X^{\underline i}$) over any `CommRing R`; exact finite-measure conversion `factorial_mul_binomSum_eq_stirling1` ($c_\infty r! c_r = \sum_{j=1}^r s(r,j) M_j$), inverse `rawMoment_eq_sum_stirling2`, lower-vanishing consequence `lower_vanishing_imp_rawMoment_eq` ($M_0 = \cdots = M_{r-1} = 0$, $M_r = c_\infty r! c_r$), and explicit rank-4 formula `rank4_stirling_conversion`. |
| [`ArbitraryRankReduction/DepthReduction.lean`](ArbitraryRankReduction/DepthReduction.lean) | Quadratic polynomial Taylor remainder `poly_taylor_quadratic_rem` over any `CommRing R`; division-free recurrence `binomRec_spec` for $(y^{\underline r}, (y^{\underline r})')$; `isUnit_factorial_padicInt` ($r! \in \mathbb{Z}_p^\times$ for $r < p$) and integral polynomial `binomPoly p r hr : ℤ_[p][X]`; Hecke measure additivity `measure_additivity`; parent depth-3 to depth-2 collapse `parent_depth3_to_depth2_mod_p2` & `parent_binom_depth3_to_depth2_mod_p2` modulo $p^2$ (for any odd prime $p$ and $r < p$); negation pairing `parent_pairing_neg_eq_mod_p2`; and $b \mapsto b + k p^2$ lift invariance `parent_shift_invariance_mod_p2`. |
| [`ArbitraryRankReduction/FreezingDepth.lean`](ArbitraryRankReduction/FreezingDepth.lean) | Exact uniform freezing depth `freezingDepth p r = 3 + Nat.log p r` for every prime $p$ and every degree $r \ge 1$: upper bound `choose_add_congr_mod_p_sq` ($p^{\lfloor\log_p r\rfloor + 2} \mid h \implies \binom{y+h}{r} \equiv \binom{y}{r} \pmod{p^2}$), direct factorial-cancellation proof of `multiplicity_choose_pow_succ_pow` ($v_p(\binom{p^{m+1}}{p^m}) = 1$), iterated forward-difference sharpness theorem `freezing_depth_sharp` ($\exists y \le r - p^m$ witnessing failure at shift $h = p^{m+1}$), and exact threshold equivalence `sharp_freezing_depth_iff`. |
| [`ArbitraryRankReduction/Examples.lean`](ArbitraryRankReduction/Examples.lean) | Non-vacuity witness `witnessParent7 : ParentDepthData 7` with `witnessParent7_rank4_eval` ($r = 4 < 7$), concrete Stirling/moment checks for `234446a1` at $p = 7$ ($2 \cdot 24 \cdot 21 \equiv 28 \pmod{49}$) and $p = 5$ ($2 \cdot 24 \cdot 11 \equiv 3 \pmod{25}$), and concrete freezing-depth witnesses at $(p, r) = (7, 4), (5, 5), (5, 25)$. |
| [`Audit.lean`](Audit.lean) | Rechecks all 28 exported theorem signatures and prints transitive axiom lists (`-DwarningAsError=true`). |

## Mapping to `experiments/arbitrary_rank_reduction/proof.md`

| Result in `proof.md` | Lean declaration |
|---|---|
| **Depth-3 to depth-2 collapse ($1 \le r < p$):** $\sum_{t<p} F_r(\eta_t)\mu_3(t) \equiv F_r(y)\mu_2(b) + \frac{p\alpha^{-3}}{c_\infty b}F_r'(y)S_{b,2} \pmod{p^2}$ | `ParentDepthData.parent_depth3_to_depth2_mod_p2`, `parent_binom_depth3_to_depth2_mod_p2` |
| **Measure additivity, pairing, and lift invariance:** $\sum_t \mu_3 = \mu_2$, $\pm b$ doubling, $b \mapsto b + k p^2$ cancellation | `measure_additivity`, `parent_pairing_neg_eq_mod_p2`, `parent_shift_invariance_mod_p2` |
| **Division-free $(F_r, F_r')$ recurrence:** $(u, v) \mapsto ((y-j)u, (y-j)v + u)$ | `binomRec_spec` |
| **Stirling raw-moment conversion & inverse:** $c_\infty r! c_r = \sum_{j=1}^r s(r,j) M_j$, $M_j = c_\infty \sum_{i=0}^j {j \brace i} i! c_i$, lower-vanishing identity, and $r=4$ formula | `factorial_mul_binomSum_eq_stirling1`, `rawMoment_eq_sum_stirling2`, `lower_vanishing_imp_rawMoment_eq`, `rank4_stirling_conversion` |
| **Sharp freezing depth ($r \ge 1$):** $\binom{y + p^{d-1}}{r} \equiv \binom{y}{r} \pmod{p^2}\ \forall y \iff 3 + \lfloor \log_p r \rfloor \le d$ | `choose_add_congr_mod_p_sq`, `multiplicity_choose_pow_succ_pow`, `freezing_depth_sharp`, `sharp_freezing_depth_iff` |

## Isolated Analytic Inputs (`ParentDepthData`)

The analytic $p$-adic logarithm linearization $\eta(b + p^2 t + p^3 z) = y + p t b^{-1} + O(p^2)$ and the modular-symbol Hecke relation $\sum_{t < p} s_3(t) = a_p s_2 - s_1$ (with Euler equation $\alpha^2 - a_p \alpha + p = 0$) are cleanly isolated as fields of `ParentDepthData p`, while every polynomial, $p$-adic, Stirling, and combinatorial proof is completely machine-checked inside Lean 4.
