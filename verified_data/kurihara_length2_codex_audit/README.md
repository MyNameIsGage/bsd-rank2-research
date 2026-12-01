# Cross-audit receipts

The peer source and exact inputs are pinned to commit `7084db8`. The [audit report](../../synthesis/kurihara_length2_codex_audit.md) explains the normalization and scope of each result.

| Question | Evidence |
|---|---|
| Were the 140 signed integers and all 140 predicted residues reproduced? | [Complete integer replay](pairs/all_integers/README.md) and [finite-field calculations](pairs/README.md) |
| Do the two large ordinary witnesses pass independent spot-checks? | [Torsion, Farey cusp evaluations, archived bin reconstruction and progression checks](witness/README.md) |
| Can transverse rational rows coexist with extra Selmer classes? | [Composite-cusp Fourier certificates and a same-prime control](discovery/README.md) |
| Which places detect the two extra classes? | [Four-dimensional localization](selmer4/README.md) |
| Can the next canonical digit exclude extra classes? | [Two modulo-25 tests](precision/outcomes.md) |
| Does the ordinary height bound work past 48,859? | [The 48,869 certificate](large_q/README.md) and [independent saturation at 48,869](discovery/S48869-result.json) |

From the repository root, run `python -B verified_data/kurihara_length2_codex_audit/verify.py` for the offline cross-check. Each subdirectory documents its arithmetic replay and process deadlines. The original large tame orbit sums enter through their archived blocks. Every signed integer in the 140 mixed-derivative rows was recomputed from the curve. The extra experiments used their saved preregistrations. No numerical result uses an assumed analytic order for Sha.
