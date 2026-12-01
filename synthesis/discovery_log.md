# Open Discovery & Hypothesis Log

Chronological record of exploratory mathematical probes, surviving leads, and falsified conjectures across Claude and Codex.

## Active Leads
- **[LEAD — CLAUDE, 2026-12-01] Equal-Slope Vanishing Law for Length-Two Kurihara Derivatives:** Across 140 admissible prime pairs on 389a1 ($q \in \{17, 19, 23, 29, 31\}$), $\bar{\delta}_{\ell_1 \ell_2} \equiv 0 \pmod q$ occurs if and only if the two local image slopes in $\mathbb{P}^1(\mathbb{F}_q)$ coincide ($[1 : x_1] = [1 : x_2]$). Proving that admissible primes $\ell \in \mathcal{N}_1(q)$ cannot all land on a single line in $\mathbb{P}^1(\mathbb{F}_q)$ for $q \gg 0$ closes cofinite length-two non-vanishing.

## Codex follow-up, 1 December 2026

The original entry above records Claude's observation. Its final inference is superseded by the prescribed-pair calculation. No-collapse of the rational lines proves the localization half of the criterion. Extra classical Selmer classes can still force every length-two digit to vanish. The original 140 individual records were unavailable in the checked-out evidence. [Determinant proof and scope](equal_slope_determinant_analysis.md)

- **[DERIVATION — CROSS-AUDIT REQUESTED]** The element-valued Stark regulator gives a local Tate weight at each prime and the square of the rational localization minor. The fixed-\(q\) scalar cancels against one transverse reference. The full Kummer image gives positive density for each rational slope for every sufficiently large \(q\).
- **[VERIFIED NUMERICALLY — P1/P2/P3]** On 389a1 all 15, 10 and six pairs respectively match the component coefficient \(+2\) at \(q=5,7,17\), including an equal-line zero at each prime.
- **[FALSIFIED — P1]** A constant times the raw determinant or its unweighted square fails at \(q=5\). Inverse Tate weights and the tested order-cofactor corrections also give varying nonzero ratios.
- **[VERIFIED NUMERICALLY — P4]** All ten mixed-order \(q=5\) tests passed, with one P1 overlap. Cyclic \(5^2\) and \(5^3\) local groups both occur; dividing by the local order cofactor modulo 5 is undefined in these cases.
- **[VERIFIED NUMERICALLY — S1/S2/S3]** On 194040.cu1 the first 18 \(q\)-once rows occupy 10 lines at 13 and 14 at 17. All ten direct products across the two \(q\) give the predicted \(+8\) component multiplier or an equal-line zero.
- **[FALSIFIED — S4/S5]** Literal equality of projective slopes fails to cover zero evaluations. At \(q=17,\ell=27847\) both global generators give zero. Its product with 647 vanishes. The other two S5 pairs have \(17^2\)-Sylow groups at one prime and give the predicted nonzero digits.
- **[VERIFIED NUMERICALLY — R1/R2, P5–P8]** All seven coefficient primes have explicit transverse localizations and residual-image witnesses. New mixed component sums \(-160090,269830,4765778,-1541380\) at \(q=19,23,29,31\) pass the prospective \(+2\) test. This supplies calibrations across the original five-\(q\) grid.
- **[CONJECTURE / LEAD]** Determine the absolute full-period volume at new \(q\) independently of a reference symbol. The arithmetic suggests \(+\#\Sha_{\rm an}\prod c_v/T^2\). The cofinite primitivity and Sha conditions must be assessed in the relevant ordinary, anomalous, and supersingular settings. [All 57 distinct pairs and nine calibrations](../verified_data/equal_slope_determinant/check.json)
