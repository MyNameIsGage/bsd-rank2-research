# Questions recorded before the runs, 2026-12-15

Each GP process has an 80-second limit. Each exploratory Python calculation has the same limit. The driver may launch several processes sequentially.

* On 389a1 at 5, 7, 11 and on 709a1 at 5, 7, do paired depth-two Taylor sums with depth-three Hecke rows match unpaired monomial sums and all direct depth-four coefficients through degree p−1, including each parent? Test the numerical rank-two BSD prediction separately on each pair. The existing exclusion survey identifies 709a1 at 5 and 7 as valuation-one and valuation-two candidates.
* Does evenness kill the quadratic or nested first-moment term in the **paired** integral? Compare dropping each term with retaining it. Do symmetric digits remove the old-symbol terms for p ≥ 5, and can dropping the old square term at 3 change a parent despite aggregate vanishing? Test both curves also at 3. Check whether replacing p/log(1+p) by 1 works.
* For r ≥ p, can scaling the derivatives by powers of p^floor(log_p r) keep a two-level Taylor expansion? Test the first two thresholds and their neighbours by integer binomials and finite differences at 3, 5 and 7. Check one-level-too-shallow counterexamples and the need for extra raw-moment digits on atomic measures.

The tests compare finite sums and a numerical prediction. They do not assume the order of vanishing to compute any coefficient.

* Follow-up after the first two curves. Both connected M4 values at 5 vanish modulo 125. Is this forced at rank two? Repeat at 5 on 571b1 and 433a1 (one real component, the latter anomalous). Also compare the missing third digit if the child lift correction is suppressed, on 389a1 and 709a1. Retain the 80-second cap per process.

* Follow-up to the scaled jet tests. At 3 and 5 on both 389a1 and 709a1, do the shifted depth-three parents recover degrees p and p+1 of the same curve measures modulo p³? Compare with direct depth five and with a naive canonical depth-four sum. These are higher coefficients of rank-two curves. Same 80-second cap.
