# Orchestrator handoff · 30 November 2026

**The 16231-primary part of the Tate–Shafarevich group of 389a1 over \(\mathbf Q\) vanishes.** In the full-period normalization, two implementations obtained

\[
[T^2]L_{16231}(389\mathrm a1,T)
\equiv154746354
=9534\cdot16231
\pmod{16231^2}.
\]

The coefficient has valuation exactly one. Rank two, the normalized regulator valuation one, the unit local factors, and integral Kato divisibility give the order bound \(v_{16231}(\#\Sha[16231^\infty])\le1-1=0\). This is a fixed-prime result with an exact computational certificate. Full finiteness or triviality of \(\Sha(389\mathrm a1/\mathbf Q)\), the refined BSD identity, and the general rank conjecture remain open in this project. The evidence is ready for private expert review. Priority is unverified. [Proof](synthesis/prime16231_certificate.md) · [Replay guide](REPRODUCE.md) · [Integer receipt](verified_data/prime16231/certificate_16231.json)

## The calculation

The selected question was whether the quadratic coefficient is nonzero on the trivial cyclotomic branch for \(y^2+y=x^3+x^2-2x\), with generator \(1+p\) and period integrated over both components of \(E(\mathbf R)\). Any nonzero coefficient would give finiteness. Valuation one would give triviality. A zero residue modulo \(p^2\) would have required more precision. A discrepancy between the two evaluators or the direct small-prime checks would have invalidated this certificate.

| Item | What was established |
|---|---|
| Literature | Stein–Wuthrich Theorem 12.3 explicitly excludes 16231. Remark 12.4 establishes the regulator valuation. Balakrishnan posed the computation in 2016. Banwait's 2026 CM preprint cites the regulator statistic for 389a1. The later sources and computational records checked yielded no earlier analytic certificate for this case. |
| Hypotheses | \(p=16231\) is good ordinary, \(a_p=128\), \(\#E(\mathbf F_p)=16104\), and \(\alpha=179060520\bmod p^2\) is the unit root. The published rational basis is \((0,0),(1,0)\). A nonsquare Frobenius discriminant at 2, inertia at the \(I_1\) prime 389 and cyclotomic determinant give full residual image, hence full \(p\)-adic image. Tamagawa product and rational torsion order are one. |
| Precision | \(c_0=c_1=0\) exactly by SW 6.1 and 7.3. The regulator gives \(v_p(\operatorname{Reg}_p)=3\) and \(v_p(\operatorname{Reg}_\gamma)=1\). Thus even before evaluating \(c_2\), zero modulo \(p\) was forced. The integral distribution and the unit-disc Taylor expansion certify the result modulo \(p^2=263445361\). |
| Feasibility | The stock overconvergent implementation needs at least 8.10 TiB for one dense matrix at the stabilized level. A direct depth-three traversal has 4,275,718,209,030 unit classes. Three measured rows projected to about 244–278 CPU days in the simple serial GP implementation. The completed method instead uses 390 tame-level Hecke rows and a first-order expansion on 263,429,130 parent discs. |
| Main evaluator | The 25.3 MB cache took 37.6 seconds to build. A one-million-candidate pilot took 0.077 seconds of kernel time. The full integration took 6.06 seconds with 12 workers. It gave coarse sum 34,442,182 and correction \(7412p\), hence 154,746,354 modulo \(p^2\). |
| Independent checks | A separate GP computation reproduced every one of the 6,330,090 finite path entries and every reciprocal sum, plus the infinity entries and row moments. A separately written C# implementation scanned all 263,429,130 parent units in 12.45 seconds and obtained the same result using its own first and second logarithmic moments. The two target implementations share the PARI-calibrated classical symbol, the verified cache, and the mathematical grouping identity. |
| Controls | Ungrouped depth-three sums at 5, 11 and 23 give \(24\bmod25,\ 42\bmod121,\ 511\bmod529\). Exact full-child checks also passed on selected branches at 16231. The expected arithmetic digit 9534 was calculated from the regulator separately. Neither analytic implementation takes that digit as input. |

The auxiliary full layer modulo \(p\) gives a unit quartic coefficient, \(12954\bmod p\), and analytic Iwasawa invariants \((\mu,\lambda)=(0,4)\). It provided a check on the first digit while developing the second. At the separate split prime 389, classical sums give the cubic coefficient \(355\bmod389\). With the normalized Tate multiplier and regulator both units, the 389-primary group also vanishes. Pollack's public \((\lambda,\mu)=(3,0)\) data already implied a unit cubic. The 389 result is corroboration of an existing consequence. [Literature](LITERATURE.md) · [Arithmetic claims](CLAIMS.md) · [Independent run](verified_data/prime16231/independent_moments.log) · [Whole-cache comparison](verified_data/prime16231/cache_verify.log)

## Recovered review and research roots

The authoritative index for this run is **C:\Users\BanyAI\Documents\BSD_Blackboard\RESEARCH_STATE.md**. The original authoring root is **C:\Users\BanyAI\Documents\Codex\2026-11-27\g**. Write *g* for that root below. The review text was recovered in its dated screenshot. Its supporting files and saved reruns were located directly. The original chat transcript and complete histories of all earlier chats were not recovered. [Review capture](https://chatgpt.com/library?file_id=libfile_fde3_f-845f04aca6b48191b0b882768eccfbdc_4c4b6c87363c8191940ff2659fd46061&account_id=personal)

| Artifact | Actual location and verification |
|---|---|
| Prior synthesis and handoff | Board synthesis/SYNTHESIS.md and synthesis/HANDOFF.md. Synthesis SHA-256 1e6009841d143e44d3773e340ab2a2998acf01fdb0e86afddf3f273054df94c0. The earlier resume recommendation is superseded by the dependency decision below. |
| Research reports and 389a1 benchmark | Board synthesis/Rank two BSD.pdf, Level raising on 389a1.pdf and Density theorem audit.pdf. Readable authoring copies include g/outputs/Rank two BSD.md, Density theorem audit.md and level_raising/Level raising on 389a1.md. The board's two research-code ZIPs and verification.json preserve the release and 21 successful earlier entry-point replays. |
| Ten-curve evidence | g/outputs/ten_curve_benchmark/{benchmark.json,dirichlet.csv,curves.json,real_intervals.json,curve_audit_checks.json} and Ten curve benchmark.md. Saved reruns g/work/ten/reproduction/{rerun.json,rerun.csv} match the release hashes, respectively e48cfd729a6399a7fde1a1ade049edbb8d7177eae103c3b34593e9aee22655dc and cdf2ff2098bd3eb7042ded12ab66ef73c1fc4e2586331c57d0f502eb847171ca. |
| Formal theorem and assumptions | g/outputs/RankTwoBSD/{README.md,DEPENDENCIES.md,Audit.lean,RankTwoBSD/Finiteness.lean} and its pinned toolchain and Lake manifest. Original logs are g/work/delivery-lean-build.log and delivery-lean-audit.log. A fresh build from released sources verified that the checked theorem and axiom audit apply to these actual files. |
| Level raising and checkpoint | Board verified_data/full_level_results.json, 214033-checkpoint.json, 214033-checkpoint.zip and Resume-214033.ps1. Authoring sources include g/outputs/level_raising/congruence_fields.md, obstruction.json, kummer_lines.gp and the intermediate_graph13 receipts. Original run data are in g/work/levelraise/intermediate7r. |

The existing checks support rank agreement for 389a1 and ten further rank-two curves. The 389a1 real BSD quotient is within \(10^{-84}\) of one. The ten-curve study verified 50,000 Dirichlet coefficients and forty auxiliary-prime pairs in its earlier replay. Of the forty prime-primary vanishing statements, 38 use SW Theorem 1.1 and two use certified nonsplit multiplicative calculations with the leading-term theorem. The current run reused these checks. The fresh Lean run recompiled 14 research modules, ran Audit.lean, and reproduced the previous audit with Lean 4.36.0 and Mathlib fc4f59e577feb1a4956671bc04ac18aaaf8cd842. The main theorem uses propext, Classical.choice and Quot.sound. No sorryAx or native-evaluation axiom appears in its transitive list. It assumes torsion, the complete arithmetic test at each good prime outside a single finite exceptional set, and the necessary controls at the exceptions. Those certificates still have to be constructed for this curve. [Verification receipt](verified_data/review_lean_audit.log) · [Claims with scope](CLAIMS.md)

## Why the 214033 checkpoint stays deferred

Let \(W=E[q]\), \(q\) odd. At a good split prime \(r\) the singular quotient \(H^1(\mathbf Q_r,W)/L_r\) has dimension two over \(\mathbf F_q\). For the historical construction, let \(G\) be the Galois group of a compositum of finite congruent two-dimensional matrix lifts over finite local coefficient rings, with their common residual representation containing \(-I\). The congruence kernel is a \(q\)-group. An appropriate odd \(q\)-power of a lift of \(-I\) has order two and still reduces to \(-I\). In each component its matrix \(z\) satisfies \((z-I)(z+I)=0\); \(z-I\) is invertible. Therefore \(z=-I\) componentwise and is central. The cocycle identity gives \((z-1)c(g)=(g-1)c(z)\). Since \(-2\) acts invertibly on \(W\), every such cocycle is a coboundary. Continuous cocycles into finite \(W\) on the inverse limit factor through finite quotients, equivalently through finite stages after enlargement.

Thus every elliptic-valued class inflated through these fields has zero singular image, at any packet size. This uses the stated representation and coefficient-ring hypotheses. It assumes nothing about the size of \(\Sha[q]\). Classes with adjoint coefficients have a different target. On the nine samples the *whole* relaxed elliptic Selmer group reaches both directions, by Poitou–Tate, the fixed-prime vanishing theorem at \(q=7,11,13\), and the auxiliary Kummer determinants \(4,5,7\). That surjectivity proof and the matrix-field obstruction have different dependencies. [Level-raising synthesis](synthesis/SYNTHESIS.md) · [Density audit](<synthesis/Density theorem audit.pdf>)

All nine levels are exact-new weight two, trivial character, \(389\ell_1\ell_2r\), with congruences away from the enlarged level and \(q\). Frobenius at the residual split prime is the identity, giving Ribet's positive sign. The reduced span counts distinct independent reductions over the residue field, after placing the coefficients in a common algebraic closure of \(\mathbf F_q\). The characteristic-zero number counts weight-two newform embeddings over \(\overline{\mathbf Q}_q\).

| \(q\) | \((\ell_1,\ell_2)\) | \(r\) | Reduced span per level | Full characteristic-zero packet |
|---|---|---|---|---|
| 7 | 23, 31 | 281, 38711, 66977 | 1 | Exactly 4 at each |
| 11 | 103, 373 | 258919, 886667, 1394669 | 2 | At least 8 per level, at least 4 per sign at 373 |
| 13 | 7, 127 | 203659, 214033, 232571 | 1 | 4 or at least 6 at 203659, at least 4 at the other two |

At \(q=13,r=203659\) the smaller signed level \(389\cdot7\cdot r\) has exactly four new embeddings in two unramified quadratic orbits. The residual test counts six dimensions after the generalized \(T_2\) condition, five after the \(T_3\) condition, including one old line. At the full level, lifting the character \((T_2,T_3,T_5)=(63,115,127)\bmod169\) to 2197 forces at least six; failure forces four. The analogous unfinished 214033 intermediate calculation would constrain a different local Hecke order. Every possible output still satisfies the scalar argument. Its separate modular-form value does not justify displacing the selected task. The verified checkpoint remains at 326,264 of 5,220,214 powers. The 68-minute plus 8–12-minute estimate is historical. [Exact restart and hashes](REPRODUCE.md) · [Nine-level receipts](verified_data/full_level_results.json)

## Handoff and next assignment

The new files comprise the board index, claims, obligations, literature, replay guide, persistent rules, this handoff, the mathematical certificate, the fresh Lean log and the experiment directory verified_data/prime16231/. One dated ledger entry records this result. The evidence ZIP contains the complete runnable certificate, program versions and checksums, plus the review sources needed to read this handoff. The 514 MB historical checkpoint remains in place. No mathematical worker was left running.

**Recommended next assignment:** privately reproduce the 16231 result from a tame-level symbol calibrated in a second mathematics system and review the weighted-Hecke identity against the printed measure definition. The acceptance criterion is the same full-period residue modulo \(16231^2\), or a precisely located discrepancy. The project already has two independently written integration routines and an independent PARI cache calculation. A separate period calibration would address their main shared input. No external posting or outreach has been made.

The strategic obligation remains to construct elliptic-valued classes reaching the two local directions independently as \(r\) varies, with sufficient density for all but finitely many residual primes and control at the exceptions. This fixed-prime solution removes one possible exception. [Open obligations](OPEN_PROBLEMS.md)

The requested model/effort could be explicitly selected for the final internal referee (GPT-6.2 Astra, Ultra). The main session and inherited helper settings were not independently exposed for verification. Internal reviews and computer checks are distinct from independent external mathematical review.
