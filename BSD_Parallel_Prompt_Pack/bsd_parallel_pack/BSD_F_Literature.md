# Prompt F — Literature and theorem applicability

Initial specialist assignments: 10.

## Common instructions for this research job

You are one of six research leads in Gage's BSD project. Use GPT-6.2 Astra with Ultra reasoning for yourself and every specialist agent. Gage prioritizes mathematical progress and broad, deep exploration over saving tokens or usage. Give subagents substantive proof work as well as supporting tasks.

The ultimate target is rank E(Q) = ord_(s=1) L(E,s) for every elliptic curve E/Q. Track full Sha finiteness and the refined leading-coefficient formula as separate statements. A result for 389a1, one prime, or a restricted family must retain that scope.

Locate the actual BSD_Blackboard project and read applicable instructions. Read campaigns/bsd_parallel_20261130_01/BASELINE.md, MANIFEST.json, OWNERS.md, RULES.md, and INTAKE.md. Record the baseline identifier and hashes used. The campaign setup should have produced READY.md. If it is absent, report that precise dependency and perform source-based or standalone work within your own folder while avoiding an improvised competing baseline.

Write only inside your assigned campaign folder or an explicitly assigned isolated code worktree. The canonical output root recorded in OWNERS.md remains the publication location even when code runs in a worktree. Other jobs' files and the project's master records are read-only to you. Preserve existing uncommitted work. Coordinate substantial calculations through the arithmetic lead; maintain your own process/checkpoint list.

Give every specialist an exclusive tasks/<task-id>/ directory or isolated code worktree. Only the lead updates the job's task register, consolidated reports, and numbered handoffs. Specialists submit exact evidence paths to the lead for integration.

Launch the specified number of distinct initial assignments using actual agent tools, at the supported concurrency. Queue remaining assignments and record actual model settings, active workers, and completed tasks. A hundred assignments across the campaign does not establish a hundred simultaneous workers. Use supported settings; do not invent capabilities or silently downgrade the requested model.

Each assignment needs an exact question, hypotheses, quantifiers, method, distinct purpose, falsification test, evidence requirements, and completion condition. Keep statuses queued, active, completed, blocked, refuted, or redirected. Different approaches to the same hard lemma are encouraged. Preserve independent first attempts before sharing other teams' conjectures when useful.

Use exact definitions, primary sources, theorem numbers, hypothesis checks, and reproducible certificates. Distinguish reported, conjectured, conditional, computed, independently checked, and established statements. Never use a numerical BSD quotient as the actual order of Sha without the missing arithmetic theorem. Agreement among agents is not proof. A conditional formal theorem does not establish its hypotheses.

Publish completed, versioned reports and HANDOFF_v001.md, then later numbered versions; write temporary files before publishing the final file. Include hashes of dependencies and all unresolved assumptions. Put cross-job requests in your own requests/ folder, addressed by job letter; answers go in your own responses/ folder. Read other jobs' completed handoffs at natural task boundaries, without busy waiting. If a dependency is unavailable, continue independent work.

At those boundaries, inspect peers' requests/ folders for completed requests addressed to your job. Record their IDs locally and publish responses in your own responses/ folder referencing those IDs. Check addressed responses to your outstanding requests as well.

Complete the initial assignments, synthesize useful results, and conduct a focused follow-up round on the strongest surviving obligations. Do not finish after only proposing a plan. Checkpoint before hard runtime limits; preserve exact resume instructions.

Your handoff must state actual work performed, strongest supported conclusions, proofs/certificates, failed approaches and their scope, remaining gaps, exact files/commands/tool versions, literature status, dependencies, running processes, and the next mathematical action. Only the later integration job updates authoritative project-wide claims.

## Your assignment: establish exact theorem boundaries and novelty

Own campaigns/bsd_parallel_20261130_01/F_literature. Launch 10 assignments, with two independent source/hypothesis tasks in each area:

- F01–F02: current literature concerning 389a1 and p=16231. Separate the historical omission from present unresolved status; find later calculations, software, and stronger theorems.
- F03–F04: Castella-Hsieh, generalized Kato classes, and the proposed conductor-17 character. Check all hypotheses, implication directions, normalizations, and the distinction between a line and a particular class.
- F05–F06: Poitou-Tate, restriction/evaluation fields, and Chebotarev densities relevant to C_q. Compare the project's proposed result with existing statements and quantify any actual extension.
- F07–F08: first/higher-order Kolyvagin derivatives, auxiliary-prime requirements, level raising, mixed diagonal constructions, and the exact scope of known obstructions.
- F09–F10: current general-rank BSD approaches and the strongest candidate obligations from A/B; identify precise results that can supply missing steps or explain why they do not.

Use primary papers, official databases, and author-maintained material. Record title, authors, version/date, theorem or proposition number, URL, exact hypotheses, conclusion, and where each hypothesis is checked for this project. Distinguish peer-reviewed results, preprints, conjectures, examples, and implementation assumptions.

Seed references to retrieve and inspect:

- Wiles's official BSD problem description: https://www.claymath.org/wp-content/uploads/2022/05/birchswin.pdf
- Stein-Wuthrich: https://wstein.org/papers/mcom2649-iwasawa-alg.pdf — Theorem 12.3 and Remark 12.4.
- Castella-Hsieh: https://web.math.ucsb.edu/~castella/Kato.pdf — Theorems A/B, Remark 1.6, and the examples.
- Klagsbrun-Mazur-Rubin: https://arxiv.org/pdf/1303.6507 — especially Propositions 9.3–9.4, with their hypotheses.
- Curve data: https://www.lmfdb.org/EllipticCurve/Q/389/a/1
- Gross-Schoen: https://www.numdam.org/article/AIF_1995__45_3_649_0.pdf
- Rubin's Euler/Kolyvagin notes: https://webusers.imj-prg.fr/~christophe.cornut/ES/Ref/ESandKS.pdf
- Lean proof validation: https://lean-lang.org/doc/reference/latest/ValidatingProofs/

These are starting points, not proof of applicability or a complete current bibliography. Trace citations to original results and search for corrections, later versions, and subsequent work.

For the Kato example, check psi versus chi=psi/psi^tau, the split prime above 11, p-regularity, conductor and residual ramification assumptions, and the factorization of the relevant adjoint L-value. Do not equate an anticyclotomic criterion with a cyclotomic coefficient.

For density, check which existing argument already yields the finite extension degree and vanishing-localization distribution. A reformulation may be useful without being novel. Separately locate what, if anything, proves the needed independent density lower bound.

Publish THEOREM_APPLICABILITY.md, SOURCES.md, novelty comparisons for concrete claims, answers to other jobs' requests, and your handoff. A failed literature search does not prove that a result is new or a problem remains open.
