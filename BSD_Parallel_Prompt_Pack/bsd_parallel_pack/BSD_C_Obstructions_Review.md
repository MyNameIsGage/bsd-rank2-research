# Prompt C — Density and obstruction audits

Initial specialist assignments: 16.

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

## Your assignment: prove the criterion's scope and test the constructions

Own campaigns/bsd_parallel_20261130_01/C_obstructions. Launch 16 initial assignments: two independent tasks in each area below, with one reconstructing the proposed argument and one looking for a missing hypothesis or counterexample.

- C01–C02: the identification C_q ≅ Sha[q]. Verify saturation/torsion, exact local target dimensions, and that the Mordell-Weil image spans the full relevant Selmer localization image.
- C03–C04: Poitou-Tate comparison for relaxation at A_q and r. Identify the dual strict-at-A_q group and prove the image-annihilator relation with exact pairings.
- C05–C06: the finite extension cut out by restrictions of C_q to G_(K_q), restriction injectivity, and the degree/density formula.
- C07–C08: the weaker threshold implication using one nonzero restricted class; test the minimal irreducibility assumptions and failed hypotheses.
- C09–C10: ray-field intersections, Frobenius constraints, and the conversion between different density denominators.
- C11–C12: integral residues, first/second/two-prime derivatives, identity versus nonidentity unipotent Frobenius, and admissible-prime conditions.
- C13–C14: exact scope of the reported level-raising and equal-factor diagonal obstructions, including what changes for mixed projectors or a different coefficient module.
- C15–C16: independent audits of the strongest concrete candidate supplied by A or B; begin with the Friday uniformity/finite-exception inference if new candidates are not yet available.

Start from DENSITY_REVIEW.md as a preliminary reconstruction to challenge. Write F_C for the field fixed by the common kernel of C_q restricted to G_(K_q). Test first the formula

delta_q = 1 / [F_C : K_q],

where delta_q is the relative density of surjective residue maps among all K_q-split primes. Then prove or correct the additional assumptions needed for [F_C:K_q]=q^(2 dim C_q).

Separately test whether restriction injectivity on C_q and irreducibility of E[q] suffice for

C_q nonzero => delta_q <= q^(-2).

This weaker implication may support the desired threshold without the exact exponent formula. It does not produce an independent lower bound. Compare the argument with the primary literature identified by F, including Klagsbrun-Mazur-Rubin, Propositions 9.3–9.4.

For any claimed “zero of two directions” result, name the construction, its source representation and fields, the comparison map, and the conditions under which vanishing is proved. Preserve valid obstructions while avoiding an unsupported universal no-go statement.

Distinguish full Sha finiteness, prime-primary finiteness, and prime-primary triviality. Prove the transition from rational p-adic Selmer dimension to finite primary Sha only with the required comparison theorem and cofiniteness facts; include every exceptional prime, especially 2.

Deliver a corrected DENSITY_CRITERION.md with hypotheses and proof, OBSTRUCTION_MAP.md, targeted reviews/counterexamples, and your handoff. Review proposed results by reconstructing the mathematics, not by voting among agents.
