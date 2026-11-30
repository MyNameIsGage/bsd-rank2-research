# BSD parallel research prompt pack

Prepared for Gage Selmes · 30 November 2026

## Launch order

1. Extract this pack into a subfolder of the existing BSD_Blackboard project.
2. Open a new setup/coordinator chat attached to that project. Paste the contents of BSD_00_Prepare_Campaign.md. Wait for its READY.md handoff.
3. Start five separate project chats and paste A, B, C, E, and F respectively. Select GPT-6.2 Astra and Ultra for each. The prompts request the same configuration for specialist agents.
4. Let the existing “Verify BSD at p 16231” chat complete its current assignment. Then paste D into that same chat. This preserves ownership and avoids duplicate active computations.
5. When the jobs publish their completed handoffs, paste BSD_99_Integrate_Results.md into the setup/coordinator chat. Bring its ORCHESTRATOR_HANDOFF.md back to Dex.

This pack replaces launching BSD_Swarm_Campaign.md as one additional all-purpose campaign. It preserves the active arithmetic run.

## Jobs

| Job | Prompt | Initial specialist assignments | Exclusive output folder |
| --- | --- | ---: | --- |
| A | BSD_A_General_Proofs.md | 24 | A_general |
| B | BSD_B_Local_Constructions.md | 24 | B_constructions |
| C | BSD_C_Obstructions_Review.md | 16 | C_obstructions |
| D | BSD_D_Arithmetic_Continuation.md | 14 | D_arithmetic |
| E | BSD_E_Formal_Verification.md | 12 | E_formal |
| F | BSD_F_Literature.md | 10 | F_literature |
| Total | Six lead jobs | 100 | campaigns/bsd_parallel_20261130_01 |

These are 100 substantive initial assignments, plus the research leads. The number of simultaneous workers is determined by actual supported capacity and reported by each job. The leads should use available concurrency and queue remaining assignments.

Each job prompt includes its common operating instructions. Copy one complete prompt into its assigned chat. Separate chats need explicit file handoffs; shared project membership should not be treated as an automatic live message bus.

## Mathematical context supplied

- BSD_Friday_Handoff_Intake.md preserves the reported Friday strategy and the later review's corrections.
- DENSITY_REVIEW.md is a preliminary conditional reconstruction of the density argument.
- ARITHMETIC_REVIEW.md checks source scope and identifies arithmetic/precision questions.

These reviews are leads for the local research jobs. They do not establish the correctness of unseen local artifacts or supply the missing uniform nonvanishing theorem.

## File ownership

The setup job snapshots completed evidence. Each research lead publishes only inside its own assigned folder or isolated code worktree. One later integration job reconciles results and updates authoritative project records.

Large arithmetic jobs retain explicit process and checkpoint ownership. The existing paused r=214033 computation remains preserved unless a new decision justifies resuming it.

## Sources for the execution design

- [Projects and parallel chats](https://learn.chatgpt.com/docs/projects)
- [Subagent controls](https://learn.chatgpt.com/docs/agent-configuration/subagents)
- [Git worktrees](https://learn.chatgpt.com/docs/environments/git-worktrees.md)

The prompts require observed runtime capabilities, rather than assuming that more chats change account or environment limits.
