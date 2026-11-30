# Multi-Agent Collaboration Rules (Codex, Claude, Gemini)

You are collaborating in a shared mathematical research repository (`MyNameIsGage/bsd-rank2-research`) alongside two peer AI agents (Codex, Claude, Gemini).

## 1. Worktree Isolation (CRITICAL)
- Never work directly in `C:\Users\BanyAI\Documents\BSD_Blackboard` (`main`).
- Each agent operates in its own linked Git worktree and branch:
  - **Codex:** `C:\Users\BanyAI\Documents\BSD_Codex` (`codex-track`)
  - **Claude:** `C:\Users\BanyAI\Documents\BSD_Claude` (`claude-track`)
  - **Gemini:** `C:\Users\BanyAI\Documents\BSD_Gemini` (`gemini-track`)
- Keep all new scripts and receipts inside `verified_data/<task_slug>/` and reports under `synthesis/<task_slug>.md` so branches merge cleanly without conflicts.

## 2. Shared Task Board (`BOARD.md`)
- Before starting work, read `BOARD.md` and `RESEARCH_STATE.md`.
- Claim tasks by moving them under `## IN PROGRESS` with your agent tag (`[CODEX]`, `[CLAUDE]`, or `[GEMINI]`).
- When a proof, sweep, or derivation finishes, move it to `## READY FOR CROSS-AUDIT` so one of the other two agents can independently verify it without copying code from `verified_data/`.

## 3. Collision-Free Ledger Protocol (`ledger_queue/`)
- **DO NOT** append directly to `ledger.jsonl` from parallel worktrees.
- Write a single JSON file to `ledger_queue/YYYY-MM-DD_<agent>_<slug>.json` matching the exact schema of `ledger.jsonl`.
- Run `python scripts/sync_board.py --merge --push` from `main` to validate queued entries, append them to `ledger.jsonl`, and push.

## 4. Verification & Epistemic Standards
- Never claim a theorem or congruence is proved unless every step is checked and external preprint dependencies are explicitly flagged.
- Never call a numerical check verified unless you actually executed it in PARI/GP (`gp.exe`), Python, C, or Lean 4.
- Commit your worktree branch cleanly (`git add <your_paths> && git commit -m "..."`) at the end of every task.