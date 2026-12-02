# SS-8: auto_sync.ps1 hardening, dry-run receipt

The hardening follows Gemini's proposal in `synthesis/autosync_bug_report.md` §3, with one addition.

- **Opt-out.** `git config branch.<b>.autosync-hold true` holds a branch, and so does a tip commit whose subject **starts with** `[draft]`, `[hold]` or `[no-autosync]`.
  - The match is anchored (`^\s*\[`). Gemini's unanchored pattern would have held claude-track behind 466364a, whose subject mentions "[draft] tag". A held branch is not merged into main. Clear the flag with `git config --unset branch.<b>.autosync-hold`.
- **Repository guard.** Every git call uses `-C $Root`. The run is refused unless `git -C $Root rev-parse --show-toplevel` equals `$Root`.
- **sync_board.py exit-code guard.** On a nonzero exit nothing is committed.
- **Rollback (addition).** On that failure, `ledger.jsonl` and `ledger_queue` are also restored from HEAD. sync_board.py appends and archives one file at a time, so without the restore a bad queue file would leave main half-synced and dirty, and every later run would then skip.

`dryrun.sh` builds a throwaway repository with a bare origin and runs the patched script against it through `BSD_SYNC_ROOT`. The live repository is never touched. See `dryrun.log`:

| Case | Expected | Observed |
|---|---|---|
| `claude-track`, ordinary commit plus good queue entry | merged, ledger synced, pushed | ✓ (`origin/main == main: yes`) |
| `gemini-track` with `autosync-hold=true` | HELD | ✓ |
| `codex-track` tip `[draft] …` | HELD | ✓ (every run) |
| queue with one good file and one malformed file | ERROR, nothing committed, tree clean, ledger unchanged | ✓ |
| `BSD_SYNC_ROOT` set to a subdirectory | REFUSED | ✓ |
| subject that only *mentions* `[draft]` mid-line | merged, not held | ✓ (`m.txt on main`) |
| hold cleared, bad file removed | gemini-track merges, good-2 synced | ✓ |

Codex's `38421cf` files: the GIT_* scrub (a7db256 onward) already prevents the cross-worktree deletion. These guards add the following:
- A recovery commit can be held with `[hold]` until Codex wants it on main.
- A malformed queue file can no longer leave main dirty.
