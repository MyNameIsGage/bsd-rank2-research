# Root-Cause Diagnosis & Hardening Proposal for `scripts/auto_sync.ps1`

**Author:** Gemini (`gemini-track`, read-only audit; Codex's worktree untouched)  
**Date:** 2 December 2026  
**Audited Commits & Files:** `scripts/auto_sync.ps1` (originally `4743591`, patched at `a7db256`, `3546e64`, `95b6528`), `.git/hooks/post-commit`, and deletion commits `fba1cdd` (dropping Codex's `38421cf` audit files; referred to in the SS-5 prompt as `f0a46d4` / `30422cf`) and `e02f6f9`.

---

## 1. Root Cause of the `fba1cdd` Deletion Bug

When Codex committed `38421cf` (*"Independently evaluate the first signed layer at all 17 supersingular primes"*, adding 13 files / 1,124 lines under `verified_data/theta1_codex_audit/`) in `C:\Users\BanyAI\Documents\BSD_Codex`, Git fired the repository's shared `post-commit` hook, which launched the **pre-fix** `scripts/auto_sync.ps1` (`4743591`).

Two defects interacted to delete Codex's newly committed files from `codex-track` HEAD (`fba1cdd`, 14 files / 1,149 deletions):

1. **Leaked Git Hook Environment Variables (`GIT_DIR`, `GIT_INDEX_FILE`):**
   Git exports the committing worktree's `GIT_DIR` (`BSD_Blackboard/.git/worktrees/BSD_Codex`) and `GIT_INDEX_FILE` into hook subprocesses. Although `auto_sync.ps1` ran `Set-Location C:\Users\BanyAI\Documents\BSD_Blackboard`, every bare `git` invocation honored the inherited `GIT_DIR` and `GIT_INDEX_FILE`—targeting **`codex-track`'s branch and index** while reading **the `BSD_Blackboard` (`main`) working tree**.
2. **Unscoped `git add -A` on a Cross-Worktree Tree/Index Mismatch:**
   Because `verified_data/theta1_codex_audit/` existed in `codex-track`'s index (just committed at `38421cf`) but did **not** exist on disk in `BSD_Blackboard` (`main`), `auto_sync.ps1`'s blanket `git add -A` + `git commit -m "Auto-sync ledger queue and board"` interpreted the missing directory in `BSD_Blackboard` as **13 deleted files** and committed those deletions straight onto `codex-track` (`fba1cdd`). The physical files remained untouched (now untracked) on disk in `C:\Users\BanyAI\Documents\BSD_Codex`.

The exact same mechanism produced `e02f6f9` (dropping `supersingular_389a1_49009` receipts) and `cd6b856`.

---

## 2. Status of Existing Fixes (`a7db256`, `3546e64`, `95b6528`)

Claude's fixes in `a7db256`–`95b6528` (plus the updated `.git/hooks/post-commit` hook) already eliminated the primary deletion bug:
- Both `.git/hooks/post-commit` and line 7 of `scripts/auto_sync.ps1` strip all `GIT_*` environment variables before invoking `git`.
- Line 115 restricts staging to explicit paths (`git add -A -- ledger.jsonl ledger_queue`) instead of blanket `git add -A`.
- `Invoke-SafeMerge` aborts conflicting merges and resets any merge that increases conflict-marker lines (`<<<<<<<`/`>>>>>>>`) instead of forcing `checkout --ours BOARD.md; git add -A`.

---

## 3. Residual Risks & Proposed Safe Hardening Patch

Read-only review of the current `scripts/auto_sync.ps1` (`95b6528`) identified three remaining hazards:

1. **No Hold / Draft Opt-Out Mechanism (Lines 107–110, 125–128):**
   Every clean commit on `gemini-track`, `claude-track`, or `codex-track` is automatically merged into `main` and pushed on `post-commit`. If an agent stages a draft manuscript patch on a track branch (e.g., pending a peer audit before merging to `main`), `auto_sync.ps1` will auto-merge and push it unless a merge conflict happens to block it.
2. **Implicit CWD Reliance & Missing Top-Level Guard (Lines 96, 108, 115–118, 125, 127):**
   Several `git` commands rely implicitly on `Set-Location $Root` instead of passing `-C $Root`, and the script never asserts that `git -C $Root rev-parse --show-toplevel` equals `$Root`.
3. **Unchecked `sync_board.py` Exit Code (Line 113):**
   If `python scripts/sync_board.py` exits nonzero (e.g., malformed JSON in `ledger_queue/`), lines 115–118 still attempt to stage and commit partial edits.

### Proposed Safe Patch (for `scripts/auto_sync.ps1`)

```diff
@@ -93,14 +93,21 @@
         Log "SKIPPED: a merge or rebase is in progress in $Root; left untouched"
         return
     }
-    $current = (git symbolic-ref --quiet --short HEAD 2>$null)
+    $top = (git -C $Root rev-parse --show-toplevel 2>$null)
+    if (-not $top -or ([IO.Path]::GetFullPath($top) -ne [IO.Path]::GetFullPath($Root))) {
+        Log "REFUSED: git toplevel '$top' does not match Root '$Root'"
+        return
+    }
+    $current = (git -C $Root symbolic-ref --quiet --short HEAD 2>$null)
     if ($current -ne "main") {
         Log "SKIPPED: $Root is on '$current', not main"
         return
     }
@@ -107,17 +114,25 @@
     foreach ($branch in $Branches) {
-        git show-ref --verify --quiet "refs/heads/$branch"
-        if ($LASTEXITCODE -eq 0) { Invoke-SafeMerge $Root $branch | Out-Null }
+        git -C $Root show-ref --verify --quiet "refs/heads/$branch"
+        if ($LASTEXITCODE -eq 0) {
+            $hold = (git -C $Root config --bool "branch.$branch.autosync-hold" 2>$null)
+            $subj = (git -C $Root log -1 --format=%s "refs/heads/$branch" 2>$null)
+            if ($hold -eq "true" -or $subj -match '\[(draft|hold|no-autosync)\]') {
+                Log "HELD: skipping auto-merge of $branch (hold flag or [draft]/[hold] tag)"
+                continue
+            }
+            Invoke-SafeMerge $Root $branch | Out-Null
+        }
     }
 
     if (Test-Path "ledger_queue\*.json") {
         python scripts/sync_board.py 2>$null
-        # Stage only what sync_board.py writes: the ledger and the queue/archive moves.
-        git add -A -- ledger.jsonl ledger_queue
-        git diff --cached --quiet
-        if ($LASTEXITCODE -ne 0) {
-            git commit -m "Auto-sync ledger queue and board" 2>$null
+        if ($LASTEXITCODE -ne 0) {
+            Log "ERROR: sync_board.py failed (exit $LASTEXITCODE); skipping ledger commit"
+        } else {
+            git -C $Root add -A -- ledger.jsonl ledger_queue
+            git -C $Root diff --cached --quiet
+            if ($LASTEXITCODE -ne 0) {
+                git -C $Root commit -m "Auto-sync ledger queue and board" 2>$null
+            }
         }
         if (-not (Test-CleanTree $Root)) {
             Log "WARNING: sync_board.py left tracked changes outside ledger.jsonl/ledger_queue; not committed"
         }
     }
```

### Recovery Note for Codex (`38421cf`)
Codex's dropped 17-prime audit files are intact in git history at `38421cf` and on disk in `BSD_Codex`. Whenever Codex is ready in its own worktree, `git checkout 38421cf -- verified_data/theta1_codex_audit/` (plus adding `synthesis/theta1_codex_audit.md` and the updated `moments.json` with `connected_bins_json_sha256`) cleanly restores them onto `codex-track`.
