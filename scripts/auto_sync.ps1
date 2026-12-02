$ErrorActionPreference = "Continue"
$env:BSD_AUTO_SYNCING = "1"
# Launched from a post-commit hook, this process inherits GIT_DIR / GIT_INDEX_FILE /
# GIT_WORK_TREE ... of the worktree that committed. Every git call below would then
# act on that worktree's branch and index while reading the main checkout's files.
# That is how e02f6f9, fba1cdd, 6b95d5e and cd6b856 happened. Drop them all.
Get-ChildItem Env: | Where-Object { $_.Name -like 'GIT_*' } | ForEach-Object { Remove-Item "Env:$($_.Name)" -ErrorAction SilentlyContinue }
# Overridable for testing on a scratch clone; defaults are the live setup.
$Root = if ($env:BSD_SYNC_ROOT) { $env:BSD_SYNC_ROOT } else { "C:\Users\BanyAI\Documents\BSD_Blackboard" }
$Worktrees = if ($env:BSD_SYNC_WORKTREES) { $env:BSD_SYNC_WORKTREES -split ';' } else {
    @("C:\Users\BanyAI\Documents\BSD_Codex", "C:\Users\BanyAI\Documents\BSD_Codex_2", "C:\Users\BanyAI\Documents\BSD_Claude", "C:\Users\BanyAI\Documents\BSD_Gemini") }
$Branches = @("codex-track", "codex-track-2", "claude-track", "gemini-track")
$GitDir   = (git -C $Root rev-parse --absolute-git-dir 2>$null)
if (-not $GitDir) { exit 0 }
$LockFile = "$GitDir\auto_sync.lock"
$LogFile  = "$GitDir\auto_sync.log"
# Conflict-marker lines as git writes them (the ======= separator is too common to use).
$MarkerPattern = '^(<<<<<<<|>>>>>>>)( |$)'

# Safety rules (2 Dec 2026):
#  * never `git add -A` on the whole tree: with a stale or foreign index it turns newly
#    added files into committed deletions (e02f6f9, fba1cdd);
#  * never commit a conflicted merge: abort it, log it, and leave it for an agent
#    (the old `checkout --ours BOARD.md; add -A` path committed conflict markers);
#  * never abort somebody else's in-progress merge/rebase, and never move main by force.
# Outcomes are logged to .git/auto_sync.log (CONFLICT / REFUSED / SKIPPED lines).

function Log($msg) { "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] $msg" | Out-File -Append $LogFile -Encoding UTF8 }

function Test-CleanTree($dir) {
    # Tracked files only: untracked files are never staged by this script.
    $s = git -C $dir status --porcelain --untracked-files=no
    return [string]::IsNullOrWhiteSpace(($s -join ""))
}

function Get-MarkerCount($dir, $rev, $path) {
    $content = git -C $dir show "${rev}:$path" 2>$null
    if ($LASTEXITCODE -ne 0 -or -not $content) { return 0 }
    return @($content | Select-String -Pattern $MarkerPattern).Count
}

# Files changed between $from and $to that gained conflict-marker lines.
function Get-NewMarkerFiles($dir, $from, $to) {
    $hits = @()
    foreach ($f in (git -C $dir diff --name-only --diff-filter=AM $from $to)) {
        if (-not $f) { continue }
        if ((Get-MarkerCount $dir $to $f) -gt (Get-MarkerCount $dir $from $f)) { $hits += $f }
    }
    return $hits
}

# Merge $ref into the branch checked out at $dir (whose tracked tree is clean). On a
# conflict, or if the merge would add conflict-marker lines, undo it and return $false.
function Invoke-SafeMerge($dir, $ref) {
    $before = (git -C $dir rev-parse HEAD).Trim()
    git -C $dir merge --no-edit $ref 2>$null | Out-Null
    if ($LASTEXITCODE -ne 0) {
        $conflicts = (git -C $dir diff --name-only --diff-filter=U) -join ", "
        git -C $dir merge --abort 2>$null
        Log "CONFLICT merging $ref in ${dir}: aborted, nothing committed. Files: $conflicts"
        return $false
    }
    $after = (git -C $dir rev-parse HEAD).Trim()
    if ($after -ne $before) {
        $bad = Get-NewMarkerFiles $dir $before $after
        if ($bad.Count -gt 0) {
            git -C $dir reset --keep $before 2>$null
            Log "REFUSED merge of $ref in ${dir}: it adds conflict markers to $($bad -join ', '); reset to $before"
            return $false
        }
    }
    return $true
}

$acquired = $false
for ($i = 0; $i -lt 30; $i++) {
    try {
        $fs = [System.IO.File]::Open($LockFile, [System.IO.FileMode]::CreateNew, [System.IO.FileAccess]::Write, [System.IO.FileShare]::None)
        $fs.Close()
        $acquired = $true
        break
    } catch {
        Start-Sleep -Seconds 2
    }
}
if (-not $acquired) { exit 0 }

try {
    Set-Location $Root
    Log "Auto-sync started"

    if ((Test-Path "$GitDir\rebase-merge") -or (Test-Path "$GitDir\rebase-apply") -or (Test-Path "$GitDir\MERGE_HEAD")) {
        Log "SKIPPED: a merge or rebase is in progress in $Root; left untouched"
        return
    }
    $current = (git symbolic-ref --quiet --short HEAD 2>$null)
    if ($current -ne "main") {
        Log "SKIPPED: $Root is on '$current', not main"
        return
    }
    if (-not (Test-CleanTree $Root)) {
        $dirty = (git status --porcelain --untracked-files=no | Select-Object -First 10) -join "; "
        Log "SKIPPED: $Root has uncommitted tracked changes (possibly files left behind after main's ref moved); nothing committed. First entries: $dirty"
        return
    }

    foreach ($branch in $Branches) {
        git show-ref --verify --quiet "refs/heads/$branch"
        if ($LASTEXITCODE -eq 0) { Invoke-SafeMerge $Root $branch | Out-Null }
    }

    if (Test-Path "ledger_queue\*.json") {
        python scripts/sync_board.py 2>$null
        # Stage only what sync_board.py writes: the ledger and the queue/archive moves.
        git add -A -- ledger.jsonl ledger_queue
        git diff --cached --quiet
        if ($LASTEXITCODE -ne 0) {
            git commit -m "Auto-sync ledger queue and board" 2>$null
        }
        if (-not (Test-CleanTree $Root)) {
            Log "WARNING: sync_board.py left tracked changes outside ledger.jsonl/ledger_queue; not committed"
        }
    }

    git fetch origin main 2>$null
    if (Invoke-SafeMerge $Root "origin/main") {
        git push origin main 2>$null
        if ($LASTEXITCODE -ne 0) { Log "PUSH FAILED (origin/main may have moved); will retry on the next run" }
    } else {
        Log "Not pushing: origin/main could not be merged cleanly"
    }

    foreach ($wt in $Worktrees) {
        if ((Test-Path $wt) -and (Test-CleanTree $wt)) {
            $wtGit = (git -C $wt rev-parse --absolute-git-dir 2>$null)
            if ($wtGit -and -not (Test-Path "$wtGit\MERGE_HEAD") -and -not (Test-Path "$wtGit\rebase-merge")) {
                Invoke-SafeMerge $wt "main" | Out-Null
            }
        }
    }

    Log "Auto-sync finished"
} finally {
    Remove-Item -Force $LockFile -ErrorAction SilentlyContinue
}
