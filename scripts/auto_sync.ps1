$ErrorActionPreference = "Continue"
$env:BSD_AUTO_SYNCING = "1"
$Root = "C:\Users\BanyAI\Documents\BSD_Blackboard"
$LockFile = "$Root\.git\auto_sync.lock"
$LogFile  = "$Root\.git\auto_sync.log"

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
    "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] Auto-sync started" | Out-File -Append $LogFile -Encoding UTF8

    if (Test-Path "$Root\.git\rebase-merge") { git rebase --abort 2>$null }
    if (Test-Path "$Root\.git\MERGE_HEAD")   { git merge --abort 2>$null }
    git checkout -B main 2>$null

    foreach ($branch in @("codex-track", "codex-track-2", "claude-track")) {
        git show-ref --verify --quiet "refs/heads/$branch"
        if ($LASTEXITCODE -eq 0) {
            git merge --no-edit $branch 2>$null
            if ($LASTEXITCODE -ne 0) {
                git checkout --ours BOARD.md 2>$null
                if (Test-Path "synthesis\discovery_log.md") {
                    (Get-Content "synthesis\discovery_log.md") | Where-Object { $_ -notmatch '^(<<<<<<<|=======|>>>>>>>)' } | Set-Content "synthesis\discovery_log.md" -Encoding UTF8
                }
                git add -A
                git commit -m "Auto-merge $branch into main" 2>$null
            }
        }
    }

    if (Test-Path "ledger_queue\*.json") {
        python scripts/sync_board.py 2>$null
        git add -A
        git diff --cached --quiet
        if ($LASTEXITCODE -ne 0) {
            git commit -m "Auto-sync ledger queue and board" 2>$null
        }
    }

    git fetch origin main 2>$null
    git merge --no-edit origin/main 2>$null
    if ($LASTEXITCODE -ne 0) {
        git checkout --ours BOARD.md 2>$null
        if (Test-Path "synthesis\discovery_log.md") {
            (Get-Content "synthesis\discovery_log.md") | Where-Object { $_ -notmatch '^(<<<<<<<|=======|>>>>>>>)' } | Set-Content "synthesis\discovery_log.md" -Encoding UTF8
        }
        git add -A
        git commit -m "Auto-merge origin/main" 2>$null
    }
    git push origin main 2>$null

    foreach ($wt in @("C:\Users\BanyAI\Documents\BSD_Codex", "C:\Users\BanyAI\Documents\BSD_Codex_2", "C:\Users\BanyAI\Documents\BSD_Claude")) {
        if (Test-Path $wt) {
            $dirty = git -C $wt status --porcelain
            if ([string]::IsNullOrWhiteSpace($dirty)) {
                git -C $wt merge --no-edit main 2>$null
            }
        }
    }

    "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] Auto-sync finished" | Out-File -Append $LogFile -Encoding UTF8
} finally {
    Remove-Item -Force $LockFile -ErrorAction SilentlyContinue
}
