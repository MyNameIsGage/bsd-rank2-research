#!/bin/sh
# Dry-run of the hardened auto_sync.ps1 on a throwaway repo with a bare origin.
set -e
SRC=/c/Users/BanyAI/Documents/BSD_Claude
T=/c/Users/BanyAI/AppData/Local/Temp/claude/049bf3e090d16447/34ff2fc1-f082-47ac-97c0-931bdbb694fa/scratchpad/ss8_sync_test
rm -rf "$T"; mkdir -p "$T"; cd "$T"
git init -q -b main work
cd work
git config user.email t@t; git config user.name t
mkdir -p scripts ledger_queue/archived
cp "$SRC/scripts/auto_sync.ps1" "$SRC/scripts/sync_board.py" scripts/
echo '{"id":"seed","date":"2026-12-02"}' > ledger.jsonl
echo "# BOARD" > BOARD.md; touch ledger_queue/archived/.keep
git add -A; git commit -qm seed
git clone -q --bare . ../origin.git; git remote add origin ../origin.git; git fetch -q origin
# claude-track: ordinary commit + a good queue entry -> should merge and sync
git checkout -qb claude-track; echo a > a.txt; echo '{"id":"good-1","date":"2026-12-02"}' > ledger_queue/2026-12-02_good.json
git add -A; git commit -qm "normal work"
# gemini-track: hold flag
git checkout -q main; git checkout -qb gemini-track; echo g > g.txt; git add -A; git commit -qm "gemini work"
git config --bool branch.gemini-track.autosync-hold true
# codex-track: [draft] subject
git checkout -q main; git checkout -qb codex-track; echo c > c.txt; git add -A; git commit -qm "[draft] codex manuscript patch"
git checkout -q main
run() { BSD_SYNC_ROOT="$1" BSD_SYNC_WORKTREES="C:\\nonexistent" powershell.exe -NoProfile -ExecutionPolicy Bypass -File "$(cygpath -w "$T/work/scripts/auto_sync.ps1")"; }
echo "== run 1: normal + held + draft"
run "$(cygpath -w "$T/work")"
cat .git/auto_sync.log; : > .git/auto_sync.log
echo "main files: $(git ls-files | tr '\n' ' ')"
echo "ledger: $(tr '\n' ' ' < ledger.jsonl)"
echo "origin/main == main: $( [ "$(git rev-parse main)" = "$(git -C ../origin.git rev-parse main)" ] && echo yes || echo no)"
echo "== run 2: bad queue file (second file malformed, first good)"
git checkout -q claude-track; git merge -q main
echo '{"id":"good-2","date":"2026-12-02"}' > ledger_queue/2026-12-02_a_good.json
echo '{"id": broken' > ledger_queue/2026-12-02_b_bad.json
git add -A; git commit -qm "queue with a bad file"; git checkout -q main
before=$(git rev-parse HEAD)
run "$(cygpath -w "$T/work")"
cat .git/auto_sync.log; : > .git/auto_sync.log
echo "tracked tree clean: $( [ -z "$(git status --porcelain --untracked-files=no)" ] && echo yes || echo no)"
echo "ledger: $(tr '\n' ' ' < ledger.jsonl)"
echo "== run 3: Root pointed at a subdirectory"
run "$(cygpath -w "$T/work/scripts")"
cat .git/auto_sync.log
echo "== run 4: a subject that only MENTIONS [draft] mid-line must not hold the branch"
: > .git/auto_sync.log
git checkout -q claude-track; echo m > m.txt; git add -A; git commit -qm "harden script (hold flag / [draft] tag)"; git checkout -q main
run "$(cygpath -w "$T/work")"
cat .git/auto_sync.log
echo "m.txt on main: $(git ls-files m.txt)"
echo "== clear hold, rerun: gemini-track should merge now"
: > .git/auto_sync.log
git config --unset branch.gemini-track.autosync-hold
git checkout -q claude-track; git rm -q ledger_queue/2026-12-02_b_bad.json; git commit -qm "drop bad file"; git checkout -q main
run "$(cygpath -w "$T/work")"
cat .git/auto_sync.log
echo "main files: $(git ls-files | tr '\n' ' ')"
echo "ledger: $(tr '\n' ' ' < ledger.jsonl)"
