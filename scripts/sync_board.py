#!/usr/bin/env python3
import argparse, json, shutil, subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LEDGER_PATH = ROOT / "ledger.jsonl"
QUEUE_DIR = ROOT / "ledger_queue"
ARCHIVE_DIR = QUEUE_DIR / "archived"
TRACKS = ["codex-track", "claude-track", "gemini-track"]

def run(cmd, check=True):
    print(f"$ {' '.join(cmd)}")
    return subprocess.run(cmd, cwd=ROOT, check=check, text=True)

def load_existing_ids():
    ids = set()
    if not LEDGER_PATH.exists():
        return ids
    with LEDGER_PATH.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                obj = json.loads(line)
                if "id" in obj:
                    ids.add(obj["id"])
    return ids

def process_queue():
    ARCHIVE_DIR.mkdir(parents=True, exist_ok=True)
    existing_ids = load_existing_ids()
    queued_files = sorted(p for p in QUEUE_DIR.glob("*.json") if p.is_file())
    if not queued_files:
        print("No queued ledger files found in ledger_queue/.")
        return 0
    added = 0
    with LEDGER_PATH.open("a", encoding="utf-8", newline="\n") as out:
        for qfile in queued_files:
            raw = json.loads(qfile.read_text(encoding="utf-8"))
            entries = raw if isinstance(raw, list) else [raw]
            for entry in entries:
                if "id" not in entry or "date" not in entry:
                    raise ValueError(f"{qfile.name} missing required 'id' or 'date' field")
                if entry["id"] in existing_ids:
                    continue
                out.write(json.dumps(entry, separators=(",", ":"), ensure_ascii=False) + "\n")
                existing_ids.add(entry["id"])
                added += 1
                print(f"Appended '{entry['id']}' from {qfile.name}")
            shutil.move(str(qfile), str(ARCHIVE_DIR / qfile.name))
    return added

def merge_tracks():
    for branch in TRACKS:
        res = subprocess.run(["git", "rev-parse", "--verify", branch], cwd=ROOT, capture_output=True, text=True)
        if res.returncode == 0:
            run(["git", "merge", "--no-edit", branch])

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--merge", action="store_true")
    parser.add_argument("--push", action="store_true")
    args = parser.parse_args()
    if args.merge:
        merge_tracks()
    added = process_queue()
    if args.push:
        status = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        if status or added > 0:
            run(["git", "add", "ledger.jsonl", "ledger_queue", "BOARD.md"])
            run(["git", "commit", "-m", f"Sync board and append {added} queued ledger entries"])
        run(["git", "pull", "--rebase", "origin", "main"])
        run(["git", "push", "origin", "main"])

if __name__ == "__main__":
    main()