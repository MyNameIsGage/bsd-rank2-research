"""Bound each GP job and reject diagnostics even on GP exit status zero."""
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def gp(program, timeout=84):
    proc = subprocess.run(
        [os.environ.get("BSD_GP", "gp"), "-fq", "-s", "1024M"],
        input=program + '\nprint("END")\n', cwd=ROOT, timeout=timeout,
        text=True, capture_output=True, encoding="utf-8", errors="replace",
    )
    if proc.returncode or proc.stderr.strip() or not proc.stdout.endswith("END\n"):
        raise RuntimeError(proc.stdout[-1200:] + proc.stderr[:1500])
    return proc.stdout[:-4]


if __name__ == "__main__":
    for name in sys.argv[1:]:
        out = gp(f'read("{name}.gp");')
        print(out[:1500])
        (ROOT / f"{name}.txt").write_text(out, encoding="utf-8")
