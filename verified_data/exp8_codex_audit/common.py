"""Read raw Git objects and invoke the installed PARI/GP offline."""
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
TIP = "aa6df4fb6503fe87399a05e968dc38ad6e6a8dc3"
SIX = "experiments/nontrivial_sha_rank2/"
EIGHT = "experiments/anomalous_prime_census/"


def blob(path, rev=TIP):
    return subprocess.check_output(["git", "show", f"{rev}:{path}"], cwd=HERE)


def gp(program):
    out = subprocess.run([os.environ.get("BSD_GP", "gp"), "-fq", "-s", "768M"],
                         input=program.encode("ascii"), cwd=HERE, capture_output=True,
                         timeout=85, check=True)
    if out.stderr:
        raise RuntimeError(out.stderr.decode(errors="replace"))
    return out.stdout


def save(name, obj):
    (HERE / name).write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n",
                             encoding="utf8", newline="\n")
