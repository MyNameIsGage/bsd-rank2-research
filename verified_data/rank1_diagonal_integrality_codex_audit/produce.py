"""Independent PARI producer. No peer files or external data packages."""
import json
import os
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
GP = os.getenv("GP_EXE", r"C:\Users\BanyAI\Documents\Codex\2026-11-27\g\work\cyclotomic-tools\bin\gp.exe")
CASES = [(2,11,3), (2,17,3), (139,5,4), (139,7,3), (139,11,3), (139,13,3)]


def execute(name, tail="", prefix=""):
    inp = prefix + "\n" + (HERE / name).read_text() + "\n" + tail + "\n"
    r = subprocess.run([GP, "-fq", "-s", "128M"], text=True, input=inp,
                       capture_output=True, timeout=80, check=True, cwd=HERE)
    if r.stderr.strip():
        raise RuntimeError(r.stderr)
    return r.stdout.splitlines()


def produce():
    data = {}
    for d, p, depth in CASES:
        rows = execute("brandt.gp", f"tower({d},{p},{depth});")
        records = {}
        for row in rows:
            k, s = row.split(' ', 1)
            records.setdefault(k, []).append(json.loads(s))
        header = {k: records.pop(k) for k in ["weights", "hecke", "phi"]}
        assert data.setdefault("module", header) == header
        assert len(records["values"]) == depth * (3 if d == 139 else 1)
        data[f"{d}-{p}"] = records
        print(d,p,sum(len(row[2]) for row in records["values"]),flush=True)
    (HERE / "vertices.json").write_text(json.dumps(data, separators=(",", ":"))+"\n")


if __name__ == "__main__":
    produce()
