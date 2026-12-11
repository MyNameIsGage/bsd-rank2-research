"""Rebuild receipts in a temporary directory, publishing them only after all checks."""
import argparse
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def execute(folder, argv, stats):
    start = time.perf_counter()
    r = subprocess.run(argv, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=85, check=False)
    text = r.stdout.decode("utf8", "replace").replace("\r", "").strip()+"\n"
    stats.append({"job": " ".join(Path(str(a)).name for a in argv[1:]),
                  "seconds": round(time.perf_counter()-start, 4)})
    require(r.returncode == 0, text)
    return text


def run(folder, gp, exhaustive):
    stats = []
    outputs = []
    for script, marker in [("layers","PASS all GP layers"),("oms107","elapsed_ms="),("audit","PASS audit")]:
        text = execute(folder, [gp, "-fq", "-s", "128M", HERE/(script+".gp")], stats)
        require(marker in text, text[-1500:])
        require(not re.search(r"\*\*\*\s+at top-level", text), text[-1500:])
        if script == "oms107":
            require(("OMS_STOP" in text and "stack overflows" in text) or "OMS_DONE" in text, text)
        elif script == "audit":
            pred = json.loads(next(s[8:] for s in text.splitlines() if s.startswith("PREDICT ")))
        outputs.append(script+".txt")
        (folder/outputs[-1]).write_text(text, encoding="utf8", newline="\n")
        print(script, "OK",stats[-1]["seconds"],flush=True)
    py = [sys.executable,"-B"]
    print(execute(folder, py+[HERE/"rows.py"], stats),flush=True)
    outputs.append("rows.json")
    data = json.loads((folder/"rows.json").read_text())["cases"]
    require([a["connected"] for a in data[0]["layers"]] == [0,4,20,9], "secondary regression")
    layers = data[-1]["layers"]
    require([a["full"] for a in layers] == [64,38,1669,8491], "target regression")
    require(pred == [a["full"] for a in layers[2:]], "height mismatch, diagnostic only")
    if exhaustive:
        for i in range(1,54,14):
            print(execute(folder,py+[HERE/"exhaustive.py",str(i),str(min(i+14,54))],stats),flush=True)
        print(execute(folder,py+[HERE/"exhaustive.py","merge"],stats))
        outputs.append("exhaustive.json")
    statsfile = "timing.json" if not exhaustive else "timing_full.json"
    (folder/statsfile).write_text(json.dumps(dict(python=platform.python_version(),
        system=platform.system(), arch=platform.machine(), jobs=stats),indent=2)+"\n",encoding="utf8")
    for name in outputs+[statsfile]:
        shutil.copyfile(folder/name, HERE/name)
    print("PASS", outputs+[statsfile])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.getenv("GP") or os.getenv("BSD_GP") or "gp")
    parser.add_argument("--exhaustive",action="store_true",help="also walk every paired 107^5 cusp")
    args = parser.parse_args()
    gp = shutil.which(args.gp)
    require(gp, "Set GP or pass --gp with the path to PARI/GP")
    with tempfile.TemporaryDirectory() as directory:
        run(Path(directory),str(Path(gp).resolve()),args.exhaustive)
