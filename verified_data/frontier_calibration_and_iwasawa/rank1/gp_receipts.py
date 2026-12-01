"""Recompute the geometry, height and smaller-conductor controls with an 80 s cap."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import subprocess
from time import monotonic

HERE = Path(__file__).resolve().parent


def main(executable):
    for name in ["geometry","controls","height"]:
        start = monotonic()
        run = subprocess.run([executable,"-fq","-s","500M",str(HERE/f"{name}.gp")],
                             cwd=HERE,text=True,capture_output=True,timeout=80,check=True)
        lines = run.stdout.splitlines()
        if run.stderr or lines[-1] != "PASS":
            raise RuntimeError(run.stderr + run.stdout)
        if name!="controls":
            (HERE/f"{name}.txt").write_text(run.stdout,encoding="utf8")
            continue
        receipt = {"deadline_seconds":80,"seconds":round(monotonic()-start,3),"point":[],"direct":[]}
        for line in lines[:-1]:
            key,value = line.split(" ",1)
            value = json.loads(value)
            if key=="prefix":
                receipt["prefix_sha256"] = hashlib.sha256(struct.pack("<1000i",*value)).hexdigest()
            elif key in ("point","direct"):
                receipt[key].append(value)
            else:
                receipt[key] = value
        (HERE/"controls.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gp")
    main(parser.parse_args().gp)
