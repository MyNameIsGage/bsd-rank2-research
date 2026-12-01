"""Run local_images.gp on every admissible prime recorded in kurihara_pairs.json (Claude, 2026-12-01).
usage: python run_local_images.py GP  -> local_images.log"""
import json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "kurihara_pairs.json")))
L = [[r["q"], a["l"]] for r in d["runs"] for a in r["admissible"]]
prog = "L=" + json.dumps(L) + ";\n" + open(os.path.join(HERE, "local_images.gp")).read()
out = subprocess.run([sys.argv[1], "-q", "-s", "256M"], input=prog, text=True, capture_output=True, check=True)
open(os.path.join(HERE, "local_images.log"), "w").write(out.stdout)
print(out.stdout.count("LAM "), "primes")
