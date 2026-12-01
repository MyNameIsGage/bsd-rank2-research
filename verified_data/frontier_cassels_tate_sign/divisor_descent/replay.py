"""Specialize the two archived marked chord points. PARI/GP does the arithmetic."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "cyclic_fields"

def read(name):
    return json.loads((SOURCE / name).read_text())

data = read("2834-points.json")
inputs = [data["first"]["field"], data["second"]["field"], data["quartic"],
          read("2834-first-chord.json")["jacobian_difference_xy"],
          read("2834-cocycle.json")["cocycle_xy"]]
gp = os.environ.get("BSD_GP") or shutil.which("gp") or shutil.which("gp.exe") or str(
    Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
mode = next((name for name in ("inert", "imageWitness", "sieve") if "--" + name in sys.argv), "probe")
program = "\n".join((HERE / name).read_text() for name in ("chord.gp", "sieve.gp", "inert.gp"))
cmd = "iferr(print(" + mode + "(" + repr(inputs) + ")),e,print(e);quit(1));quit(0)\n"
run = subprocess.run([gp, "-fq", "-s", "80M"], timeout=75, text=True,
                     input=program + "\n" + cmd,
                     capture_output=True)
if run.returncode or run.stderr.strip():
    raise RuntimeError((run.stdout, run.stderr))
values = json.loads(run.stdout)
if mode == "sieve":
    weights = ["u+v", "u-v", "u*v", "u^2+v^2", "u^2-v^2", "u^2+u*v+v^2", "(u-v)^2", "1+u+v", "x(A)", "y(A)", "1/(u-v)", "slope(A,T)"]
    rows = []
    for weight, diagonal, tested, degrees, witness in values[1]:
        data = dict(off_diagonal=weights[weight-1], diagonal=["0", "1", "u", "u^2"][diagonal-1], places_tested=tested, surviving_proper_factor_degrees=degrees)
        if witness:
            data["irreducibility_witness"] = dict(zip(["prime", "a", "b", "characteristic_polynomial_descending"], witness))
        rows.append(data)
    print(json.dumps(dict(places_in_order=values[0], candidates=rows), indent=2))
    sys.exit(0)
if mode == "imageWitness":
    print(json.dumps(dict(zip(["minimal_ainvs", "c4", "discriminant", "transvection_prime_and_valuation", "good_prime_trace_and_discriminant_mod_5"], values)), indent=2))
    sys.exit(0)
if mode == "inert":
    print(json.dumps([dict(zip(["prime", "cocycle_roots", "characteristic_polynomial_descending", "factor_degrees"], row)) for row in values], indent=2))
    sys.exit(0)
rows = [dict(zip(["prime", "row11_roots", "cocycle_roots", "evaluation_point",
                  "checked_constants", "checked_cocycle_relations", "all_ones_rank",
                  "scalar_shift_min_rank", "characteristic_polynomial_descending",
                  "characteristic_polynomial_irreducible", "eigenvalues", "factor_degrees"], row)) for row in values]
print(json.dumps(rows, indent=2))
