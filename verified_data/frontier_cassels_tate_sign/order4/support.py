"""Measure intrinsic size and test for simple witnesses for the transferred norm."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here = Path(__file__).resolve().parent
absolute = json.loads((here / "absolute.json").read_bytes())
tower = json.loads((here / "scalar.json").read_bytes())
inputs = dict(field=absolute["field"], value=absolute["target"], coeff=tower["scalar"],
              hpoly=tower["polynomial12"], apoly=tower["polynomial5"],
              fpoly=tower["relative_source_polynomial"])
gp = os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the GP executable")
program = (here / "support.gp").read_text(encoding="utf8") + "\n"
program += "".join(key + "=" + json.dumps(value) + ";\n" for key, value in inputs.items())

def evaluate(expression):
    run = subprocess.run([gp, "-fq", "-s", "450M"], input=program +
                         f"iferr(print({expression}),e,print(e);quit(1));quit;\n",
                         text=True, capture_output=True, timeout=75)
    if run.returncode or run.stderr.strip():
        raise SystemExit(run.stderr[-800:] + run.stdout[-300:])
    return json.loads(run.stdout)

d, zero, n, den, fd, fn, fden = evaluate("support()")
assert not zero
result = dict(integral_denominator=d, norm=[n, den], factor_columns=["integer", "exponent", "proved prime"],
              factors_denominator=fd, factors_norm_numerator=fn, factors_norm_denominator=fden,
              controls_columns=["p", "nonfifth_rectangles_at_fixed_corner", "[h1,h2,a1,a2,c11,c12,c21,c22,ratio,character]",
                                "rootless f(X)+c specializations", "[h,a,c]"],
              controls=[evaluate(f"obstructions({p})") for p in (240631, 331031)])
(here / "support.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
print(d, result["controls"])
