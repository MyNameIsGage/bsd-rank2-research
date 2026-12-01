"""Contract the norm of the four geometric cochains into their degree-12 base."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here = Path(__file__).resolve().parent
base = here.parent
def read(s):
    return json.loads((base/s).read_bytes())

fields=read("cyclic_fields/2834-points.json")
orbit=read("cyclic_fields/2834-first-orbit.json")
data=read("order4/scalar.json")
params=dict(first=fields["first"]["field"],second=fields["second"]["field"],quartic=fields["quartic"],
            sigmaA=[fields["generator_denominator"],fields["generator_numerators"]],
            f24=orbit["field"],sqrtD=orbit["sqrt13"],cn=read("order4/reciprocity.json")["common_norm_in_degree48"],
            hpoly=data["polynomial12"],t60=data["scalar"])
src="\n".join((base / p).read_text(encoding="utf8") for p in
              ("cyclic_fields/norm.gp","reduced2834/reduce.gp","order4/compute.gp","order4/total.gp"))
gp=os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the executable")
def call(expr):
    assignments="".join(k+"="+json.dumps(v)+";\n" for k,v in params.items())
    proc=subprocess.run([gp,"-fq","-s","400M"],input=src+"\n"+assignments+
                        f"iferr(print({expr}),e,print(e);quit(1));quit;\n",
                        capture_output=True,text=True,timeout=75)
    if proc.returncode or proc.stderr.strip():
        raise SystemExit(proc.stderr[-800:]+proc.stdout[-400:])
    return json.loads(proc.stdout)
params["steps"]=call("firstSteps(first)")
co,n,m,p6,parts,f25=call("totalTransfer()")
assert m==29
result=dict(base_polynomial=data["polynomial12"],total_norm=co,scalar_degree=n,
            base_degree=12,source_degree=300,source_generators=[params["first"],params["second"]],
            pairing_multiplier=m%5,original_rational_from_moved_sum_over_K=2,
            rational_relative_polynomial=f25,phase_base_polynomial=p6,
            phase_trace_norm_and_xi_squared=parts,phase_source_and_base_degrees=[150,6])
(here/"total.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
print("base degree 12, total source degree 300; target degree",n,"multiplier",m)
