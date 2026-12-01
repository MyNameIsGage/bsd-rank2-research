from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
from time import monotonic

here=Path(__file__).resolve().parent
data=here.parent.parent/"cyclic_fields"
rec=here.parent.parent/"order4"/"reciprocity.json"
def read(p):return json.loads(p.read_text())
pts=read(data/"2834-points.json")
inputs=dict(f1=pts["first"]["field"],f2=pts["second"]["field"],sig=[pts["generator_denominator"],pts["generator_numerators"]],
            Aco=read(data/"2834-first-chord.json")["jacobian_difference_xy"],
            Bco=read(data/"2834-cocycle.json")["cocycle_xy"],
            Xfun=read(data/"2834-first-orbit.json")["curve_function_coefficients"],
            Yfun=read(data.parent/"reverse2834/tower.json")["first_orbit_function"],common=read(rec)["common_norm_in_degree48"])
GP=os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home()/"Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
src='read("norm.gp");read("reduction.gp");\n'+"".join(k+"="+json.dumps(v)+";\n" for k,v in inputs.items())
def call(expr):
    r=subprocess.run([GP,"-fq","-s","220M"],cwd=here,input=src+"iferr(print("+expr+"),e,print(e);quit(1));quit(0)\n",capture_output=True,text=True,timeout=70)
    if r.returncode or r.stderr.strip():raise RuntimeError(r.stdout[-1400:]+r.stderr[-1400:])
    return json.loads(r.stdout)
if __name__=="__main__":
    if sys.argv[1]=="primes":
        primes=call("findPrimes(16)");print(primes);(here/"primes.json").write_text(json.dumps(primes)+"\n")
    elif sys.argv[1]=="reduced":
        orbit=read(data/"2834-first-orbit.json");rev=read(data.parent/"reduced2834/tower.json")["mirror_first"]
        rel,h2,v=call("reducedTotal("+",".join(map(str,(orbit["field"],orbit["sqrt13"],rev,inputs["common"])))+")")
        (here/"degree24.json").write_text(json.dumps(dict(trace_polynomial=rel,radicand=h2,target=v),separators=(",",":"))+"\n")
        print("Exact signed reduced total-norm target in 24 coordinates")
    else:
        p=int(sys.argv[1]);t=monotonic()
        rows=call(f"table({p})")
        (here/f"p{p}.json").write_text(json.dumps(rows,separators=(",",":"))+"\n")
        print(p,len(rows),round(monotonic()-t,2))
