"""Convert the new norm equation to one absolute base polynomial in PARI."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here=Path(__file__).resolve().parent
data=json.loads((here/"scalar.json").read_bytes())
args=dict(field12=data["polynomial12"],second=data["polynomial5"],target=data["scalar"])
source=(here.parent/"cyclic_fields/norm.gp").read_text(encoding="utf8")+"\n"+(here/"absolute.gp").read_text(encoding="utf8")
program=source+"\n"+"".join(k+"="+json.dumps(v)+";\n" for k,v in args.items())+"iferr(print(absolute()),e,print(e);quit(1));quit;\n"
gp=os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the executable")
p=subprocess.run([gp,"-fq","-s","500M"],input=program,capture_output=True,text=True,timeout=75)
if p.returncode or p.stderr.strip():
    raise SystemExit(p.stderr+p.stdout[-500:])
red,h,field,target,a,v=json.loads(p.stdout)
result=dict(reduced12=red,old_generator_in_reduced12=h,field=field,target=target,second_root=a,
            reduced12_root=v,relative=data["relative_source_polynomial"])
(here/"absolute.json").write_text(json.dumps(result,separators=(",",":"))+"\n",encoding="utf8")
print("degree",len(field)-1,"max coefficient digits",max(len(str(abs(c))) for c in field))
