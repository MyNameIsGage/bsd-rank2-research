from pathlib import Path
import json
import os
import shutil
import subprocess
import sys

here=Path(__file__).resolve().parent
row,pick=map(int,sys.argv[1:])
records=[]
for path in (here.parent/"cyclic_fields").glob("196794-height*.json"):
    for item in json.loads(path.read_text()):
        if item["row"]==row:
            records.extend(item["small_sections"])
small=sorted({r["disc"]:r for r in records}.values(),key=lambda r:abs(r["disc"]))
r=small[pick]
compact=0 if (row,pick)==(8,1) else 1
src='read("descent.gp");\nrankTwo([1,-1,0,-672055191,-6705708066275],Polrev('+str(r["reduced"])+",'z),Vec(factor(196794)[,1]),0,"+str(compact)+");\nquit;\n"
gp=os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home()/"Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
out={"row":row,"pick":pick,"record":r}
try:
    t=subprocess.run([gp,"-fq","-s","720M"],input=src,capture_output=True,text=True,cwd=here,timeout=70)
    out["result"]=t.stdout.splitlines()
    if t.returncode or t.stderr or out["result"][-1:]!=["PASS"]:
        out["error"]=t.stderr.strip()
except subprocess.TimeoutExpired as e:
    out["status"]="70-second timeout"
    out["result"]=(e.stdout or b"").decode().splitlines()
(here/f"alternate-{row}-{pick}.json").write_text(json.dumps(out,separators=(",",":"))+"\n")
print(row,pick,out.get("status",out.get("error",""))[-140:],out["result"][-2:])
