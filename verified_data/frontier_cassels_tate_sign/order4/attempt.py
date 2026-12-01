"""Attempt a bounded generic norm solve on the transferred equation."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
here=Path(__file__).resolve().parent
d=json.loads((here/"absolute.json").read_bytes())
prog="q=Polrev("+str(d["field"])+",y);f=Polrev("+str(d["relative"])+",x);\n"
prog+="c=Mod(Polrev("+str(d["target"][1])+",y),q)/"+str(d["target"][0])+";\n"
prog+='iferr(print("starting base nfinit");n=nfinit(q);print("base maximal order, field discriminant ",n.disc);print("starting relative norm initializer 300 over 60");s=rnfisnorminit(n,f,0);print("initialized");r=rnfisnorm(s,c);if(r[2]!=1,error("no witness"));if(norm(Mod(r[1],f))!=c,error("field norm"));print("WITNESS ",r[1]),e,print(e);quit(1));quit;\n'
gp=os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    sys.exit("Set BSD_GP to the executable")
try:
    proc=subprocess.run([gp,"-fq","-s","800M"],input=prog.encode(),capture_output=True,timeout=70)
except subprocess.TimeoutExpired as exc:
    print((exc.stdout or b"").decode().strip())
    print("TIMEOUT at 70 seconds")
    sys.exit(2)
print(proc.stdout.decode().strip())
if proc.stderr:
    print(proc.stderr.decode().strip())
sys.exit(proc.returncode or int(bool(proc.stderr)))
