from pathlib import Path
import json
import os
import shutil
import subprocess
import sys

here=Path(__file__).resolve().parent
def read(path):return json.loads(path.read_text())
def one(n,owner,xx):
    short=n==2834
    E=[1,-1,1,-8109,-279017] if short else [1,-1,0,-672055191,-6705708066275]
    F=[1,0,0,-607,5721] if short else [1,-1,0,234,256]
    mod=read(here.parent/("models196/fisher2834.json" if short else "models196/fisher.json"))["rows"]
    rows=([11,5] if short else [8,2])
    marks=([[4,1],[3,1]] if short else [[1,0],[0,4]])
    maps=[]
    for line in (here.parent/"pairing"/f"map-{n}.txt").read_text().splitlines():
        if line.startswith(("x_E(phi(T)) = ","Y_E(phi(T))/Y_F(T) = ")):
            maps.append(line.split(" = ",1)[1])
    args=[n,mod[rows[owner]-1],xx["field" if short else "quintic"],xx["point_numerators"],
          xx["denominator" if short else "point_den"],marks[owner],marks[1-owner],E,F]
    formula="weights("+",".join([*map(str,args),*maps])+")"
    src='read("kummer.gp");\niferr(print('+formula+'),e,print(e);quit(1));quit(0)\n'
    gp=os.environ.get("BSD_GP") or shutil.which("gp") or str(Path.home()/"Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe")
    r=subprocess.run([gp,"-fq","-s","250M"],cwd=here,input=src,capture_output=True,text=True,timeout=70)
    if r.returncode or r.stderr.strip():raise RuntimeError(r.stdout[-1300:]+r.stderr[-1300:])
    rank,rc=json.loads(r.stdout)
    return dict(n=n,field_owner=rows[owner],owner_mark=marks[owner],other_mark=marks[1-owner],rank=rank,tate_rows=rc)
if __name__=="__main__":
    x=read(here.parent/"cyclic_fields/2834-points.json")
    y=read(here.parent/"cyclic196/points.json")
    ans=[one(2834,0,x["first"]),one(2834,1,x["second"]),one(196794,0,y[0]),one(196794,1,y[1])]
    (here/"kummer.json").write_text(json.dumps(ans,separators=(",",":"))+"\n")
    print([(r["n"],r["field_owner"],r["rank"],[p[0] for p in r["tate_rows"]]) for r in ans])
