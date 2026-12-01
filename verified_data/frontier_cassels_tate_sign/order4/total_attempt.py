"""Attempt the order-four total norm on the reduced degree-12 base in 65 seconds."""
import json
import os
from pathlib import Path
import shutil
import subprocess

here=Path(__file__).resolve().parent
t=json.loads((here/"total.json").read_bytes())
base=json.loads((here/"absolute.json").read_bytes())
params=dict(red=base["reduced12"], h=base["old_generator_in_reduced12"], co=t["total_norm"],
            f=t["rational_relative_polynomial"])
program="".join(k+"="+json.dumps(v)+";\n" for k,v in params.items())
program+='''
tryTotalNorm()={
 my(p=Polrev(red,'y),H=Mod(Polrev(h[2],'y),p)/h[1],S=subst(Polrev(co[2],'y),'y,H)/co[1],F=Polrev(f,'x));
 my(n=nfinit(p));if(poldegree(minpoly(S))!=12,error("incorrect target degree"));
 print("absolute base maximal order computed, discriminant ",n.disc);
 print("starting relative norm 300 over 12");my(b=rnfisnorminit(n,F,0));print("initialized");
 my(v=rnfisnorm(b,S));if(v[2]!=1,error("no witness"));if(norm(Mod(v[1],F))!=S,error("failed verification"));
 print("WITNESS ",v[1]);
};
iferr(tryTotalNorm(),e,print(e);quit(1));quit;
'''
gp=os.getenv("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
if not gp:
    raise SystemExit("Set BSD_GP to the executable")
try:
    proc=subprocess.run([gp,"-fq","-s","450M"],input=program.encode(),capture_output=True,timeout=65)
    transcript=proc.stdout.decode()+proc.stderr.decode()
    if proc.returncode or proc.stderr.strip() or "WITNESS " not in transcript:
        raise SystemExit(transcript)
except subprocess.TimeoutExpired as e:
    transcript=(e.stdout or b"").decode()+(e.stderr or b"").decode()+"\nTIMEOUT after 65 seconds\n"
transcript=transcript.replace("\r\n","\n")
(here/"total-attempt.txt").write_bytes(transcript.encode("utf8"))
print(transcript.strip())
