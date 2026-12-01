"""Run the non-Galois norm initialization and verify any returned preimage."""
import subprocess
import time
from pari_input import definitions
from run import GP, write

source=definitions()+"""
attempt()={
  if(poldegree(base)!=40||!polisirreducible(base)||!target,error("invalid input"));
  print("input_ready");
  my(S=rnfisnorminit(base,relative,0));print("init_ready");
  my(r=rnfisnorm(S,target));print("residual_is_one=",r[2]==1);
  if(r[2]==1,if(norm(Mod(r[1],relative))!=target,error("preimage verification"));print("preimage=",r[1]));
};
iferr(attempt(),e,print(e);quit(1));quit(0)
"""
started=time.monotonic()
try:
    proc=subprocess.run([GP,"-fq","-s","256M"],input=source,text=True,capture_output=True,timeout=60)
    receipt=dict(status="finished" if not proc.returncode else "GP error",output=proc.stdout.strip(),stderr=proc.stderr.strip())
except subprocess.TimeoutExpired as ex:
    out=ex.stdout or b""
    receipt=dict(status="60-second timeout",output=out.decode().strip() if isinstance(out,bytes) else out.strip())
receipt["seconds"]=round(time.monotonic()-started,2)
write("probe",receipt)
print(receipt)
