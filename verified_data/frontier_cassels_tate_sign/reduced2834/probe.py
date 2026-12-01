"""Time a single bounded PARI relative-norm attempt using the smaller generator."""
import json
from pathlib import Path
import subprocess
import time
from pari_input import definitions
from run import GP

code=definitions()+'''iferr(if(polisirreducible(base)!=1 || poldegree(base)!=120 || poldegree(relative)!=5,error("bad input"));print("input_ready");T=rnfisnorminit(base,relative,0);print("init_ready");v=rnfisnorm(T,target,0);print("norm_quotient_one=",v[2]==1);if(v[2]==1,print("preimage=",v[1])),e,print(e));quit(0)
'''
start=time.monotonic()
try:
    cp=subprocess.run([GP,'-fq','-s','400M'],input=code,text=True,capture_output=True,timeout=30)
    result=dict(status='finished',output=cp.stdout.strip(),stderr=cp.stderr.strip(),code=cp.returncode)
except subprocess.TimeoutExpired as ex:
    out=ex.stdout or b''
    if isinstance(out,bytes):out=out.decode(errors='replace')
    result=dict(status='30-second-timeout',output=out.strip())
result['seconds']=round(time.monotonic()-start,2)
(Path(__file__).resolve().parent/'probe.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
print(result)
