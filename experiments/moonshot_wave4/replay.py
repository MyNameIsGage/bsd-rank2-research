"""Regenerate every arithmetic receipt without overwriting it. One 85 s cap per job."""
import sys
import subprocess
import json
from tame import HERE, CASES

assert __debug__

def invoke(*args):
    res=subprocess.run([sys.executable,"-B","-u",*args],cwd=HERE,timeout=85,
                       capture_output=True,text=True)
    if res.returncode or res.stderr:
        raise RuntimeError((args,res.returncode,res.stderr))
    return res.stdout.strip()

def match(job,text):
    assert text==(HERE/f"{job}.txt").read_text().strip(),job
    print("match",job,flush=True)

if __name__=="__main__":
    for name in CASES:
        invoke("tame.py",name,"--check")
        print("match",name,flush=True)
    for job in ("screen","audit","sign","shadow","local"):
        cmd=f"import tame; s=tame.HERE.joinpath('{job}.gp').read_text().removesuffix('quit\\n'); print('\\n'.join(tame.run_gp(s)))"
        match(job,invoke("-c",cmd))
    assert json.loads(invoke("calibrate.py"))==json.loads((HERE/"calibrate.json").read_text())
    print("match calibrate",flush=True)
    match("summary",invoke("verify.py"))
    print("PASS arithmetic replay and saved Lean audit checks")
