"""One specified auxiliary pair, using fresh PARI symbols and the calibrated Manin kernel."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def run_pair(args):
    q,l,t=args.q,args.l,args.t
    plan=HERE/(args.label+"-plan.md")
    files=[plan,HERE/"extended.gp",HERE/"fixed_pair.gp",HERE/"manin.ps1",Path(__file__)]
    receipt=dict(q=q,l=l,t=t,plan=plan.name,timeout_seconds=76,
                 sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    began=time.monotonic()
    raw=[]
    def run(cmd,text,**kwargs):
        proc=subprocess.run(cmd,input=text,text=True,capture_output=True,
                            timeout=76-(time.monotonic()-began),**kwargs)
        raw.append(proc.stdout+proc.stderr)
        if proc.returncode or "***" in proc.stderr:
            raise RuntimeError(f"process error {proc.returncode}")
        return proc.stdout
    def rows(text,key):
        return [json.loads(s.split(" ",1)[1]) for s in text.splitlines() if s.startswith(key+" ")]
    try:
        # Reuse the complete definition of datum() while omitting extended.gp's sweep driver.
        gplib=(HERE/"extended.gp").read_text(encoding="utf-8").split("exportdata(p,nLow,nHigh) =",1)[0]
        gp=run([args.gp,"-fq","-s","192M"],gplib+(HERE/"fixed_pair.gp").read_text(encoding="utf-8"),
               env={**os.environ,"PROBE_Q":str(q),"PROBE_L":str(l),"PROBE_T":str(t)})
        if not gp.rstrip().endswith("done"):
            raise ValueError("incomplete GP output")
        A,B=rows(gp,"local")
        if [A[0],B[0]]!=[l,t]:
            raise ValueError("local primes differ from pre-registration")
        det=(A[3]*B[4]-A[4]*B[3])%q
        weight=A[5]*B[5]*det*det%q
        receipt.update(local=[A,B],det=det,predicted=2*weight%q,gp_version=rows(gp,"version")[0],
                       local_columns=["prime","order","primitive_root","p","q","tate_log","reduced_pairing"])
        commands=[]
        controls=[]
        for label,s,v in [("P1",41,61),("P2",113,673)]:
            doc=json.loads((HERE/(label+"-receipt.json")).read_bytes())
            H=next(r["mixed_integer"] for r in doc["pairs"] if (r["l"],r["t"])==(s,v))
            controls.append(H)
            roots={r[0]:r[2] for r in doc["local"]}
            commands.append([s,v,roots[s],roots[v],doc["q"]])
        commands.append([l,t,A[2],B[2],q])
        payload=[rows(gp,"table")[0],[q,len(commands)]]+commands
        cs=run(["pwsh","-NoProfile","-NonInteractive","-File",str(HERE/"manin.ps1")],
               "".join(",".join(map(str,r))+"\n" for r in payload))
        computed=rows(cs,"pair")
        if len(computed)!=3 or controls != [r[2] for r in computed[:2]]:
            raise ValueError("direct integer controls failed")
        L,T,H,delta=computed[2]
        if [L,T]!=[l,t] or delta!=H%q:
            raise ValueError("malformed result")
        receipt.update(status="complete",direct_controls=computed[:2],mixed_integer=H,delta=delta,
                       ratio=delta*pow(weight,-1,q)%q if weight else None,match=delta==2*weight%q)
    except subprocess.TimeoutExpired as exc:
        raw.append((exc.stdout or b"").decode(errors="replace")+(exc.stderr or b"").decode(errors="replace"))
        receipt["status"]="timeout"
    except Exception as exc:
        receipt.update(status="failure",error=str(exc))
    receipt["elapsed_seconds"]=round(time.monotonic()-began,3)
    (HERE/(args.label+"-raw.txt")).write_text("\n".join(raw),encoding="utf-8")
    (HERE/(args.label+"-receipt.json")).write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    print({k:v for k,v in receipt.items() if k not in ("sha256","local_columns","direct_controls")})
    return receipt["status"]=="complete"


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("label")
    for field in ("q","l","t"):
        parser.add_argument(field,type=int)
    parser.add_argument("--gp",required=True)
    raise SystemExit(not run_pair(parser.parse_args()))
