"""Exact Manin mixed sums with one 76-second wall-clock budget across GP and .NET."""
import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("q", type=int)
    ap.add_argument("low", type=int)
    ap.add_argument("high", type=int)
    ap.add_argument("--gp", required=True)
    args = ap.parse_args()
    plan = HERE / (args.label + "-plan.md")
    files = [plan, HERE / "extended.gp", HERE / "manin.ps1", Path(__file__)]
    r = dict(plan=plan.name, q=args.q, ordinary_order_primes=args.low, higher_order_primes=args.high,
             timeout_seconds=76, sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    start = time.monotonic()
    raw = []
    def run(cmd, **opts):
        result = subprocess.run(cmd,capture_output=True,text=True,timeout=76-(time.monotonic()-start),**opts)
        raw.append(result.stdout + result.stderr)
        if result.returncode or "***" in result.stderr:
            raise RuntimeError(f"incomplete process, exit {result.returncode}")
        return result.stdout
    try:
        env = {**os.environ, "PROBE_Q":str(args.q), "PROBE_LOW":str(args.low), "PROBE_HIGH":str(args.high)}
        out = run([args.gp,"-fq","-s","192M",str(HERE/"extended.gp")],env=env)
        if not out.rstrip().endswith("done"):
            raise ValueError("GP incomplete")
        def read(text, key):
            return [json.loads(x[len(key)+1:]) for x in text.splitlines() if x.startswith(key+" ")]
        local = sorted(read(out, "local"))
        q = args.q
        r.update(gp_version=read(out,"version")[0],local=local,
                 local_columns=["l","order","root","x","y","tate_log","reduced_pairing"])
        # Two entire direct modular-symbol sums from pre-existing q=5,7 GP records.
        controls = [[41,61,6,2,5],[113,673,3,5,7]]
        previous = []
        for label,L,T in [("P1",41,61),("P2",113,673)]:
            doc = json.loads((HERE / (label+"-receipt.json")).read_bytes())
            item = next(i for i in doc["pairs"] if (i["l"],i["t"])==(L,T))
            previous.append(item["mixed_integer"])
            roots = {a[0]:a[2] for a in doc["local"]}
            controls[len(previous)-1][2:4]=[roots[L],roots[T]]
        selected = []
        pair_area = 0
        for A,B in itertools.combinations(local,2):
            area=A[0]*B[0]
            if area<=90000000 and pair_area+area<=220000000:
                selected.append((A,B))
                pair_area+=area
        if not selected:
            raise ValueError("no pairs below the preregistered work bound")
        commands = controls + [[a[0],b[0],a[2],b[2],q] for a,b in selected]
        lines = [read(out,"table")[0],[q,len(commands)]] + commands
        csharp = run(["pwsh","-NoLogo","-NoProfile","-NonInteractive","-File",str(HERE/"manin.ps1")],
                     input="".join(",".join(map(str,line))+"\n" for line in lines))
        vals = read(csharp,"pair")
        if len(vals)!=len(commands) or [v[2] for v in vals[:2]]!=previous:
            raise ValueError("direct exact integer controls or pair count failed")
        r.update(direct_gp_controls=vals[:2], selected_area=pair_area,pairs=[])
        for (A,B),(l,t,H,delta) in zip(selected,vals[2:]):
            if (l,t)!=(A[0],B[0]) or delta!=H%q:
                raise ValueError("row misalignment")
            det=(A[3]*B[4]-B[3]*A[4])%q
            base=A[5]*B[5]*det*det%q
            r["pairs"].append(dict(l=l,t=t,mixed_integer=H,det=det,delta=delta,predicted=2*base%q,
                                   ratio=delta*pow(base,-1,q)%q if base else None,match=delta==2*base%q))
        r["status"]="complete"
    except subprocess.TimeoutExpired as exc:
        raw.append((exc.stdout or b"").decode(errors="replace")+(exc.stderr or b"").decode(errors="replace"))
        r["status"]="timeout"
    except Exception as exc:
        r.update(status="failure",error=str(exc))
    r["elapsed_seconds"]=round(time.monotonic()-start,3)
    (HERE/(args.label+"-raw.txt")).write_text("\n".join(raw), encoding="utf-8")
    (HERE/(args.label+"-receipt.json")).write_text(json.dumps(r,indent=2)+"\n",encoding="ascii")
    print(r["status"],r["elapsed_seconds"],r.get("error",""),r.get("local"),r.get("pairs"),raw[-1][-120:])
    raise SystemExit(r["status"]!="complete")

if __name__=="__main__":
    main()
