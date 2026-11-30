"""Cross-check all Cartier traces and sigma determinants using PARI/GP and reconcile the old range."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

from scan import ARCHIVE, HERE, LIMIT, digest, primes


def gp_run(gp, code):
    p = subprocess.run([gp,"-fq","-s","96M","--default","parisizemax=2500000000"],
                       input=code+"\nquit(0)\n",text=True,capture_output=True)
    if p.returncode or any("***" in line and "Warning:" not in line for line in p.stderr.splitlines()):
        raise RuntimeError(f"GP failed: {p.stdout[-250:]} {p.stderr[-900:]}")
    return [json.loads(x) for x in p.stdout.splitlines()]


def csv_rows(path):
    with path.open(encoding="ascii",newline="") as f:
        return list(csv.DictReader(f))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--outdir",type=Path,default=HERE)
    args = parser.parse_args()
    rows = csv_rows(args.outdir/"regulators.csv")
    qs = primes()
    if [int(r["q"]) for r in rows] != qs:
        raise ValueError("missing or duplicate primes")
    E = "E=ellinit([0,1,1,-2,0]);P=[[0,0],[1,0]];\n"
    tr = gp_run(args.gp,E+f"a=ellan(E,{LIMIT});forprime(p=5,{LIMIT},print([p,a[p]]));")
    if tr != [[int(r["q"]),int(r["a_q"])] for r in rows]:
        raise ValueError("PARI traces")
    previous = csv_rows(ARCHIVE/"sigma.csv")
    previous_reg = csv_rows(ARCHIVE/"census"/"regulators.csv")
    for old,old_r,z in zip(previous,previous_reg,rows[:len(previous)],strict=True):
        for a,b in [("q","q"),("a_q","a_q"),("reduction","reduction"),("E2_mod_q","E2_mod_q"),
                    ("h_gamma_P_mod_q2","height_P"),("h_gamma_Q_mod_q2","height_Q"),
                    ("h_gamma_PplusQ_mod_q2","height_PplusQ")]:
            if old[a]!=z[b]:
                raise ValueError(f"overlap at {z['q']}, {a}")
        if old["reduction"]=="ordinary" and old["reg_gamma_mod_q2"]!=z["R_scaled"]:
            raise ValueError(f"determinant overlap at {z['q']}")
        if old_r["valuation"]!=z["valuation"]:
            raise ValueError(f"valuation overlap at {z['q']}")
    rows = [r for r in rows if r["valuation"]]
    source = (HERE/"controls.gp").read_text(encoding="utf-8-sig")
    anomalous = {z["q"]:z for z in json.loads((args.outdir/"anomalous.json").read_bytes())}
    def batch(group):
        cmd = [source,E]
        for r in group:
            cmd.append(f"iferr(projected(E,P,{r['q']},{r['E2_mod_q']},"
                       f"{int(r['reduction']=='anomalous')}),e,print(e);quit(1));")
        values = gp_run(args.gp,"\n".join(cmd))
        if len(values)!=len(group):
            raise ValueError("missing PARI heights")
        for r,(p,hs,det) in zip(group,values,strict=True):
            if p!=int(r["q"]) or det!=int(r["R_scaled"]):
                raise ValueError(f"PARI determinant at {p}")
            if r["reduction"]=="ordinary":
                expected=[int(r[k]) for k in ("height_P","height_Q","height_PplusQ")]
            else:
                expected=anomalous[p]["scaled_gram_at_lift_0"]
            if hs!=expected:
                raise ValueError(f"PARI projected Gram at {p}")
        return values
    groups=[rows[i:i+1000] for i in range(0,len(rows),1000)]
    encoded=hashlib.sha256()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(batch,groups):
            for z in result:
                encoded.update((json.dumps(z,separators=(",",":"))+"\n").encode("ascii"))
    cases = [r for r in rows if r["valuation"] not in ("-2","-3","-4","-1","0")]
    control = []
    for r in cases:
        [reg] = gp_run(args.gp,source+"\n"+E+f"iferr(canonical(E,P,{r['q']}),e,print(e);quit(1));")
        p,v,lead,err,e2 = reg
        if p!=int(r["q"]) or v<1 or lead%p==0 or err<=v or e2!=int(r["E2_mod_q"]):
            raise ValueError(f"direct canonical Frobenius regulator at {p}")
        if (p**v*lead)%(p*p)!=int(r["R_scaled"]):
            raise ValueError(f"canonical digits at {p}")
        control.append(dict(q=p,valuation=v,unit_mod_q2=lead,absolute_error_exponent=err,
                            E2_mod_q_from_Frobenius=e2))
    version = gp_run(args.gp,"print(version());")[0]
    check = dict(pari_version=version, independent_ellan_traces=len(tr), arch_overlap_prime_rows=len(previous),
                 pari_projected_regulators=len(rows),slope_independent_screens=len(rows),
                 sha256_projected_jsonl=encoded.hexdigest(),
                 reduction_checked=dict(Counter(r["reduction"] for r in rows)),direct_frobenius_controls=control,
                 regulator_csv_sha256_lf=digest(args.outdir/"regulators.csv"))
    (args.outdir/"checks.json").write_text(json.dumps(check,indent=2)+"\n",encoding="ascii")
    print(json.dumps(check))


if __name__ == "__main__":
    main()
