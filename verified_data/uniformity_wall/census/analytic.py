"""Replay the existing Hecke evaluator for every positive ordinary regulator in the census."""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from scan import DATA, HERE


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    with (HERE/"regulators.csv").open(encoding="ascii",newline="") as f:
        targets = {int(r["p"]):int(r["valuation"]) for r in csv.DictReader(f)
                   if r["valuation"] and int(r["valuation"])>=1}
    if set(targets)!={16231}:
        raise ValueError(f"the archived cache covers 16231; rebuild tables for changed set {targets}")
    p=16231
    old=DATA/"prime16231"
    with tempfile.TemporaryDirectory() as tmp:
        replay=Path(tmp)/"coefficient.json"
        subprocess.run([sys.executable,"-B","quadrature.py",str(p),"--workers",str(args.workers),
                        "--output",str(replay)],cwd=old,check=True)
        new=json.loads(replay.read_bytes())
    archived=json.loads((old/"certificate_16231.json").read_bytes())
    for key in ("model","p","branch","generator","coarse","correction_mod_p","weighted_sum_mod_p2",
                "precision_modulus","alpha_mod_p2","cache_sha256","full"):
        if new[key]!=archived[key]:
            raise ValueError(f"{key} replay mismatch")
    coefficient=(new["coarse"]+p*new["correction_mod_p"]) % p**2
    if coefficient!=new["weighted_sum_mod_p2"] or coefficient%p or coefficient//p==0 or targets[p]!=1:
        raise ArithmeticError("valuation equality failed")
    log=(old/"independent_moments.log").read_text(encoding="utf-8-sig")
    group=log.split("p=16231 level=389 ",1)[1]
    m=re.search(r"moment_j=(\d+) moment_j_squared=(\d+)",group)
    m1,m2=map(int,m.groups())
    if (m2-m1)*pow(4,-1,p**2)%p**2!=coefficient:
        raise ArithmeticError("archived independent raw moments disagree")
    report=dict(q=p,model=new["model"],ap=128,modulus=p**2,coordinate=new["generator"],
                branch=new["branch"],period="full real Neron",cache_sha256=new["cache_sha256"],
                grouped_coarse=new["coarse"],grouped_correction_over_q_mod_q=new["correction_mod_p"],
                c2_mod_q2=coefficient,analytic_leading_digit=coefficient//p,
                v_c2=1,v_reg_gamma=targets[p],archived_component_moments=[m1,m2],
                partition_count=len(new["pieces"]),workers=new["workers"],python=new["python"],compiler=new["compiler"])
    (HERE/"analytic.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")
    print(f"q={p}; v(c2)=v(Reg_gamma)={targets[p]}; c2={coefficient} mod {p*p}")


if __name__=="__main__":
    main()
