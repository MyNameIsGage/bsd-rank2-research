"""End-to-end commands, frozen-depth controls, and replay regression tests."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from pari import require
from benchmark import render

HERE = Path(__file__).resolve().parent
CERTS = HERE/"certificates"
# (curve, prime, precision, degree, backend, direct check, residue, status)
CASES = [
    ("389a1",5,2,2,"exact",True,24,"certified"),
    ("389a1",5,3,None,"auto",True,49,"certified"),
    ("389a1",11,3,None,"auto",True,1252,"certified"),
    ("709a1",7,2,None,"auto",True,0,"vanishing_modulus"),
    ("709.a1",7,3,None,"auto",True,98,"certified"),
    ("709a1",7,3,2,"exact",True,98,"certified"),
    ("446.a1",7,2,None,"exact",True,7,"certified"),
    ("446d1",7,3,None,"exact",True,105,"certified"),
    ("446d1",7,3,2,"fricke",True,105,"certified"),
    ("664a1",7,2,None,"auto",True,18,"certified"),
    ("664a1",7,3,None,"auto",True,116,"certified"),
    ("[0,0,0,-19,34]",5,2,None,"auto",True,21,"certified"),
    ("5077a1",7,2,None,"exact",True,30,"certified"),
    ("5077a1",7,3,None,"auto",True,226,"certified"),
    ("18562c1",7,2,None,"fricke",False,15,"certified"),
    ("234446a1",7,2,None,"fricke",False,21,"certified"),
    ("37.a1",5,3,None,"auto",True,71,"certified"),
    ("389a1",3,3,4,"auto",True,25,"inconclusive"),
    ("389a1",5,2,5,"auto",True,11,"inconclusive"),
    ("389a1",5,3,5,"auto",True,111,"inconclusive"),
    ("446d1",5,3,None,"auto",True,30,"inconclusive"),
    ("1141a1",5,3,None,"auto",True,0,"vanishing_modulus"),
    ("389a1",389,2,None,"auto",False,None,"unsupported"),
    ("389a1",107,3,None,"auto",False,None,"unsupported"),
    ("11a1",5,2,None,"auto",False,None,"unsupported"),
]
# The grid must also work away from the optimal quotient.
for model,prime,residue in [
    ("11a1",7,12),("11.a1",7,11),("[0,-1,1,0,0]",7,22),
    ("[1,0,1,4,-6]",13,148),("[1,0,1,-1,0]",13,162),
    ("[1,0,1,-171,-874]",13,106),("[1,0,1,-36,-70]",13,148),
    ("[1,0,1,-11,12]",13,162),("[1,0,1,-2731,-55146]",13,106)]:
    CASES.append((model,prime,2,None,"fricke",True,residue,"certified"))


def call(args,gp,code=0):
    cmd = [sys.executable,"-B",str(HERE/"hecke_row.py"),"--timeout","70"]
    if gp:
        cmd.extend(["--gp",gp])
    proc = subprocess.run(cmd+args,text=True,capture_output=True,timeout=80)
    require(proc.returncode==code,(args,proc.stderr,proc.stdout[:200]))
    return proc


def run(gp,write=False):
    summary = {}
    for i,(curve,p,k,r,engine,direct,expected,status) in enumerate(CASES,1):
        args = [curve,"-p",str(p),"--mod",f"p{k}","--engine",engine,"--json"]
        if r is not None:
            args.extend(["-r",str(r)])
        if direct:
            args.append("--direct")
        proc = call(args,gp,2 if status=="unsupported" else 0)
        data = json.loads(proc.stdout)
        result = data["conclusion"]
        out = data.get("integral",{})
        require(result["status"]==status and out.get("c_r")==expected,(args,result))
        if status=="certified":
            require(result["upper_bound"]==0 and result["sha_p_primary_trivial_certified"],args)
        else:
            require(not result["sha_p_primary_trivial_certified"],args)
        if direct:
            require(out["direct"]==out["coefficients"]==out["from_stirling"],args)
        if data.get("bsd",{}).get("available"):
            require(data["bsd"]["product"]==expected,args)
        if status=="unsupported":
            reason = {389:"bad_reduction",107:"supersingular",5:"nonintegral_plus_symbol"}[p]
            require(result["reasons"]==[reason],args)
        if curve=="1141a1":
            require(not data["hypotheses"]["tamagawa_unit"],args)
        if curve=="446d1" and p==5:
            require(not data["hypotheses"]["nonanomalous"],args)
        if r in (4,5):
            require(not out["lower_moments_zero"] and out["functional_modulus"]>p**k,args)
        N = data["curve"]["conductor"]
        name = f"{i:02d}_N{N}_p{p}_mod{k}.json"
        if write:
            CERTS.mkdir(exist_ok=True)
            (CERTS/name).write_text(proc.stdout,encoding="utf8",newline="\n")
        else:
            require(json.loads((CERTS/name).read_text(encoding="utf8"))==data, "drift "+name)
        summary[name] = dict(curve=curve,p=p,k=k,r=data.get("degree"),
                             engine=data.get("symbols",{}).get("method"),
                             direct=direct,c=expected,status=status)
        print(name,status,expected,flush=True)
    require({x.name for x in CERTS.glob("*.json")}==set(summary),"untracked certificate")
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        # This file is an external local catalogue. The label isn't a bundled alias.
        (folder/"alllabels.00000-09999").write_text("11 a 3 11 a 3\n",encoding="ascii")
        (folder/"allgens.00000-09999").write_text("11 a 3 [0,-1,1,0,0] 0 [5] [0:0:1]\n",encoding="ascii")
        dest = folder/"check.json"
        call(["--curve","11.a3","-p","7","--ecdata",tmp,"--output",str(dest)],gp)
        cert = json.loads(dest.read_text(encoding="utf8"))
        scaled = call(["[0,1/4,1/8,-1/8,0]","-p","5","--direct","--json"],gp)
        require(json.loads(scaled.stdout)["integral"]["c_r"]==24,"rational model")
        require(cert["integral"]["c_r"]==22,"label mapping")
        call(["--replay",str(dest)],gp)
        cert["integral"]["c_r"] += 1
        dest.write_text(json.dumps(cert),encoding="utf8")
        require("differs" in call(["--replay",str(dest)],gp,2).stderr,"tamper check")
    for bad in (["389a1","-p","9"], ["389a1","-p","2"], ["[0,1,1,0,true]","-p","7"],
                ["389a1;quit","-p","5"], ["[0,0,0,0,0]","-p","5"],
                ["664a1","-p","7","--engine","fricke"]):
        call(bad,gp,2)
    record = json.loads((HERE/"benchmark.json").read_text(encoding="utf8"))
    require((HERE/"BENCHMARK.md").read_text(encoding="utf8")==render(record),"benchmark table")
    print("PASS",dict(Counter(x["status"] for x in summary.values())))
    if write:
        (HERE/"suite.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf8",newline="\n")
    else:
        require(json.loads((HERE/"suite.json").read_text(encoding="utf8"))==summary,"suite drift")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp")
    parser.add_argument("--write",action="store_true",help="replace receipts after successful cases")
    args = parser.parse_args()
    run(args.gp,args.write)
