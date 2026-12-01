"""Verify the full independent row and range receipts without native compilation."""
import argparse
import collections
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import zlib

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[3]
OUTPUT=HERE


def require(ok,detail):
    if not ok:
        raise ValueError(str(detail))


def read_rows(name):
    return [json.loads(line) for line in (OUTPUT/name).read_bytes().splitlines()]


def totals(matrix,q):
    return [sum(matrix),sum(i//q*v for i,v in enumerate(matrix)),
            sum(i%q*v for i,v in enumerate(matrix)),sum((i//q)*(i%q)*v for i,v in enumerate(matrix))]


def verify():
    summary=json.loads((OUTPUT/"summary.json").read_bytes())
    controls=json.loads((OUTPUT/"controls.json").read_bytes())
    require(controls==summary["controls"] and controls["total_cusps"]==8960, "control coverage")
    require(controls["controls_with_n_above_int32_max"]>0 and
            controls["sampled_numerators_above_int32_max"]>0,"integer-boundary controls")
    raw=subprocess.check_output(["git","show",summary["input"]],cwd=REPO)
    require(hashlib.sha256(raw).hexdigest()==summary["source_blob_sha256"],"source fingerprint")
    original={}
    for group in json.loads(raw)["runs"]:
        for r in group["scan"]+group["extra"]:
            original[r["q"],r["l1"],r["l2"]]=r
    archived=zlib.decompress((OUTPUT/"integer_bins.json.zlib").read_bytes())
    require(hashlib.sha256(archived).hexdigest()==summary["matrix_archive_uncompressed_sha256"],
            "matrix fingerprint")
    matrices={tuple(r["key"]):r["bins"] for r in json.loads(archived)}
    windows=collections.defaultdict(list)
    maximum=0
    for r in read_rows("windows.jsonl"):
        q,l,m,a,b=r["range"]
        windows[q,l,m].append((a,b,r))
        require(0<r["elapsed_seconds"]<summary["deadline_per_window"],r["range"])
        maximum=max(maximum,r["elapsed_seconds"])
    rows=read_rows("rows.jsonl")
    require(len(rows)==len(original)==len(matrices)==len(windows)==140,"140 rows")
    require(set(original)==set(matrices)==set(windows)=={tuple(r["key"]) for r in rows},"grid")
    with (HERE.parent/"L-pairs.csv").open(encoding="utf-8") as file:
        tates={(int(r["q"]),int(r["l"]),int(r["m"])):int(r["full_predicted"])
               for r in csv.DictReader(file)}
    require(set(tates)==set(original),"Tate predictions")
    count=0
    certificates=0
    for row in rows:
        key=tuple(row["key"]);q,l,m=key
        parts=sorted(windows[key]);matrix=matrices[key];reference=original[key]
        require(len(matrix)==q**2 and len(parts)==row["chunks"],(key,"shape"))
        mixed=totals(matrix,q)
        require(mixed==[row["constant"],row["left_linear"],row["right_linear"],row["D"]],(key,"matrix moments"))
        require(hashlib.sha256(json.dumps(matrix,separators=(",",":")).encode()).hexdigest()==
                row["matrix_sha256"],(key,"row fingerprint"))
        require(mixed==list(map(sum,zip(*(part["moments"] for _,_,part in parts)))),
                (key,"window moments"))
        end=1
        for a,b,part in parts:
            require(a==end and a<b and b-a<=summary["window_size"],(key,"contiguous windows"))
            require(part["units"]==2*(b-a-((b-1)//l-(a-1)//l)-((b-1)//m-(a-1)//m)),(key,a,"units"))
            end=b
        require(end==(l*m-1)//2+1 and sum(p["units"] for _,_,p in parts)==row["full_units"]==
                (l-1)*(m-1),(key,"full-unit coverage"))
        require(mixed[0]==reference["sum_bins"]==0 and
                [i%q for i in mixed[:3]]==[reference[k] for k in ("m_const","m_lin1","m_lin2")],
                (key,"lower moments"))
        require(mixed[3]==reference["D"] and mixed[3]%q==reference["D_mod_q"] and
                row["full_digit"]==tates[key]==reference["kim_full_period_mod_q"]==
                (mixed[3]*pow(2,-1,q))%q,(key,"integer and Tate prediction"))
        if "bins" in reference:
            independent=json.loads((HERE.parent/f"B{q}-result.json").read_bytes())
            require(matrix==sum(reference["bins"],[])==sum(independent["bins"],[]), "certificate matrix")
            certificates+=1
        count+=row["full_units"]
    require(certificates==5 and count==summary["full_units"] and
            maximum==summary["largest_elapsed_seconds"] and
            sum(map(len,windows.values()))==summary["intervals"],"summary")
    print(f"Verified 140 exact symbols, {summary['intervals']} windows, {count} full units and five certificate matrices.")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--output",type=Path,default=HERE)
    OUTPUT=ap.parse_args().output.resolve()
    verify()
