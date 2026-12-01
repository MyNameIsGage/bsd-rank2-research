"""Fresh sequential GP replay of the ten archived doubled rank-zero controls."""
import argparse
import ast
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from time import monotonic

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "claude_experimental_angles"
RECEIPT = HERE / "padic_replay.json"
LIMIT = 65
PRECISION = 8


def selected_jobs():
    selected = {}
    for line in (SOURCE / "pc_all.txt").read_text().splitlines():
        label, raw_p, raw_order, raw_tam, result = line.split(";")
        if result.startswith("err"):
            continue
        p, order = int(raw_p), int(raw_order)
        rank, _, residue = ast.literal_eval(result)
        if rank == 0 and residue % p**4 == (2*order) % p**4 and residue % p**4 != order % p**4:
            selected[(label,p)] = (order,int(raw_tam),residue)
    if len(selected) != 10:
        raise ValueError(f"Expected ten archival controls; found {len(selected)}")
    jobs = []
    for path in sorted((SOURCE / "jobs").glob("job_pc_*.gp")):
        first = path.read_text().splitlines()[0]
        match = re.fullmatch(r"J=(\[.*\]);",first)
        if not match:
            raise ValueError(f"Unrecognized job data header in {path.name}")
        for p, model, order, label, tam in json.loads(match[1]):
            key = (label,p)
            if key in selected:
                old_order,old_tam,old_residue = selected.pop(key)
                if (order,tam) != (old_order,old_tam):
                    raise ValueError(f"Conflicting archived input for {key}")
                jobs.append(dict(label=label,p=p,ainvs=model,analytic_sha=order,archived_tamagawa=tam,
                                 archived_mod_p4=old_residue,source_job=path.name))
    if selected:
        raise ValueError(f"Missing models for {list(selected)}")
    return jobs


def execute(gp, row):
    p = row["p"]
    command = (
        f"p={p};E=ellinit({row['ainvs']});"
        f"iferr(B=ellpadicbsd(E,p,{PRECISION});v=B[2];"
        "print([version(),ellglobalred(E)[1],ellap(E,p),B[1],valuation(v,p),padicprec(v,p),lift(v)]);"
        'print(Str(v)),e,print(Str(e));quit(1));quit(0)\n'
    )
    start = monotonic()
    try:
        c = subprocess.run([gp,"-fq","-s","1000M"],input=command,text=True,encoding="utf-8",
                           errors="replace",capture_output=True,timeout=LIMIT)
    except subprocess.TimeoutExpired:
        return dict(status="timeout",seconds=round(monotonic()-start,3))
    seconds = round(monotonic()-start,3)
    lines = c.stdout.strip().splitlines()
    if c.returncode or c.stderr.strip() or len(lines) != 2:
        return dict(status="GP error",seconds=seconds,exit_code=c.returncode,
                    stdout=c.stdout.strip(),stderr=c.stderr.strip())
    version,conductor,trace,bsd_rank,valuation,m,r = json.loads(lines[0])
    s = row["analytic_sha"]
    twice = (r - 2*s) % (p**m) == 0
    single = (r - s) % (p**m) == 0
    v_expected = 0
    rem = s
    while rem % p == 0:
        v_expected += 1
        rem //= p
    checks = [int(re.match(r"\d+", row["label"])[0]) == conductor, conductor%p!=0,
              trace%p!=0, bsd_rank==0, valuation==v_expected, m>=4,
              (r-row["archived_mod_p4"])%p**4==0, twice, not single]
    return dict(status="confirmed" if all(checks) else "mismatch",seconds=seconds,pari=version,
                conductor=conductor,trace=trace,bsd_rank=bsd_rank,valuation=valuation,
                returned_absolute_precision=m,lift=r,retained_expansion=lines[1],
                agrees_with_twice_at_returned_precision=twice,agrees_with_once_at_returned_precision=single,
                agrees_with_archived_residue_mod_p4=checks[6])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP") or shutil.which("gp") or shutil.which("gp.exe"))
    args=parser.parse_args()
    if not args.gp:
        parser.error("provide --gp or BSD_GP")
    result=dict(requested_precision=PRECISION,wall_seconds_per_process=LIMIT,stack="1000M",rows=[])
    for row in selected_jobs():
        outcome=execute(args.gp,row)
        result["rows"].append(dict(**row,**outcome))
        RECEIPT.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
        print(row["label"],row["p"],outcome["status"],outcome.get("returned_absolute_precision"),flush=True)
    return int(any(r["status"]!="confirmed" for r in result["rows"]))


if __name__=="__main__":
    raise SystemExit(main())
