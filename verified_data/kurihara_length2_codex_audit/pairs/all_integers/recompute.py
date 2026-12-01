"""Run the finite all-integer audit with per-window receipts and restart support."""
import argparse
import array
import collections
import concurrent.futures
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import zlib

from window import ROOT, library

REPO=ROOT.parents[3]
PAIR=ROOT.parent
WINDOW=24_000_000
TIMEOUT=75
WORKERS=12
SRC="7084db8:verified_data/kurihara_length2/kurihara_pairs.json"
OUTPUT=ROOT
CACHE=OUTPUT/"_work"
RECEIPT=OUTPUT/"windows.jsonl"
ROWS=OUTPUT/"rows.jsonl"


def check(ok,message):
    if not ok:
        raise ValueError(str(message))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def packed(data):
    return json.dumps(data,separators=(",",":")).encode("ascii")


def emit(path,data):
    tmp=path.with_suffix(".pending")
    tmp.write_bytes(packed(data)+b"\n")
    tmp.replace(path)


def append(path,data):
    with path.open("ab") as f:
        f.write(packed(data)+b"\n")


def moments(q,bins):
    return [sum(bins),sum((i//q)*v for i,v in enumerate(bins)),
            sum((i%q)*v for i,v in enumerate(bins)),
            sum((i//q)*(i%q)*v for i,v in enumerate(bins))]


def run(qjob):
    q,l,m,a,b=qjob
    started=time.monotonic()
    ident=f"{q}-{l}-{m}-{a}-{b}"
    spool=CACHE/(ident+".json")
    if spool.exists():
        out=json.loads(spool.read_bytes())
        return qjob,out,False
    args=[sys.executable,"-B",str(ROOT/"window.py"),*map(str,qjob),str(CACHE)]
    p=subprocess.run(args,capture_output=True,timeout=TIMEOUT,cwd=REPO)
    check(p.returncode==0,p.stderr.decode())
    out=json.loads(p.stdout)
    out["elapsed_seconds"]=round(time.monotonic()-started,3)
    check(out["elapsed_seconds"]<TIMEOUT,(qjob,"deadline"))
    lo=a-1; hi=b-1
    check(out["units"]==2*((hi-lo)-(hi//l-lo//l)-(hi//m-lo//m)),(qjob,"unit count"))
    emit(spool,out)
    return qjob,out,True


def compile_and_prepare(gp, jobs,prime_data):
    CACHE.mkdir(exist_ok=True)
    (CACHE/"tmp").mkdir(exist_ok=True)
    env=dict(os.environ, TMPDIR=str(CACHE/"tmp"),TMP=str(CACHE/"tmp"),TEMP=str(CACHE/"tmp"))
    cc=env.get("BSD_CC") or shutil.which("clang") or shutil.which("cc")
    if not cc and os.name=="nt":
        cc=str(Path.home()/"Documents/Codex/2026-11-27/g/work/leanenv/lean-4.36.0-windows/bin/clang.exe")
    flags=["-O3","-shared"]
    if os.name=="nt":
        flags+=["--target=x86_64-w64-windows-gnu","-ffreestanding","-nostdlib","-fuse-ld=lld",
                "-Wl,--entry,layer_dll_main"]
    else:
        flags+=["-fPIC"]
    suffix="layer.dll" if os.name=="nt" else "layer.so"
    subprocess.run([cc,*flags,str(ROOT/"exact.c"),"-o",str(CACHE/suffix)],
                   cwd=CACHE,env=env,check=True,timeout=40)
    version=subprocess.check_output([cc,"--version"],cwd=CACHE,env=env,text=True).splitlines()[0]
    env["KURIHARA_N"]=str([l*m for q,l,m in jobs])
    t=time.monotonic()
    gpout=subprocess.run([gp,"-fq",str(ROOT/"cusps.gp")],cwd=REPO,env=env,capture_output=True,
                         timeout=70,check=True)
    check(not gpout.stderr,gpout.stderr.decode())
    lines=gpout.stdout.decode().splitlines()
    table=json.loads(lines[0][6:])
    check(len(table)==390 and max(map(abs,table))<128,"Manin table")
    edge=array.array("b",[table[(d*pow(c,-1,389))%389] if c else table[389]
                         for d in range(389) for c in range(389)]).tobytes()
    (CACHE/"edges.bin").write_bytes(edge)
    ep,lib=library(CACHE)
    check([json.loads(s[2:])[0] for s in lines[1:]]==[l*m for q,l,m in jobs],"GP controls")
    total=big=0
    for line in lines[1:]:
        n,controls=json.loads(line[2:])
        check(len(controls)==64,"GP cusp sample")
        for a,s in controls:
            check(lib.symbol(ep,a,n)==s,(a,n,s,"direct PARI cusp"))
            total+=1
            big+=a>=2**31
    if os.name=="nt":
        import _ctypes
        _ctypes.FreeLibrary(lib._handle)
    del lib
    for (q,l),g in prime_data.items():
        log=bytearray(l)
        a=1
        for k in range(l-1):
            log[a]=k%q
            a=a*g%l
            check(a!=1 or k==l-2,"primitive root")
        (CACHE/f"log-{q}-{l}.bin").write_bytes(log)
    controls=dict(total_cusps=total,controls_with_n_above_int32_max=64*sum(l*m>=2**31 for q,l,m in jobs),
                  sampled_numerators_above_int32_max=big,cusps_sha256=digest(gpout.stdout.replace(b"\r\n",b"\n")),
                  seconds=round(time.monotonic()-t,3),gp_limit_seconds=70,
                  canonical_table_sha256=digest(json.dumps(table).encode()),
                  compiler=version,kernel_sha256=digest((ROOT/"exact.c").read_bytes().replace(b"\r\n",b"\n")))
    check(total==140*64 and big>0,"large integer controls")
    emit(OUTPUT/"controls.json",controls)
    return controls


def main(gp):
    check(sys.byteorder=="little","little-endian matrix format")
    source_bytes=subprocess.check_output(["git","show",SRC],cwd=REPO)
    source=json.loads(source_bytes)
    records={};primes={}
    for data in source["runs"]:
        q=data["q"]
        for d in data["admissible"][:8]:
            primes[q,d["l"]]=d["g"]
        for row in data["scan"]+data["extra"]:
            records[q,row["l1"],row["l2"]]=row
    check(len(records)==140,"grid")
    comparison={(int(r["q"]),int(r["l"]),int(r["m"])):int(r["full_predicted"])
                for r in csv.DictReader((PAIR/"L-pairs.csv").open())}
    check(set(records)==set(comparison),"local Tate coverage")
    jobs=sorted(records)
    controls=compile_and_prepare(gp,jobs,primes)
    print("GP direct cusp controls:",controls,flush=True)
    batches={}
    for q,l,m in jobs:
        end=(l*m-1)//2+1
        batches[q,l,m]=[(q,l,m,i,min(end,i+WINDOW)) for i in range(1,end,WINDOW)]
    partitions=[w for key in jobs for w in batches[key]]
    # Run whole rows in prime/lexicographic order. Each worker is a separate timed process.
    progress=collections.defaultdict(list)
    matrixdata={}
    longest=0.0
    known_windows=set()
    if RECEIPT.exists():
        for line in RECEIPT.read_bytes().splitlines():
            known_windows.add(tuple(json.loads(line)["range"]))
    known_rows=set()
    if ROWS.exists():
        known_rows={tuple(json.loads(line)["key"]) for line in ROWS.read_bytes().splitlines()}
    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as pool:
        tasks=[pool.submit(run,w) for w in partitions]
        for task in concurrent.futures.as_completed(tasks):
            w,slice_,fresh=task.result()
            q,l,m,a,b=w;key=w[:3]
            longest=max(longest,slice_["elapsed_seconds"])
            bins=slice_["bins"]
            values=moments(q,bins)
            if w not in known_windows:
                append(RECEIPT,dict(range=w,units=slice_["units"],moments=values,
                       elapsed_seconds=slice_["elapsed_seconds"],kernel_seconds=slice_["kernel_seconds"]))
            progress[key].append((a,b,slice_["units"],bins))
            if len(progress[key])!=len(batches[key]):
                continue
            finished=sorted(progress.pop(key))
            check(finished[0][0]==1 and finished[-1][1]==(l*m-1)//2+1 and
                  all(before[1]==after[0] for before,after in zip(finished,finished[1:])),
                  (key,"coverage gap"))
            actual=list(map(sum,zip(*(f[3] for f in finished))))
            count=sum(f[2] for f in finished)
            check(count==(l-1)*(m-1),"all-unit count")
            matrixdata[key]=actual
            const,left,right,mixed=moments(q,actual)
            ref=records[key]
            check(const==ref["sum_bins"]==0 and
                  [const%q,left%q,right%q]==[ref[f] for f in ("m_const","m_lin1","m_lin2")],
                  (key,"lower moments"))
            check(mixed==ref["D"] and mixed%q==ref["D_mod_q"] and
                  mixed*pow(2,-1,q)%q==ref["kim_full_period_mod_q"]==comparison[key],(key,"mixed integer"))
            if "bins" in ref:
                cert=json.loads((PAIR/f"B{q}-result.json").read_bytes())
                check(actual==sum(ref["bins"],[])==sum(cert["bins"],[]), "full certificate bins")
            if key not in known_rows:
                append(ROWS,dict(key=key,n=l*m,full_units=count,chunks=len(finished),
                       constant=const,left_linear=left,right_linear=right,D=mixed,full_digit=comparison[key],
                       matrix_sha256=digest(packed(actual))))
            if len(matrixdata)%10==0 or len(matrixdata)==1:
                print("Completed",len(matrixdata),"/ 140",key,flush=True)
    check(set(matrixdata)==set(records),"final coverage")
    archive=[dict(key=k,bins=matrixdata[k]) for k in jobs]
    packed_matrices=packed(archive)
    (OUTPUT/"integer_bins.json.zlib").write_bytes(zlib.compress(packed_matrices,9))
    summary=dict(complete=True,pairs=len(records),all_integers_match=True,exact_integer_matrices=140,
                 source_blob_sha256=digest(source_bytes),matrix_archive_uncompressed_sha256=digest(packed_matrices),
                 input=SRC,intervals=len(partitions),positive_numerators=sum((l*m-1)//2 for q,l,m in jobs),
                 full_units=sum((l-1)*(m-1) for q,l,m in jobs),largest_conductor=max(l*m for q,l,m in jobs),
                 conductors_above_int32_max=sum(l*m>=2**31 for q,l,m in jobs),window_size=WINDOW,
                 process_cap=WORKERS,deadline_per_window=TIMEOUT,largest_elapsed_seconds=longest,
                 all_lower_moments_verified=True,certificates_integer_matrices_matching=5,controls=controls)
    emit(OUTPUT/"summary.json",summary)
    print("Complete",summary,flush=True)
    # Delete only our generated _work directory after all durable checks have passed.
    check(CACHE.resolve().parent==OUTPUT.resolve() and CACHE.name=="_work","cleanup path")
    shutil.rmtree(CACHE)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--gp",default=os.environ.get("BSD_GP","gp"))
    ap.add_argument("--output",type=Path,default=ROOT,help="fresh or interrupted receipt folder in this worktree")
    args=ap.parse_args()
    OUTPUT=args.output.resolve()
    check(OUTPUT.is_relative_to(REPO) and OUTPUT!=REPO, "output must be inside the worktree")
    if (OUTPUT/"summary.json").exists():
        raise SystemExit("Completed receipts already present. Choose a fresh --output for a new replay.")
    OUTPUT.mkdir(parents=True,exist_ok=True)
    CACHE=OUTPUT/"_work"
    RECEIPT=OUTPUT/"windows.jsonl"
    ROWS=OUTPUT/"rows.jsonl"
    main(args.gp)
