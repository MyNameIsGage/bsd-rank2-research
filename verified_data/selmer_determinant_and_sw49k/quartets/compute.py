"""Gap-free direct quartic sums with persistent, bounded native workers."""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor, as_completed
import ctypes as ct
from functools import lru_cache
from hashlib import file_digest, sha256
from itertools import combinations
import json
from math import prod
import mmap
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
OLD = DATA/"length4_and_sw_extension"
CACHE = HERE/"cache"
sys.path.insert(0,str(DATA/"prime16231"))
from finite_layer import compile_native

I8,U32,U64,I64=ct.c_int8,ct.c_uint32,ct.c_uint64,ct.c_int64
ARG=ct.c_void_p
LEVEL=53295337
WINDOW=12_000_000
DEADLINE=80


def read(path):
    return json.loads(path.read_bytes())


def local_logs():
    output={}
    for ell,card,g,*_ in read(OLD/"quartets/weights.json")["rows"]:
        out=[-1]*ell
        v=1
        for i in range(ell-1):
            assert out[v]==-1
            out[v]=(-i)%3
            v=v*g%ell
        output[ell]=out
    return output


class Engine:
    def __init__(self, dll):
        self.lib=ct.CDLL(str(dll))
        self.lib.accumulate.argtypes=[U32]*5+[ARG]*9
        self.lib.accumulate.restype=None
        self.lib.build_masks.argtypes=[U32,ARG,ARG]
        self.lib.build_masks.restype=None
        self.lib.build_tail.argtypes=[ARG]*3
        self.lib.build_tail.restype=None
        self.logs=local_logs()
        self.storage=[]
        for file,kind in [("paired_edges.i8",I8),("inverses.u32",U32)]:
            with (OLD/"cochain/cache"/file).open("rb") as f:
                mapping=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_COPY)
            self.storage.append((kind*LEVEL).from_buffer(mapping))
        self.edge,self.inverse=self.storage
        assert self.edge[0]==self.inverse[0]==0
        self.tail=(ct.c_short*(1024**2))()
        self.lib.build_tail(self.edge,self.inverse,self.tail)

    @lru_cache(maxsize=66)
    def pair(self, l, m):
        period=l*m
        classes=(I8*(period+64))()
        for i in range(period+64):
            x,y=self.logs[l][i%l],self.logs[m][i%m]
            classes[i]=2*(x-1)+y-1 if x>0 and y>0 else -1
        masks=(U64*period)()
        self.lib.build_masks(period,classes,masks)
        return classes,masks

    def window(self, primes, first, stop):
        n=prod(primes)
        a,b,c,d=primes
        lc,lm=self.pair(a,b)
        rc,rm=self.pair(c,d)
        bins,counts=(I64*16)(),(I64*16)()
        self.lib.accumulate(n,first,stop,a*b,c*d,lc,rc,lm,rm,self.edge,self.inverse,self.tail,bins,counts)
        return list(bins),list(counts)


def serve(dll):
    e=Engine(dll)
    print("READY",flush=True)
    for line in sys.stdin:
        primes,first,stop=json.loads(line)
        started=monotonic()
        bins,counts=e.window(primes,first,stop)
        print(json.dumps([first,stop,bins,counts,round(monotonic()-started,4)]),flush=True)


def archived_cells():
    from itertools import product
    archive={}
    for stage in ("train","holdout","extension"):
        for row in read(OLD/"quartets"/(stage+".json"))["rows"]:
            if len(row["primes"])!=4:
                continue
            bins=[v for k,v in zip(product(range(3),repeat=4),row["bins"]) if 0 not in k]
            archive[row["n"]]=(bins,row["mixed_integer"])
    return archive


def all_quartets():
    return sorted(combinations(local_logs(),4), key=prod)


def worker_jobs(dll,jobs,store,mutex,progress):
    from queue import Empty, Queue
    from threading import Thread
    command=[sys.executable,"-B",str(Path(__file__)),"--serve",str(dll)]
    with subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,
                          encoding="utf8",bufsize=1) as child:
        output=Queue()
        def monitor():
            for line in child.stdout:
                output.put(line)
            output.put(None)
        thread=Thread(target=monitor,daemon=True)
        thread.start()
        try:
            assert output.get(timeout=DEADLINE).strip()=="READY"
            for primes,first,stop in jobs:
                child.stdin.write(json.dumps([primes,first,stop])+"\n")
                child.stdin.flush()
                try:
                    line=output.get(timeout=DEADLINE)
                except Empty:
                    raise TimeoutError((primes,first,stop))
                if not line:
                    raise RuntimeError((child.poll(),primes,first,stop))
                window=json.loads(line)
                assert window[:2]==[first,stop] and window[4]<DEADLINE
                n=prod(primes)
                with mutex:
                    store.write(json.dumps([n,*window],separators=(",",":"))+"\n")
                    store.flush()
                    progress[n]=progress.get(n,0)+1
                    if progress[n]==len(ranges(n)) and len([k for k,v in progress.items() if v==len(ranges(k))])%25==0:
                        print("Fully evaluated",sum(v==len(ranges(k)) for k,v in progress.items()),"quartets",flush=True)
        finally:
            child.stdin.close()
            child.kill()
            child.wait()
            thread.join(timeout=2)


def ranges(n):
    return [(start,min(start+WINDOW,n//2+1)) for start in range(1,n//2+1,WINDOW)]


def compute(workers):
    from queue import Queue,Empty
    from threading import Lock
    CACHE.mkdir(exist_ok=True)
    os.environ["TEMP"]=os.environ["TMP"]=str(CACHE)
    original=read(OLD/"cochain/receipt.json")
    for name,key in [("paired_edges.i8","paired_edge_sha256"),("inverses.u32","inverse_sha256")]:
        with (OLD/"cochain/cache"/name).open("rb") as f:
            assert file_digest(f,"sha256").hexdigest()==original[key]
    dll,_,cc=compile_native(CACHE,str(HERE/"sparse.c"))
    assert sys.byteorder=="little"
    slate=all_quartets()
    assert len(slate)==495 and max(map(prod,slate))<2**32
    old=archived_cells()
    # Complete two reference conductors before releasing production windows.
    tester=Engine(dll)
    anchors=[(13,31,37,43),(13,19,31,37)]
    for s in anchors:
        n=prod(s); b,counts=tester.window(s,1,n//2+1)
        assert (b,sum((2**i.bit_count())*x for i,x in enumerate(b)))==old[n]
        assert all(v==prod(p-1 for p in s)//162 for v in counts)
    loc=HERE/"windows.jsonl"
    prior={}
    progress={}
    if loc.exists():
        for raw in loc.read_bytes().splitlines():
            n,begin,end,*_=json.loads(raw)
            assert (n,begin) not in prior
            prior[n,begin]=end
            progress[n]=progress.get(n,0)+1
    queue=Queue()
    for s in slate:
        n=prod(s)
        for a,b in ranges(n):
            if (n,a) in prior:
                assert prior[n,a]==b
            else:
                queue.put((s,a,b))
    def consume():
        while True:
            try:
                yield queue.get_nowait()
            except Empty:
                break
    started=monotonic()
    print("All input hashes and both anchor bin controls passed.",queue.qsize(),"windows pending.",flush=True)
    mutex=Lock()
    with loc.open("a",encoding="utf8",newline="\n") as out, ThreadPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(worker_jobs,dll,consume(),out,mutex,progress) for _ in range(workers)]
        for f in as_completed(futures):
            f.result()
    info=dict(kernel_sha256=sha256((HERE/"sparse.c").read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
              paired_edge_sha256=original["paired_edge_sha256"],inverse_sha256=original["inverse_sha256"],
              window_maximum=WINDOW,deadline_seconds=DEADLINE,workers=workers,compiler=cc,
              python=platform.python_version(),last_invocation_seconds=round(monotonic()-started,3))
    (HERE/"run.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this arithmetic verification.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--serve",type=Path)
    args=p.parse_args()
    if args.serve:
        serve(args.serve)
    else:
        compute(args.workers)
