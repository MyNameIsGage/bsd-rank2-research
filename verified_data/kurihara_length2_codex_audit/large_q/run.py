"""Check and integrate the complete trivial branch; worker processes have a 65 s timeout."""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
import ctypes
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from gp_run import HERE, ROOT, gp_run
sys.path.insert(0,str(ROOT/"verified_data/prime16231"))
from finite_layer import compile_native

U32, I32, I64 = ctypes.c_uint32, ctypes.c_int32, ctypes.c_int64
PTR=ctypes.POINTER


def fields(label):
    rec=json.loads((HERE/(label+".json")).read_text())
    return {key:json.loads(v) for line in rec["stdout"] for key,_,v in [line.partition(" ")]}


def base_digit(t,q):
    return (-((pow(t,q-1,q*q)-1)//q))%q


def bundle(q, dll):
    doc=fields(f"symbols-{q}")
    table=doc["table"]
    assert len(table)==390 and all(table[d]==table[-d%389] for d in range(389))
    # Signed integer sums: <=47 Euclidean steps at these denominators, and
    # entries of absolute value <=2. Per-chunk accumulation fits int64.
    assert max(map(abs,table))<=2 and q<65000
    edge=array("i",[0])*(389*389)
    for d in range(389):
        edge[d*389]=table[389]
        for e in range(1,389):
            edge[(d*e%389)*389+e]=table[d]
    data=(I32*len(edge)).from_buffer(edge)
    k=ctypes.CDLL(str(dll))
    k.symbol.argtypes=[U32,U32,PTR(I32)]
    k.symbol.restype=I32
    k.block.argtypes=[U32,I32,U32,U32,PTR(I32),PTR(U32),PTR(U32),PTR(I64)]
    k.block.restype=None
    return doc,k,data


def part(q,dll,first,stop):
    doc,kernel,edge=bundle(q,dll)
    assert 0<first<stop<=(q+1)//2 and stop-first<=512
    m=stop-first
    j=(U32*m)(*[base_digit(t,q) for t in range(first,stop)])
    inv=(U32*m)(*[pow(t,-1,q) for t in range(first,stop)])
    out=(I64*8)()
    kernel.block(q,doc["meta"][1],first,stop,edge,j,inv,out)
    result=list(out)
    assert result[6]==2*q*m and result[7]==0
    return result


def run(q, dll, direct=None):
    doc,kernel,edge=bundle(q,dll)
    meta=doc["meta"]
    assert meta[0]==q and meta[2:4]==[389,0]
    for a,expected_j,expected_s,expected_low in doc["samples"]:
        k,t=divmod(a,q)
        j=(base_digit(t,q)+k*pow(t,-1,q))%q
        assert j==expected_j and j==base_digit(q*q-a,q)
        assert kernel.symbol(a,q*q,edge)==kernel.symbol(q*q-a,q*q,edge)==expected_s
        assert kernel.symbol(t,q,edge)==expected_low
    if q>46341:
        assert any(a>=2**31 for a,*_ in doc["samples"])
    if os.name=="nt":
        from _ctypes import FreeLibrary
        FreeLibrary(kernel._handle)
    stop=(q+1)//2
    bounds=[(i,min(stop,i+512)) for i in range(1,stop,512)]
    def worker(bounds):
        a,b=bounds
        start=time.monotonic()
        p=subprocess.run([sys.executable,"-B",str(HERE/"run.py"),"--chunk",str(q),str(dll),str(a),str(b)],
                         capture_output=True,text=True,cwd=ROOT,timeout=65)
        if p.returncode: raise ValueError(p.stderr)
        return {"first":a,"stop":b,"elapsed":round(time.monotonic()-start,3),"moments":json.loads(p.stdout)}
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=4) as pool:
        result=list(pool.map(worker,bounds))
    sums=[sum(row["moments"][i] for row in result) for i in range(8)]
    ap=meta[1]
    inv=pow(ap,-1,q)
    coefficients=[((inv**2*sums[i]-inv**3*sums[3+i])*pow(2,-1,q))%q for i in range(3)]
    assert sums[0]==sums[3]==0 and sums[6:]==[q*(q-1),0] and coefficients[:2]==[0,0]
    if direct:
        ref=json.loads(direct["stdout"][0])
        assert [q,ap,sums[6],sums[2],sums[5],coefficients[2]]==ref[:6]
    record={"q":q,"ap":ap,"n":q*q,"block_seconds_limit":65,"workers":4,"elapsed":round(time.monotonic()-start,3),
            "sample_checks":len(doc["samples"]),"samples_beyond_int32":sum(a>=2**31 for a,*_ in doc["samples"]),
            "parents_checked_up_to_sign":stop-1,"sum_columns":["fine mass","fine j","fine binom","parent mass","parent j",
            "parent binom","unit discs","failed parent Hecke or log checks"],"moments":sums,"coefficients_mod_q":coefficients,
            "raw_binomial_weights":"unreduced" if q==139 else "least residue mod q","chunks":result}
    (HERE/f"moments-{q}.json").write_text(json.dumps(record,indent=2)+"\n")
    return record


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chunk",nargs=4)
    opt=ap.parse_args()
    if opt.chunk:
        q,dll,a,b=opt.chunk
        print(json.dumps(part(int(q),dll,int(a),int(b))))
        return
    q=fields("selection")["chosen"]
    assert 48859<q<65000
    direct=gp_run(HERE.parent/"discovery/H139.gp","direct-139")
    with tempfile.TemporaryDirectory(dir=HERE,prefix=".build-") as folder:
        os.environ.update({"TEMP":folder,"TMP":folder,"TMPDIR":folder})
        dll,_,cc=compile_native(folder,str(HERE/"moments.c"))
        small=run(139,dll,direct)
        assert small["coefficients_mod_q"][2]==50
        big=run(q,dll)
    curve=fields("curve")
    reg=curve["height"][4]%q
    assert reg!=0 and curve["height"][4]==fields("selection")["candidate"][4]
    c2=big["coefficients_mod_q"][2]
    eps=(1-pow(big["ap"],-1,q))**2%q
    final={"q":q,"ap":big["ap"],"c2":c2,"normalized_regulator":reg,"epsilon":eps,
           "ratio":c2*pow(eps*reg,-1,q)%q,"compiler":cc,
           "source_sha256":{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in
                            (HERE/"plan.md",HERE/"gp_run.py",HERE/"select.gp",HERE/"curve.gp",HERE/"symbols.gp",
                             HERE/"moments.c",HERE/"run.py",HERE.parent/"discovery/H139.gp",ROOT/"verified_data/prime16231/finite_layer.py")}}
    (HERE/"result.json").write_text(json.dumps(final,indent=2)+"\n")
    print(final)


if __name__=="__main__":
    main()
