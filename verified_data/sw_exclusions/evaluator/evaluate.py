"""Integrate [T^2] on the trivial branch, with the full real Neron period.

python -B evaluate.py --model 1 0 0 0 1 --level 433 --prime 13 --output FILE
Set BSD_GP and optionally BSD_CC to local PARI/GP and Clang executables.
"""
import argparse
from array import array
from concurrent.futures import ThreadPoolExecutor
import ctypes
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "prime16231"))
from finite_layer import compile_native

I32, I64, U16 = ctypes.c_int32, ctypes.c_int64, ctypes.c_uint16


def require(test, message):
    if not test:
        raise ValueError(message)


def projective_line(level):
    """The free unit orbits of primitive pairs in (Z/N)^2 classify the rows."""
    units = [a for a in range(level) if math.gcd(a, level) == 1]
    index = [-1] * (level * level)
    reps = []
    for c in range(level):
        for d in range(level):
            if index[c*level+d] >= 0 or math.gcd(c,d,level) != 1:
                continue
            lifted = d
            while math.gcd(c,lifted) != 1:
                lifted += level
            if c == 0:
                a,b = 1,0
            else:
                a = pow(lifted,-1,c) if c>1 else 0
                b = (a*lifted-1)//c
            require(a*lifted-b*c == 1, "invalid integral coset representative")
            for u in units:
                index[(u*c%level)*level+(u*d%level)] = len(reps)
            reps.append([a,b,c,lifted])
    require(sum(i>=0 for i in index)==len(reps)*len(units), "unit orbit size")
    return reps,index


def gp_rows(directory, gp, model, p, reps):
    """Stream direct PARI Hecke edges and cyclic convolutions into a uint16 array."""
    # Short GP input lines also work with Windows GP's input buffer.
    lines = [f"model={model};p={p};reps=vector({len(reps)});"]
    lines.extend(f"reps[{i}]={v};" for i,v in enumerate(reps,1))
    lines.append(f'read("{(HERE / "rows.gp").as_posix()}");')
    lines.extend(["iferr(make_rows(),e,print(e);quit(2));","quit(0)"])
    script = Path(directory) / "run.gp"
    script.write_text("\n".join(lines)+"\n",encoding="ascii")
    command = [gp,"-fq","-s","256M",str(script)]
    rows = array("H")
    with tempfile.TemporaryFile() as errors:
        run = subprocess.Popen(command,stdout=subprocess.PIPE,stderr=errors,text=True)
        try:
            def read():
                line = run.stdout.readline()
                try:
                    return json.loads(line)
                except ValueError as error:
                    raise ValueError(f"Unexpected GP output {line[:300]}") from error
            header = read()
            for _ in reps:
                u,w,inf,b,h = read()
                require(len(b)==p and len(h)==p, "wrong finite row length")
                rows.extend((u,w,inf))
                rows.extend(b)
                rows.extend(h)
            probes,direct = read(),read()
            require(run.wait()==0, "GP did not finish")
        except Exception:
            run.kill()
            run.wait()
            errors.seek(0)
            print(errors.read().decode(errors="replace"),file=sys.stderr)
            raise
        finally:
            run.stdout.close()
    return header,rows,probes,direct


def integrate(model, level, p, workers, gp):
    require(3<=p<50000 and all(p%i for i in range(2,math.isqrt(p)+1)), "odd prime <50000 required")
    require(2<=level<=1000 and len(model)==5, "benchmark conductor and five Weierstrass coefficients required")
    require(1<=workers<=64, "expected 1..64 workers")
    require(sys.byteorder=="little" and array("H").itemsize==2,"expected little-endian uint16")
    reps,orbits = projective_line(level)
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        meta,rows,probes,direct = gp_rows(directory,gp,model,p,reps)
        version,N,disc,components,ap,alpha,den,symbols = meta
        require(N==level and den%p and ap%p and len(symbols)==len(reps), "curve or period scale")
        require(max(map(abs,symbols))<1000000,"symbol too large for the integer kernel")
        q = p*p
        require((alpha*alpha-ap*alpha+p)%q==0 and alpha%p==ap%p,"unit root")
        lib,command,compiler = compile_native(directory,str(HERE / "integrate.c"))
        dll = ctypes.CDLL(str(lib))
        ptr32,ptr64 = ctypes.POINTER(I32),ctypes.POINTER(I64)
        common_types = [I32,I32,ptr32,ptr32,ptr32,ptr32,ctypes.POINTER(U16)]
        dll.branch.argtypes=[I64,I64,*common_types,ptr64]
        dll.block.argtypes=[I64,I64,*common_types,ptr32,ptr32,ptr32,I64,ptr64]
        dll.branch.restype=dll.block.restype=None
        inverses=[0]+[pow(i,-1,p) for i in range(1,p)]
        common=[p,level,(I32*p)(*inverses),(I32*len(orbits))(*orbits),
                (I32*(4*len(reps)))(*(x for v in reps for x in v)),
                (I32*len(symbols))(*symbols),(U16*len(rows)).from_buffer(rows)]

        def branch(a,d):
            result=(I64*2)()
            dll.branch(a,d,*common,result)
            return list(result)
        for b,s,w in probes:
            require(branch(b,q)==[s,w],f"direct GP verification of weighted branch {b}")
        parent=(I32*p)(*[branch(r,p)[0] for r in range(p)])
        omega=[pow(a,q,p**3) for a in range(p)]
        t1=(I32*p)(*[(x//p)%p for x in omega])
        t2=(I32*p)(*[x//q for x in omega])
        for b in {1,p+1,q-1,q//2,*(1+i*(q//131) for i in range(130))}:
            r=b%p
            if r==0: continue
            digit=b//p
            j=(digit-t1[r])*inverses[r]%p
            carry=(t1[r]+r*j-digit)//p
            h=-(t2[r]+t1[r]*j+r*(j*(j-1)//2)+carry)*inverses[r]%p
            require(omega[r]*pow(1+p,j+p*h,p**3)%p**3 == b%p**3, "logarithm digit decomposition")
        end=1+q//2
        pieces=max(1,min(end-1,max(4*workers,(end+1999998)//2000000)))
        ranges=[(1+(end-1)*i//pieces,1+(end-1)*(i+1)//pieces) for i in range(pieces)]
        def integrate_range(ab):
            out=(I64*3)()
            dll.block(*ab,*common,t1,t2,parent,pow(alpha,-1,q),out)
            return [*ab,*out]
        with ThreadPoolExecutor(max_workers=workers) as pool:
            partials=list(pool.map(integrate_range,ranges))
        count=sum(row[4] for row in partials)
        require(2*count==p*(p-1),"missing unit discs")
        factor=2*pow(den*components,-1,q)%q
        coarse=factor*sum(row[2] for row in partials)%q
        correction=factor*sum(row[3] for row in partials)%p
        result=(coarse+p*correction)%q
        if direct:
            require(direct==[result],"independent full ungrouped PARI integral")
        def digest(obj):
            return hashlib.sha256(json.dumps(obj,separators=(",",":")).encode()).hexdigest()
        return dict(model=model,level=level,p=p,discriminant=disc,component_count=components,
                    classical_symbol_denominator=den,representative_count=len(reps),
                    representative_and_numerator_sha256=digest([reps,symbols]),
                    row_uint16le_sha256=hashlib.sha256(rows).hexdigest(),a_p=ap,alpha_mod_p2=alpha,
                    branch="trivial",generator=p+1,period="full real Neron",
                    checked_hecke_identities=len(reps),direct_cauchy_entries=len(reps),
                    gp_weighted_branch_probes=probes,direct_depth_three_residue=direct or None,
                    half_unit_discs=count,half_sum_scale_mod_p2=factor,
                    coarse_full_period_mod_p2=coarse,correction_full_period_mod_p=correction,
                    c2_mod_p2=result,absolute_modulus=q,
                    blocks_first_end_coarse_correction_units=partials,pari=version,
                    compiler=compiler,python=platform.python_version(),
                    native_compile_flags=command[1:-3],workers=workers)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model",type=int,nargs=5,required=True)
    parser.add_argument("--level",type=int,required=True)
    parser.add_argument("--prime",type=int,required=True)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--gp",default=os.environ.get("BSD_GP") or shutil.which("gp") or "gp")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    record=integrate(args.model,args.level,args.prime,args.workers,args.gp)
    args.output.write_text(json.dumps(record,indent=2)+"\n",encoding="utf8")
    print(f"level={args.level} p={args.prime} c2={record['c2_mod_p2']} mod {args.prime**2}")
