"""Re-evaluate signed modular moments and their marked local denominators."""
import csv
import hashlib
from itertools import permutations, product
import json
from math import gcd, prod
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import zlib

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
CAL = DATA / "frontier_calibration_and_iwasawa"
DEADLINE = 80
MODELS = {
    "389": [0, 1, 1, -2, 0],
    "2834": [1, -1, 1, -8109, -279017],
    "2834F": [1, 0, 0, -607, 5721],
    "196F": [1, -1, 0, 234, 256],
    "53295": [1, -1, 0, 94, 9],
    "1141": [1, 0, 0, -27, 94],
}
BASIS = {
    "389": [[0, 0], [1, 0]],
    "2834F": [[-10, 109], [-28, 45]],
    "196F": [[2, 26], [-1, 5], [29, 161]],
    "53295": [],  # the four localization entries are evaluated on the explicit descent classes
    "1141": [[9, 20], [23, 97]],
}
def read(path):
    return json.loads(path.read_bytes())

def gp(expression):
    binary = os.environ.get("BSD_GP") or shutil.which("gp.exe") or shutil.which("gp")
    if not binary:
        binary = Path.home() / "Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe"
    code = (HERE / "check.gp").read_text() + '\niferr(' + expression + ',err,print(err);quit(1));quit(0)\n'
    run = subprocess.run([binary, "-fq", "-s", "500M"], input=code, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=DEADLINE, check=True)
    if run.stderr.strip():
        raise RuntimeError(run.stderr)
    return json.loads(run.stdout)

def determinant(rows):
    return sum((-1)**sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1,len(p)))
               * prod(row[j] for row, j in zip(rows,p))
               for p in permutations(range(len(rows))))

def local(key, primes, modulus, roots=None):
    g = str(roots) + "[i]" if roots else "leastroot(L[i])"
    return gp(f"my(L={primes});print(vector(#L,i,localrow({MODELS[key]},{BASIS[key]},{modulus},L[i],{g})))")

def result(rows, integer, modulus, transport=1, matrix=None):
    U = matrix if matrix is not None else [r[7] for r in rows]
    det = determinant(U) % modulus
    D = det**2 * prod(r[6] for r in rows) * transport**len(rows) % modulus
    digit = integer % modulus
    return dict(support=[r[0] for r in rows], roots=[r[1] for r in rows], modulus=modulus,
                mixed_integer=integer, digit=digit, localization_rows=U, local_weights=[r[6] for r in rows],
                determinant=det, transport=transport, D=D,
                kappa=digit*pow(D,-1,modulus)%modulus if gcd(D,modulus)==1 else None)

def exact_small(key, geometry_key, support, m, roots=None):
    rows = local(geometry_key, support, m, roots)
    generators = [r[1] for r in rows]
    count, cinf, integer = gp(f"direct({MODELS[key]},{support},{m},{generators})")
    output = result(rows, integer, m, 2 if geometry_key=="2834F" else 1)
    output.update(source="fresh GP full unit sum", units=count, c_infinity=cinf)
    return output

def small2834():
    ans = [exact_small("2834","2834F",[71,l],5) for l in (211,631)]
    old_g = ans[0]["roots"]
    changed = [pow(old_g[0],17,71),old_g[1]]
    ans.append(exact_small("2834","2834F",[71,211],5,changed))
    assert [(r["mixed_integer"],r["D"]) for r in ans[:2]]==[(-2048,2),(-20559,1)]
    assert ans[2]["digit"] == 1 and ans[2]["D"] == 1
    return ans

def bridge_record(path,key):
    a=read(path)
    m=a["q"] if "q" in a else a["log_modulus"]
    if "log_modulus" in a:
        m=a["log_modulus"]
    bins=a["horizontal_histogram"]
    assert len(bins)==m*m
    numerator=sum((j//m)*(j%m)*v for j,v in enumerate(bins))
    geom=a["geometry"]
    den=geom["den"]*geom["invariants"][-1]
    assert den==a["full_symbol_denominator"] and numerator==a["full_symbol_numerator"] and numerator%den==0
    support=a["pair"]
    r=result(local(key,support,m),numerator//den,m)
    assert r["D"]==a["weighted_square"] and r["kappa"]==a["kappa"]
    r["source"]=str(path.relative_to(DATA).as_posix())
    return r

def curve389():
    control=exact_small("389","389",[41,61],5)
    records=[bridge_record(CAL/"bridge"/f"row-389-{p}.json","389") for p in (5,7,11,13,17,19,23,29,31,37,41)]
    assert (control["mixed_integer"],control["D"])==(records[0]["mixed_integer"],records[0]["D"])
    return dict(direct=control,rows=records)

def curve1141():
    control=exact_small("1141","1141",[71,311],5)
    records=[bridge_record(CAL/"bridge"/f"tam-{s}.json","1141") for s in ("control","first","holdout")]
    assert control["mixed_integer"]==records[0]["mixed_integer"]==1955
    return dict(direct=control,rows=records)

def curve196():
    path=CAL/"rank1"/"fourier.json"
    record=read(path)["rows"][-1]
    support=record["primes"]
    bins=record["grid"]
    def integer(reindex):
        return sum((reindex*i%5)*j*k*bins[i][j][k] for i,j,k in product(range(5),repeat=3))
    old=local("196F",support,5)
    changed=local("196F",support,5,[7,3,2])
    assert old[0][1]==2 and pow(2,7,11)==7
    entries=[]
    for rows,scalar in ((old,1),(changed,pow(7,-1,5))):
        # From (V1,V2,V3) to (R,V1,V2), with R=2V1+V2+V3.
        matrix=[[(2*a+b+c)%5,a,b] for *_,(a,b,c) in rows]
        r=result(rows,integer(scalar),5,2,matrix)
        r.update(source=path.relative_to(DATA).as_posix(), c_infinity=2)
        entries.append(r)
    assert (entries[0]["mixed_integer"],entries[0]["digit"],entries[0]["D"])==(44452,2,3)
    assert (entries[1]["digit"],entries[1]["D"])==(1,4)
    cutoff, paired, single, connected, omega16, components=gp("single196()")
    single_grid=read(path)["rows"][0]["grid"]
    assert sum(i*v for i,v in enumerate(single_grid))==single==265
    assert components==2 and connected==530
    entries[0]["singleton_11_period_control"]=dict(hecke_cutoff=cutoff, paired_by_a=paired,
            full=single, connected=connected, component_period_times_1e16_rounded=omega16)
    return entries

def quartets():
    folder=DATA/"selmer_determinant_and_sw49k"/"quartets"
    meta=read(folder/"summary.json")
    packed=zlib.decompress((folder/"full_grids.i64le.zlib").read_bytes())
    assert hashlib.sha256(packed).hexdigest()==meta["full_grids_sha256"]
    with (folder/"rows.csv").open(newline="") as fh:
        ref=list(csv.DictReader(fh))
    primes=sorted({int(rec[f"ell{i}"]) for rec in ref for i in (1,2,3,4)})
    weights={r[0]:r for r in local("53295",primes,3)}
    old=read(DATA/"kurihara_length2_codex_audit"/"selmer4"/"result.json")["local_rows"]
    sample=[]
    counts=[0,0,0]
    full=0
    for row,grid in zip(ref,struct.iter_unpack("<81q",packed),strict=True):
        L=[int(row[f"ell{i}"]) for i in range(1,5)]
        value=sum(prod(j)*v for j,v in zip(product(range(3),repeat=4),grid,strict=True))
        r=result([weights[l] for l in L],value,3,matrix=[old[str(l)]["classes"] for l in L])
        assert r["mixed_integer"]==int(row["mixed_integer"])
        assert r["digit"]==r["D"]==int(row["digit"])
        if r["D"]:
            full+=1
            assert r["kappa"]==1
        counts[r["digit"]]+=1
        if int(row["conductor"]) in (283309,641173,937099):
            sample.append(r)
    assert len(ref)==495 and full==281 and counts==[214,139,142]
    return dict(full_grid_sha256=meta["full_grids_sha256"],unit_supports=full,digit_counts=counts,
                grid_source="selmer_determinant_and_sw49k/quartets/full_grids.i64le.zlib",
                localization_source="kurihara_length2_codex_audit/selmer4/result.json",examples=sample)

TASKS={"2834":small2834,"196794":curve196,"389":curve389,"1141":curve1141,"53295337":quartets}
if __name__=="__main__":
    if not __debug__:
        raise SystemExit("replay requires assertions")
    if len(sys.argv)==3 and sys.argv[1]=="--worker":
        print(json.dumps(TASKS[sys.argv[2]](),indent=2))
    else:
        names=sys.argv[1:] or list(TASKS)
        for name in names:
            if name not in TASKS:
                raise SystemExit(f"choose from {list(TASKS)}")
            p=subprocess.run([sys.executable,"-B",__file__,"--worker",name],text=True,capture_output=True,timeout=DEADLINE)
            if p.returncode:
                raise RuntimeError(p.stderr)
            (HERE/(name+".json")).write_text(p.stdout,encoding="utf8")
            print(name,"passed")
