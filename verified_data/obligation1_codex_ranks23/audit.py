"""Run from repository root with python -B. No code from the audited branch is loaded."""
import sys, os, time, json, subprocess, csv
from pathlib import Path
from collections import Counter
import numpy as np
from numba import njit

root = Path(__file__).resolve().parent
gp = os.getenv('BSD_GP',str(Path.home()/'Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'))
pin = '21ecc1373287b4fe16f3c19a68b79b53c99d8a1c'

def read(name):
    return json.loads(subprocess.check_output(['git','show',f'{pin}:verified_data/obligation1_uniformity/{name}.json']))

def run(code):
    p = subprocess.run([gp,'-fq','-s','256M'],input=code+'\nquit\n',text=True,
                       capture_output=True,timeout=70,check=True)
    if p.stderr: raise RuntimeError(p.stderr)
    return p.stdout.splitlines()

@njit
def symbol(a,r,N,edges,inv):
    # Path from infinity through consecutive convergents, reversing alternating edges.
    total,u,v,sign=0,0,1,1
    while True:
        t = (sign*u*inv[v%N])%N if v%N else N
        total+=edges[t]
        if not a: return total
        m = r//a
        r,a=a,r%a
        u,v=v,u+m*v
        sign=-sign

@njit
def sums(r,q,g,N,edges,inv):
    # One representative per +/- pair. Use every bin, including weights 0 and 1.
    bins=np.zeros(q,dtype=np.int64)
    a=1
    for j in range((r-1)//2):
        bins[(-j)%q]+=2*symbol(a,r,N,edges,inv)
        a=(a*g)%r
    assert a==r-1
    A,B=0,0
    for j in range(q):
        A+=j*bins[j]
        B+=j*(j-1)//2*bins[j]
    return sum(bins),A,B

def audit():
    start=time.monotonic()
    records=[]
    for N in [389,433]:
        data=read('split_prime_results')['results'] if N==389 else read('probe_v1_secondary')['secondary_433a1']
        rows = [(int(q),v) for q,z in data.items() for v in z['modular_symbol_checks' if N==389 else 'rows']
                if 'H_r' in v or 'H_raw' in v]
        assert len(set((q,v['r']) for q,v in rows))==len(rows)
        code=(root/'local.gp').read_text(encoding='utf-8-sig')+f'\nsetup({N})\n'
        out=run(code+''.join(f"row({q},{int(v['r'])})\n" for q,v in rows))
        meta,values,control,*local=map(json.loads,out)
        print('[VERIFIED NUMERICALLY] singleton isogeny class. N,disc,Tam,a_N,torsion,rank bounds,traces 2..13,symbol denominator',meta,flush=True)
        edges=np.array(values,dtype=np.int64)
        inv=np.array([pow(i,N-2,N) for i in range(N)],dtype=np.int64)
        assert [symbol(i,101,N,edges,inv) for i in range(1,21)]==control
        for (q,v),(p,r,g,G,e,A,B,w) in zip(rows,local,strict=True):
            assert (q,v['r'],v['w_sq'])==(p,r,w)
            depth=0
            t=r-1
            while t%q==0: depth+=1;t//=q
            assert depth==v['v_q']
            c0,c1,H=sums(r,q,g,N,edges,inv)
            assert c0==0 and c1%q==0
            raw=v.get('H_r',v.get('H_raw'))
            assert H==raw,(N,q,r,H,raw)
            h=H*pow(meta[-1],-1,q)%q
            assert h==v.get('h_r_mod_q',v.get('h_full_mod_q'))==(-(2 if N==389 else 1)*w)%q
            records.append([N,q,r,depth,g,*G,e,*A,*B,w,c0,c1,H,h])
        print('[VERIFIED NUMERICALLY] q, depth, nonzero => rows',sorted(Counter((row[1],row[3],bool(row[-1])) for row in records if row[0]==N).items()))
    assert len(records)==106 and sum(row[3]==1 for row in records)==97
    with (root/'rows.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('N q r depth g n1 n2 weil t11 t12 t21 t22 w2 c0 c1 raw h'.split())
        w.writerows(records)
    print('[VERIFIED NUMERICALLY] 106 exact raw integers, square determinants and digits, seconds',round(time.monotonic()-start,2))

if __name__=='__main__':
    if len(sys.argv)>1: audit()
    else: subprocess.run([sys.executable,'-B',__file__,'worker'],check=True,timeout=80)
