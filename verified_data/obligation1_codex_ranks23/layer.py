from audit import root, run, symbol
import json, time, sys, subprocess, math
import numpy as np
from numba import njit, prange, set_num_threads, get_num_threads

@njit(parallel=True)
def histogram(q,edges,inv,offset,stride):
    # Disjoint row blocks. Each residue mod q in the positive half represents a +/- pair.
    out=np.zeros((32,q),dtype=np.int64)
    for block in prange(32):
        for i in range(block,len(offset),32):
            j=offset[i]
            for k in range(q):
                out[block,j]+=2*symbol(i+1+k*q,q*q,389,edges,inv)
                j=(j+stride[i])%q
    return out.sum(axis=0)

def layer():
    start=time.monotonic()
    set_num_threads(min(6,get_num_threads()))
    script=(root/'local.gp').read_text(encoding='utf-8-sig')
    edges=np.array(json.loads(run(script+'\nsetup(389)')[1]),dtype=np.int64)
    inv=np.array([pow(i,387,389) for i in range(389)],dtype=np.int64)
    for q,a,target in [(7,-5,5),(13,-3,3),(16231,128,0)]:
        half=range(1,(q+1)//2)
        offsets=np.array([(-(pow(i,q-1,q*q)-1)//q)%q for i in half],dtype=np.int64)
        strides=np.array([pow(i,-1,q) for i in half],dtype=np.int64)
        bins=histogram(q,edges,inv,offsets,strides).tolist()
        co=[sum(math.comb(j,d)*v for j,v in enumerate(bins))*pow(2*a*a,-1,q)%q for d in range(5)]
        assert co[:3]==[0,0,target]
        if q==16231:
            archived=json.loads((root.parent/'prime16231/finite_layer.json').read_text())
            assert bins==archived['component_period_unstabilized_sums_by_j']
            assert co==[0,0,0,0,12954]
        print('[VERIFIED NUMERICALLY] q, unit classes, c0..4 mod q',q,q*(q-1),co)
    print('seconds',round(time.monotonic()-start,2))

if __name__=='__main__':
    if len(sys.argv)>1: layer()
    else: subprocess.run([sys.executable,'-B',__file__,'worker'],check=True,timeout=80)
