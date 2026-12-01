"""Compute the two strict lattices and their mixed Bockstein determinant."""
import argparse
import json
import os
from pathlib import Path
from run_gp import run

HERE = Path(__file__).resolve().parent

def multiply(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]

def evaluate(q,local):
    mat=[x[3] for x in local]
    assert det(mat)%q
    basis=[[1,0],[0,1]]
    for _,power,_,row,_ in local:
        x,y=multiply([row],basis)[0]
        if x%q:
            step=[[power,-y*pow(x,-1,power)%power],[0,1]]
        else:
            step=[[1,0],[-x*pow(y,-1,power)%power,power]]
        basis=multiply(basis,step)
    strict=multiply(mat,basis)
    for row,(_,power,_,_,_) in zip(strict,local):
        assert all(x%power==0 for x in row)
        row[:]=[x//power for x in row]
    assert det(basis)==local[0][1]*local[1][1]
    j=local[0][2]*local[1][2]
    blocks=[]
    for (_,_,m,row,weight),s in zip(local,strict):
        blocks.append([[x*y*weight*pow(m,-1,q)%q for y in s] for x in row])
    h,k=blocks
    mixed=(det([[h[i][a]+k[i][a] for a in range(2)] for i in range(2)])-det(h)-det(k))%q
    want=det(mat)**2*local[0][4]*local[1][4]%q
    assert j*mixed%q==want
    return dict(q=q,local=local,basis=basis,strict_coordinates=strict,J=j,mixed=mixed,D=want)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gp',default=os.environ.get('BSD_GP','gp'))
    args=ap.parse_args()
    program=(HERE/'weights.gp').read_text()+(HERE/'strict_lattice.gp').read_text()
    pairs=[(5,41,61),(7,113,673),(11,397,991),(13,131,911),(17,1667,5237),(19,2243,3877),
           (23,1289,3727),(29,12007,18329),(31,2791,9859),(37,15541,17539),(41,11399,16319),(5,3701,5501)]
    for i,(q,l,m) in enumerate(pairs):
        curve='[0,1,1,-2,0]' if i<11 else '[1,0,0,-27,94]'
        points='[[0,0],[1,0]]' if i<11 else '[[9,20],[23,97]]'
        program+=f'\nprint("pair{i} ",apply(l->qrow({curve},{points},{q},l),[{l},{m}]));'
    raw=run('lattice-local',program,args.gp)
    rows=[evaluate(q,raw[f'pair{i}']) for i,(q,_,_) in enumerate(pairs)]
    (HERE/'lattice.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
    print('Verified J times mixed determinant at',len(rows),'supports.')
