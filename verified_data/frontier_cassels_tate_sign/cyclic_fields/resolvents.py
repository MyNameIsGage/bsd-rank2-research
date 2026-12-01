"""Detect matching quintic fields or discriminant squareclasses on independent rows."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, product
from math import gcd, isqrt
import json

from run import HERE, MODELS, gp, planes, reduced

VECTORS = {'2834':[(0,2),(0,1),(2,0),(2,2),(2,4),(2,1),(2,3),(1,0),(1,3),(1,1),(1,4),(1,2)],
           '196794':[(0,2),(0,1),(2,0),(2,3),(2,1),(2,4),(2,2),(1,0),(1,2),(1,4),(1,1),(1,3)]}


def record(curve, rows, h, i):
    f, disc, slot, group = gp(f'my(z=sectionPolynomial(forms({rows[i]}),{h}));[Vecrev(z[1]),z[2],z[3],polgalois(z[1])[1]]')
    return dict(row=i+1,**reduced([abs(disc),h,f,slot,group]))


def sparse_planes(lower, bound, size):
    for support in combinations(range(5),size):
        for z in product(range(-bound,bound+1),repeat=size):
            if z[0]<1 or 0 in z or max(map(abs,z))<=lower or gcd(*z)!=1:
                continue
            h=[0]*5
            for i,a in zip(support,z):
                h[i]=a
            yield h


def work(curve, maxheight, sparse_two, sparse_three):
    filename = MODELS/('fisher2834.json' if curve=='2834' else 'fisher.json')
    rows = json.loads(filename.read_text())['rows']
    allh = [h for height in range(1,maxheight+1) for h in planes(height)]
    allh.extend(sparse_planes(maxheight,sparse_two,2))
    allh.extend(sparse_planes(maxheight,sparse_three,3))
    def runner(row):
        results = []
        for start in range(0,len(allh),350):
            results.extend(gp(f'signatures({row},{allh[start:start+350]})'))
        return results
    with ThreadPoolExecutor(4) as pool:
        fields = list(pool.map(runner,rows))
    index = defaultdict(list)
    matching = []
    records, exceptions, groups = {}, [], Counter()
    for i,group in enumerate(fields):
        for j,result in enumerate(group):
            if not result:
                continue
            key,d,gal = result
            groups[gal]+=1
            if gal<120:
                exceptions.append(record(curve,rows,allh[j],i))
            for q,k,e in index[key]:
                a,b = VECTORS[curve][i]
                c,t = VECTORS[curve][q]
                if (a*t-b*c)%5==0 or d*e<0 or isqrt(d*e)**2!=d*e:
                    continue
                for ii,jj in [(i,j),(q,k)]:
                    if (ii,jj) not in records:
                        records[ii,jj]=record(curve,rows,allh[jj],ii)
                matching.append([records[i,j],records[q,k]])
            index[key].append((i,j,d))
    dest=HERE/f'{curve}-shared.json'
    dest.write_text(json.dumps(dict(curve=curve,height=maxheight,sparse_two=sparse_two,sparse_three=sparse_three,sections=12*len(allh),counts=groups,exceptional=exceptions,pairs=matching),separators=(',',':'))+'\n')
    print(curve,maxheight,len(matching),'exact independent pairs')


if __name__=='__main__':
    p=ArgumentParser()
    p.add_argument('curve',choices=['2834','196794'])
    p.add_argument('--height',type=int,default=3)
    p.add_argument('--sparse-two',type=int,default=0)
    p.add_argument('--sparse-three',type=int,default=0)
    args=p.parse_args()
    work(args.curve,args.height,args.sparse_two,args.sparse_three)
