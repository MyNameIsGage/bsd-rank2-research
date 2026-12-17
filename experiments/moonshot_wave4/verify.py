"""Offline replay of every tame coefficient from cusp pairs, plus cross-receipt checks."""
from fractions import Fraction as Q
import json
from math import comb, prod
import sys
import subprocess
from tame import HERE, CASES, prime

assert __debug__
def residue(x,q):
    return x.numerator*pow(x.denominator,-1,q)%q

def load(name):
    return json.loads((HERE/f'{name}.json').read_text())

def count(rows,d):
    return (sum(bool(row['c'][d]) for row in rows),len(rows))

def check():
    index={}
    all3=[]
    total=0
    data={name:load(name) for name in CASES}
    for name,obj in data.items():
        m=obj['meta']
        d=m['rank']
        assert (m['model'],d)==CASES[name][:2] and name==m['label']
        expect={(int(q),r) for q,hi in m['limits'].items()
                for r in range(1,1+hi) if (r-1)%int(q)==0 and prime(r) and m['N']%r}
        assert len(obj['rows'])==len(expect)
        for row in obj['rows']:
            total+=1
            r,q,g=(row[k] for k in ['r','q','g'])
            expect.remove((q,r))
            assert prime(q) and d<q and m['N']%q
            assert prod(row['group'])==r+1-row['trace']
            assert sum(n%q==0 for n in row['group'])==row['qrank']
            # Independent direct-log table on all nonzero residues.
            logs={pow(g,i,r):i%q for i in range(r-1)}
            assert len(logs)==r-1
            vals=list(map(Q,obj['paired'][str(r)]))
            assert len(vals)==r//2
            sums=[Q(0)]*q
            for a,x in enumerate(vals,1):
                assert logs[a]==logs[r-a]
                sums[-logs[a]%q]+=x
                b=pow(m['N']*a,-1,r)
                assert vals[min(b,r-b)-1]==m['w']*x
            assert sum(sums)==(row['trace']-2)*Q(m['origin'])
            assert list(map(str,sums))==row['bins']
            assert [residue(x,q) for x in sums]==row['mod_bins']
            assert all(v==0 for v in row['c'][:d])
            for k in range(len(row['c'])):
                assert sum(comb(i,k)*x for i,x in enumerate(row['mod_bins']))%q==row['c'][k]
                assert sum(comb(-i%q,k)*x for i,x in enumerate(row['mod_bins']))%q==row['direct'][k]
            if m['grid']:
                assert row['worst_grid_radius']<row['half_step_floor']
                assert all(v.denominator==1 for v in vals)
            index[m['N'],q,r,name]=row
            if q==157 and d==4:
                assert row['c'][:5]==[0,0,0,0,104] and r==1571
                print("234446a1 inverse binomial sums before reduction",
                      [str(sum(x*comb(i,k) for i,x in enumerate(sums))) for k in range(5)])
                print("paired range",min(vals),max(vals),"nonzero",sum(x!=0 for x in vals))
        assert not expect
        rows=obj['rows']
        nonsplit=[z for z in rows if z['qrank']<2]
        if d==3:
            all3.extend(nonsplit)
        print(name,"rank",d,"non-split",count(nonsplit,d),"deg 2",count(nonsplit,2),
              "deg 3",count(nonsplit,3),"polynomial zero",sum(not any(z['mod_bins']) for z in nonsplit),
              "split",count([z for z in rows if z['qrank']==2],d))
        if d>=3:
            print("by q",[(q,*count([z for z in nonsplit if z['q']==q],d))
                          for q in sorted({z['q'] for z in rows})])
    print("rows",total,"rank three non-split",count(all3,3))
    for a,b,mult in [('1058d1','1058c1',2),('196794cd1','196794bj1',1)]:
        same=0
        for x,y in zip(data[a]['rows'],data[b]['rows'],strict=True):
            assert x['r']==y['r'] and x['mod_bins']==[t*mult%5 for t in y['mod_bins']]
            r=str(x['r'])
            for u,v in zip(data[a]['paired'][r],data[b]['paired'][r],strict=True):
                assert residue(Q(u)-mult*Q(v),5)==0
                same+=1
        print("proportional",a,b,"factor",mult,"all cusp pairs",same)
    for name in ("1058d1","N3219"):
        rows=data[name]['rows']
        print(name,"divided constants nonzero",sum(residue(sum(map(Q,z['bins']))/5,5)!=0 for z in rows))
    for name in ("17a1","20a1"):
        m=data[name]['meta']
        assert Q(m['origin'])*m['tors']**2==m['tam']
        for row in data[name]['rows']:
            J=prod(row['group'])*m['tam']//m['tors']
            assert row['c'][0]==J%row['q']
    records=[]
    for line in (HERE/'sign.txt').read_text().splitlines():
        if not line.startswith("digit "):
            continue
        N,q,r,h,x,y,z=json.loads(line[line.index('['):])
        row,=[v for k,v in index.items() if k[:3]==(N,q,r)]
        meta,=[o['meta'] for o in data.values() if o['meta']['N']==N]
        actual=row['c'][meta['rank']]
        assert z==actual and y==(-x)%q and z*meta['tors']%q==y
        implied=actual*pow(y,-1,q)%q
        if N in (1088,4123):
            assert pow(implied,(q-1)//2,q)==q-1
        records.append([N,q,r,x,actual,implied])
    assert len(records)==12
    print("N q r Jdet actual implied_Sha",records)
    lines=(HERE/'shadow.txt').read_text().splitlines()
    def vector(line):
        return list(map(Q,line[3:-1].split(', ')))
    E,F=map(vector,lines[1:3])
    assert len(E)==len(F)==277 and all(residue(x-2*y,5)==0 for x,y in zip(E,F))
    assert sum(residue(x,5)!=0 for x in F)==178
    audit=(HERE/'audit.txt').read_text().splitlines()
    for i in range(0,18,2):
        N,p,T,c,raw,dig,reg,bare,obs,ratio,sym,scaled=json.loads(audit[i].split(' => ')[1])
        bins=json.loads(audit[i+1][5:])
        assert [sum(comb(j,k)*x for j,x in enumerate(bins)) for k in range(3)]==raw
        assert [x%p for x in raw]==dig==[0,0,obs]
        assert bare==c*reg[0]%p and scaled==bare*T%p==obs
        assert (bare==obs)==(T==1)
    print("PASS")
if __name__=="__main__":
    check()
    subprocess.run([sys.executable,'-B',str(HERE/'lean'/'verify.py')],check=True,timeout=15)
