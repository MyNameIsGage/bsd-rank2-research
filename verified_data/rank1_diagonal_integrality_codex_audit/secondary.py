"""Secondary control with K=Q(sqrt(-7)) and 433a1, p=11."""
from produce import execute,HERE
from theta import polynomial,shifted,unitroot,reflections
import json

TBL=[0,0,88,22,86,7,10,12,29,88,48]
p=11
a=p-sum((y*y+x*y-x**3-1)%p==0 for x in range(p) for y in range(p))
m=p*p
A=unitroot(p,a,m)
rows=execute("brandt.gp","tower(7,11,3);","levelN=433;")
raw={}
for row in rows:
    k,s=row.split(" ",1)
    raw.setdefault(k,[]).append(json.loads(s))
F={0:[0]}
V={0:{0:0}}
assert raw["orbit"][0][2]==[0]
for j,k,W in raw["values"]:
    q=p**k
    V[k]=dict(zip((i for i in range(q) if i%p),W,strict=True))
    if k>1:
        for i,v in V[k-1].items():
            assert sum(V[k][i+t*q//p] for t in range(p))==a*v-V[k-2][i%(q//m)]
    F[k]=[sum(V[k][pow(t,q//p,q)*pow(1+p,i,q)%q] for t in range(1,p)) for i in range(q//p)]
    assert sum(F[k])==0
z=[(A*v-F[2][i%p])*pow(A,-3,m)%m for i,v in enumerate(F[3])]
y=polynomial(z,p,m)
print(y,reflections(z,m))
assert y[:2]==[0,0] and y[2]%p==0 and y[2] and y[3]%p==0 and y[4]%p
fits=[]
for b in range(m):
    w=polynomial(shifted(z,b),p,m)
    c=86*pow(w[4],-1,m)%m
    if [t*c%m for t in w]==TBL:
        fits.append([c,b])
print(fits)
assert fits
raw.update(coefficients=y,k=reflections(z,m),matches=fits,table=TBL)
(HERE/"secondary.json").write_text(json.dumps(raw,separators=(",",":"))+"\n")
