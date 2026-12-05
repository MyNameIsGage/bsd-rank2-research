"""Build the stratified Direction-1 sample from Cremona's allbsd (cached, N<10000) and write GP chunk jobs.
Split is FROZEN by conductor: train N<7000, held-out 7000<=N<10000 (decided before any search)."""
import random, json, hashlib, pathlib
import os
SRC = os.environ.get('BSD_ALLBSD', 'allbsd.txt')  # Cremona allbsd.txt, N < 10000
raw = open(SRC,'rb').read()
rows = [l.split() for l in raw.decode().splitlines()]
random.seed(20261201)
def pick(pred, k):
    c = [r for r in rows if pred(r)]
    return c if len(c) <= k else random.sample(c, k)
sha = lambda r: int(round(float(r[10])))
S = []
S += pick(lambda r: r[4]=='0' and sha(r)>1, 1300)
S += pick(lambda r: r[4]=='0' and sha(r)==1, 1300)
S += pick(lambda r: r[4]=='1' and sha(r)>1, 100)
S += pick(lambda r: r[4]=='1' and sha(r)==1, 400)
S += pick(lambda r: r[4]=='2', 400)
S += pick(lambda r: r[4]=='3', 5)
# add every other curve in the isogeny class of each rank-0/1 Sha>1 curve (for the isogeny-invariance test)
keys = {(r[0],r[1]) for r in S if sha(r)>1}
have = {(r[0],r[1],r[2]) for r in S}
S += [r for r in rows if (r[0],r[1]) in keys and (r[0],r[1],r[2]) not in have]
meta = [dict(label=f"{r[0]}{r[1]}{r[2]}", N=int(r[0]), cls=r[0]+r[1], ainvs=r[3], rank=int(r[4]), tors=int(r[5]),
             tam=int(r[6]), Omega=float(r[7]), L=float(r[8]), Reg=float(r[9]), sha=sha(r),
             split='train' if int(r[0])<7000 else 'test', source='cremona_allbsd') for r in S]
json.dump(dict(source=SRC, sha256=hashlib.sha256(raw).hexdigest(), n=len(meta), rows=meta),
          open('sample_meta.json','w'), indent=0)
chunks = 24
for i in range(chunks):
    part = meta[i::chunks]
    with open(f'job_feat_{i:02d}.gp','w') as f:
        f.write('L=[' + ','.join(m['ainvs'] for m in part) + '];\n')
        f.write('T=[' + ','.join('"%s"'%m['label'] for m in part) + '];\n')
        f.write(f'for(i=1,#L, write("feat_{i:02d}.txt", Str(T[i],";",feat(L[i],1))));\n')
print(len(meta), sum(m['sha']>1 for m in meta))
