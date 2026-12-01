"""Wildcard: BSD-consistency test at rank 2. For each of the 16,706 rank-2 curves, compare PARI ellrank's
[r1,r2,s] (2-descent; s = 2-rank of the part of Sha[2] certified via the Cassels pairing, per PARI's documentation)
with the analytic label Sha_an.  Prediction under BSD: s>0 => 4 | Sha_an, and r1=r2=2 for every curve."""
import glob, json
from collections import Counter
c = Counter(); bad = []
for f in glob.glob('w_*.txt'):
    for l in open(f):
        lab, s, o = l.strip().split(';')
        if o == 'err': c[('err', s)] += 1; continue
        r1, r2, sh = json.loads(o); c[(int(s), r1, r2, sh)] += 1
        if (sh > 0) != (int(s) > 1) or r1 != 2 or r2 != 2: bad.append((lab, s, o))
res = {str(k): v for k, v in sorted(c.items(), key=str)}
res['inconsistent_rows'] = bad
print(json.dumps(res, indent=1)); json.dump(res, open('wildcard_descent_vs_analytic.json', 'w'), indent=1)
