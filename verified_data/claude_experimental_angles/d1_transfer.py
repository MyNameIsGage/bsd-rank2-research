"""Out-of-rank transfer of the frozen E2 winner (rank-0 trained): f = -(sqrt(logH/sqrt(T)) + log tam)/logH
(sign chosen so that larger f <-> larger Sha on rank-0 train).  AUC for Sha>1 on rank 1 (Cremona sample) and rank 2 (search set)."""
import json, glob, math, numpy as np, sys
sys.path.insert(0, '.')
from evolve import auc
from d1_run import load_cremona, parse
f = lambda d: -(math.sqrt(d['logH'] / math.sqrt(d['tors'])) + math.log(d['tam'])) / d['logH']
per = lambda d: -math.log(d['bsdper'])
rows = load_cremona(); res = {}
for rk in (0, 1):
    S = [d for d in rows if d['rank'] == rk]
    y = np.array([d['sha'] > 1 for d in S], int)
    res[f'rank{rk}_cremona'] = dict(n=len(S), pos=int(y.sum()), auc_E2=auc(np.array([f(d) for d in S]), y), auc_period_oracle=auc(np.array([per(d) for d in S]), y))
meta = {r['label']: r for r in json.load(open('rank2_meta.json'))}
R2 = []
for g in glob.glob('featr2_*.txt'):
    for l in open(g):
        d = parse(l); d.update(meta[d['label']]); R2.append(d)
y = np.array([d['sha'] > 1 for d in R2], int)
res['rank2_search'] = dict(n=len(R2), pos=int(y.sum()), auc_E2=auc(np.array([f(d) for d in R2]), y), auc_period_oracle=auc(np.array([per(d) for d in R2]), y),
                           auc_logN=auc(np.array([math.log(d['N']) for d in R2]), y))
print(json.dumps(res, indent=1)); json.dump(res, open('d1_transfer.json', 'w'), indent=1)
