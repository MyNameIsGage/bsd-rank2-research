"""Direction 1, rank-2 arm: separate analytic Sha=4 from Sha=1 among 16,706 rank-2 curves (frozen file-parity split).
Modular degree unavailable at these conductors; feature set = BASE minus logmd. Usage: python d1_rank2.py <exp>"""
import json, glob, sys, math, numpy as np
sys.path.insert(0, '.')
from evolve import evolve, raw, show, auc
from d1_run import parse, BASE
meta = {r['label']: r for r in json.load(open('rank2_meta.json'))}
rows = []
for f in sorted(glob.glob('featr2_*.txt')):
    for l in open(f):
        d = parse(l); d.update(meta[d['label']]); rows.append(d)
names = [n for n in BASE if n != 'logmd']
def V(d):
    return [math.log(d['N']), d['nbad'], d['nadd'], d['nmult'], math.log(d['tam']), math.log(d['maxc']), d['tors'], d['w'], d['nneg'],
            d['logD'], d['logH'], d['logj'], d['isod'], math.log(d['maxiso'])] + list(d['ns']) + list(d['ap']) + [d['logD'] / math.log(d['N'])]
tr = [d for d in rows if d['split'] == 'train']; te = [d for d in rows if d['split'] == 'test']
Xtr = np.array([V(d) for d in tr]); Xte = np.array([V(d) for d in te])
ytr = np.array([d['sha'] > 1 for d in tr], int); yte = np.array([d['sha'] > 1 for d in te], int)
I = {n: i for i, n in enumerate(names)}
exp = sys.argv[1]; res = dict(n_train=len(tr), pos_train=int(ytr.sum()), n_test=len(te), pos_test=int(yte.sum()))
if exp == 'B':
    for n in ['logN', 'logD', 'logH', 'szpiro', 'logtam', 'tors']:
        res[n] = dict(train=auc(Xtr[:, I[n]], ytr), test=auc(Xte[:, I[n]], yte))
    per_tr = np.log([d['bsdper'] for d in tr]); per_te = np.log([d['bsdper'] for d in te])
    res['oracle_minus_log_OmegaTam_over_T2'] = dict(train=auc(-per_tr, ytr), test=auc(-per_te, yte))
    # where do the positives sit in the period ranking?
    o = np.argsort(per_te); res['test_positive_ranks_by_period(0=smallest)'] = sorted(int(np.where(o == i)[0][0]) for i in np.where(yte)[0])
if exp == 'S':
    for s in range(3):
        t, f = evolve(Xtr, ytr, names, 'auc', 500 + s, tlimit=22)
        res['seed%d' % s] = dict(formula=show(t, names), train=raw(t, Xtr, ytr, 'auc'), test=raw(t, Xte, yte, 'auc'))
if exp == 'N':
    rng = np.random.default_rng(11)
    for s in range(4):
        yp = rng.permutation(ytr)
        t, f = evolve(Xtr, yp, names, 'auc', 600 + s, tlimit=18)
        res['null%d' % s] = dict(formula=show(t, names), train=raw(t, Xtr, yp, 'auc'), test=raw(t, Xte, yte, 'auc'))
print(json.dumps(res, indent=1)); json.dump(res, open(f'd1_rank2_{exp}.json', 'w'), indent=1)
