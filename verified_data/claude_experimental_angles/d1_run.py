"""Direction 1 driver. Usage: python d1_run.py <experiment>  (each experiment < 90 s)."""
import json, glob, sys, numpy as np, math, time
sys.path.insert(0, '.')
from evolve import evolve, raw, show, ev, spearman, auc

BASE = ['logN', 'nbad', 'nadd', 'nmult', 'logtam', 'logmaxc', 'tors', 'w', 'nneg', 'logD', 'logH', 'logj',
        'logmd', 'isod', 'logmaxiso', 'ns2', 'ns3', 'ns5', 'ns7', 'ns11', 'ns13',
        'ap2', 'ap3', 'ap5', 'ap7', 'ap11', 'ap13', 'szpiro']
CONTROL = ['logOmega', 'logL', 'logReg', 'logbsdper']


def parse(line):
    p = line.strip().split(';')
    lab = p[0]; v = p[1:]
    ns = json.loads(v[15]); ap = json.loads(v[16])
    from fractions import Fraction; N = int(v[0]); md = float(Fraction(v[12]))
    d = dict(label=lab, N=N, nbad=int(v[1]), nadd=int(v[2]), nmult=int(v[3]), tam=int(v[4]), maxc=int(v[5]),
             tors=int(v[6]), w=int(v[7]), nneg=int(v[8]), logD=float(v[9]), logH=float(v[10]), logj=float(v[11]),
             md=md, isod=int(v[13]), maxiso=int(v[14]), ns=ns, ap=ap, bsdper=float(v[17]))
    return d


def load_cremona():
    meta = {m['label']: m for m in json.load(open('sample_meta.json'))['rows']}
    rows = []
    for f in sorted(glob.glob('feat_*.txt')):
        for l in open(f):
            d = parse(l); d.update(meta[d['label']]); rows.append(d)
    return rows


def vec(d):
    x = [math.log(d['N']), d['nbad'], d['nadd'], d['nmult'], math.log(d['tam']), math.log(d['maxc']), d['tors'], d['w'],
         d['nneg'], d['logD'], d['logH'], d['logj'], math.log(d['md']) if d['md'] > 0 else np.nan, d['isod'],
         math.log(d['maxiso'])] + list(d['ns']) + list(d['ap']) + [d['logD'] / math.log(d['N'])]
    c = [math.log(d['Omega']), math.log(d['L']) if d.get('L', 0) > 0 else np.nan, math.log(d['Reg']), math.log(d['bsdper'])]
    return x, c


def matrices(rows, control=False):
    X = [];
    for d in rows:
        x, c = vec(d); X.append(x + c if control else x)
    return np.array(X, float)


def report(name, t, names, Xtr, ytr, Xte, yte, mode):
    out = dict(experiment=name, formula=show(t, names), size=None,
               train=raw(t, Xtr, ytr, mode), test=raw(t, Xte, yte, mode) if Xte is not None else None)
    print(json.dumps(out)); return out


if __name__ == '__main__':
    exp = sys.argv[1]; res = {}
    rows = load_cremona()
    if exp in ('E1', 'E2', 'E3', 'E4', 'E5', 'E6'):  # rank-0 frozen split
        r0 = [d for d in rows if d['rank'] == 0]
        tr = [d for d in r0 if d['split'] == 'train']; te = [d for d in r0 if d['split'] == 'test']
        ytr = np.log([d['sha'] for d in tr]); yte = np.log([d['sha'] for d in te])
        print(f"rank0 train {len(tr)} (Sha>1: {sum(d['sha']>1 for d in tr)}) test {len(te)} (Sha>1: {sum(d['sha']>1 for d in te)})")
    if exp == 'E1':  # positive control: give L, Omega, Reg -> must rediscover BSD
        names = BASE + CONTROL
        Xtr, Xte = matrices(tr, True), matrices(te, True)
        best = None
        for s in range(3):
            t, f = evolve(Xtr, ytr, names, 'spearman', s, tlimit=25)
            o = report('E1_control_seed%d' % s, t, names, Xtr, ytr, Xte, yte, 'spearman'); res[s] = o
    if exp == 'E2':  # main search: no L/Omega/Reg
        names = BASE
        Xtr, Xte = matrices(tr), matrices(te)
        for s in range(3):
            t, f = evolve(Xtr, ytr, names, 'spearman', 100 + s, tlimit=25)
            res[s] = report('E2_main_seed%d' % s, t, names, Xtr, ytr, Xte, yte, 'spearman')
    if exp == 'E3':  # permutation null
        names = BASE
        Xtr, Xte = matrices(tr), matrices(te)
        rng = np.random.default_rng(7)
        for s in range(3):  # equal budget to E2 (3 seeds x 25 s); first run used 4 x 18 s
            yp = rng.permutation(ytr)
            t, f = evolve(Xtr, yp, names, 'spearman', 200 + s, tlimit=25)
            res[s] = report('E3_null_seed%d' % s, t, names, Xtr, yp, Xte, yte, 'spearman')
    if exp == 'E4':  # hand baselines (no search)
        Xtr, Xte = matrices(tr), matrices(te); I = {n: i for i, n in enumerate(BASE)}
        def B(f, name):
            o = dict(experiment='E4_' + name, train=spearman(f(Xtr), ytr), test=spearman(f(Xte), yte),
                     train_auc=auc(f(Xtr), (ytr > 0).astype(int)), test_auc=auc(f(Xte), (yte > 0).astype(int)))
            print(json.dumps(o)); return o
        res['logN'] = B(lambda X: X[:, I['logN']], 'logN')
        res['logD'] = B(lambda X: X[:, I['logD']], 'logD')
        res['logH'] = B(lambda X: X[:, I['logH']], 'naive_height')
        res['logmd'] = B(lambda X: X[:, I['logmd']], 'log_moddeg')
        res['watkins'] = B(lambda X: X[:, I['logmd']] - X[:, I['logN']] + 2 * np.log(X[:, I['tors']]) - X[:, I['logtam']],
                           'md_T2_over_N_tam')
        res['md_over_N'] = B(lambda X: X[:, I['logmd']] - X[:, I['logN']], 'md_over_N')
        res['H_over_N'] = B(lambda X: X[:, I['logH']] / 6 - X[:, I['logN']] / 2 + 2 * np.log(X[:, I['tors']]) - X[:, I['logtam']],
                            'H^(1/6)T^2/(sqrtN tam)')
    json.dump(res, open(f'd1_{exp}.json', 'w'), indent=1)

if __name__ == '__main__' and exp in ('E5', 'E6'):
    names = BASE + ['logbsdper']
    def M(rs): return np.array([vec(d)[0] + [math.log(d['bsdper'])] for d in rs], float)
    Xtr, Xte = M(tr), M(te)
    I = {n: i for i, n in enumerate(names)}
    if exp == 'E5':
        # Is the E2 signal more than a period proxy?  Oracle: -log(Omega*Tam/T^2)
        o = dict(experiment='E5_oracle_minus_logbsdper', train=spearman(-Xtr[:, I['logbsdper']], ytr), test=spearman(-Xte[:, I['logbsdper']], yte))
        print(json.dumps(o)); res['oracle'] = o
        # correlation of the E2 winners with the period term itself
        e2 = lambda X: (np.sqrt(X[:, I['logH']] / np.sqrt(X[:, I['tors']])) + X[:, I['logtam']]) / X[:, I['logH']]
        res['E2seed2_vs_logbsdper'] = spearman(e2(Xte), Xte[:, I['logbsdper']]); print('E2 winner vs log(bsdper) on test:', res['E2seed2_vs_logbsdper'])
        # residual target: log Sha + log bsdper = log L(E,1)  -> can arithmetic invariants beat the oracle?
        for s in range(2):
            t, f = evolve(Xtr, ytr, names, 'spearman', 300 + s, tlimit=35)
            res['search_with_bsdper_%d' % s] = report('E5_search_with_bsdper_seed%d' % s, t, names, Xtr, ytr, Xte, yte, 'spearman')
    if exp == 'E6':
        # isogeny-class test: within classes where Sha varies, does the formula order Sha correctly?
        e2 = lambda X: -(np.sqrt(X[:, I['logH']] / np.sqrt(X[:, I['tors']])) + X[:, I['logtam']]) / X[:, I['logH']]
        allr = tr + te; X = M(allr)
        cls = {}
        for k, d in enumerate(allr): cls.setdefault(d['cls'], []).append(k)
        agree = tot = 0; iso_inv_feats = ['logN', 'nbad', 'nadd', 'nmult', 'w', 'nneg', 'isod'] + ['ap%d' % p for p in (2, 3, 5, 7, 11, 13)]
        nvary = 0
        for c, ks in cls.items():
            sh = [allr[k]['sha'] for k in ks]
            if len(set(sh)) < 2: continue
            nvary += 1
            v = e2(X[ks]); per = -X[ks, I['logbsdper']]
            for a in range(len(ks)):
                for b in range(len(ks)):
                    if sh[a] > sh[b]:
                        tot += 1; agree += v[a] > v[b]
        res['classes_with_varying_sha'] = nvary; res['pairs'] = tot; res['E2_formula_pair_agreement'] = agree / tot
        # isogeny-invariant features carry zero within-class information by construction
        res['isogeny_invariant_features'] = iso_inv_feats
        print(json.dumps(res))
    json.dump(res, open(f'd1_{exp}.json', 'w'), indent=1)
