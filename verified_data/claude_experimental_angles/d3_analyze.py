"""Direction 3 analysis: rank-1 curves, p in {3,5,7} good ordinary. Compare v_p(Reg_p) and formal-group depth
between Sha[p]!=0 and Sha[p]=0 with an exact-ish permutation test (20000 shuffles) on the mean."""
import glob, json, random
from collections import Counter, defaultdict
D = defaultdict(list)
for f in glob.glob('d3r1_*.txt'):
    for l in open(f):
        a, N, s, p, o = l.strip().split(';'); p = int(p); s = int(s)
        if o.startswith('err'): D[(p, 'err')].append(a); continue
        v, d = eval(o); D[(p, s % p == 0)].append((v, d, s, a))
res = {}
rng = random.Random(1)
def perm(x, y, n=20000):
    obs = sum(x)/len(x) - sum(y)/len(y); allv = x + y; k = len(x); c = 0
    for _ in range(n):
        rng.shuffle(allv); d = sum(allv[:k])/k - sum(allv[k:])/len(y)
        c += abs(d) >= abs(obs) - 1e-12
    return obs, c / n
for p in (3, 5, 7):
    P, Q = D.get((p, True), []), D.get((p, False), [])
    r = dict(n_sha_p=len(P), n_ctrl=len(Q), errors=len(D.get((p, 'err'), [])))
    if P and Q:
        for name, i in (('v_p(Reg_p)', 0), ('depth', 1)):
            r[name] = dict(pos_hist=dict(Counter(x[i] for x in P)), ctrl_hist=dict(Counter(x[i] for x in Q)))
            r[name]['mean_diff'], r[name]['perm_p'] = perm([x[i] for x in P], [x[i] for x in Q])
        # rank 1: depth and v(Reg) are tied: h_p(P) ~ log_p(mP)^2 / m^2 ... record the identity check
        r['vReg_minus_2depth_hist'] = dict(Counter(x[0] - 2 * x[1] for x in P + Q))
    res['p=%d' % p] = r
print(json.dumps(res, indent=1)); json.dump(res, open('d3_rank1_results.json', 'w'), indent=1)
