"""Do a_2..a_13 carry L-value information? Spearman of the partial Euler product log prod_{p<=13, p!|N}(1-a_p/p+1/p)^-1
against log L(E,1) and against log Sha, rank 0 Cremona sample (train and test)."""
import json, math, numpy as np, sys
sys.path.insert(0, '.')
from d1_run import load_cremona
from evolve import spearman
P = [2, 3, 5, 7, 11, 13]
rows = [d for d in load_cremona() if d['rank'] == 0]
def eul(d):
    return -sum(math.log(1 - a / p + 1 / p) for p, a in zip(P, d['ap']) if d['N'] % p)
res = {}
for s in ('train', 'test'):
    S = [d for d in rows if d['split'] == s]
    e = np.array([eul(d) for d in S]); L = np.log([d['L'] for d in S]); sh = np.log([d['sha'] for d in S])
    per = np.log([d['bsdper'] for d in S])
    resid = sh + per  # = log L for rank 0 under BSD
    res[s] = dict(n=len(S), spearman_euler_vs_logL=spearman(e, L), spearman_euler_vs_logSha=spearman(e, sh),
                  spearman_euler_vs_logSha_plus_logPeriod=spearman(e, resid))
print(json.dumps(res, indent=1)); json.dump(res, open('d1_euler.json', 'w'), indent=1)

# Does the Euler product add to the period term?  BSD rank 0: log Sha = log L - log(Omega*Tam/T^2).
for s in ('train', 'test'):
    S = [d for d in rows if d['split'] == s]
    e = np.array([eul(d) for d in S]); per = np.log([d['bsdper'] for d in S]); sh = np.log([d['sha'] for d in S])
    res[s]['spearman_minus_logPeriod_vs_logSha'] = spearman(-per, sh)
    res[s]['spearman_euler_minus_logPeriod_vs_logSha'] = spearman(e - per, sh)
print(json.dumps(res, indent=1)); json.dump(res, open('d1_euler.json', 'w'), indent=1)
