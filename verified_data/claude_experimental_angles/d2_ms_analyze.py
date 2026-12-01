"""Analyse the full modular-symbol congruence probe (d2_ms.gp) on the completed curves (N <= ~2900)."""
import json, glob
jobs = json.load(open('d2_ms_jobs.json'))
done = {}
for f in glob.glob('ms_*.txt'):
    for l in open(f):
        k, o = l.strip().split(';'); done[k] = eval(o)
out = []
for j in jobs:
    if j['cls'] not in done: continue
    N, pieces = done[j['cls']]; q = j['q']
    rat = [g for d, g in pieces if d == 1 and g % q == 0]
    nonrat = [(d, g) for d, g in pieces if d > 1 and g % q == 0]
    out.append(dict(cls=j['cls'], N=N, q=q, positive=j['pos'], rank=j['rank'], sha=j['sha'], R_vis=j['vis'],
                    cong_rational=bool(rat), cong_nonrational=bool(nonrat), nonrational_dims=[d for d, g in nonrat]))
summ = {}
for q in (3, 5, 7):
    for pos in (True, False):
        S = [o for o in out if o['q'] == q and o['positive'] == pos]
        if not S: continue
        summ[f'q={q} {"pos" if pos else "neg"}'] = dict(n=len(S), R_vis=sum(o['R_vis'] for o in S),
             any_full_congruence=sum(o['cong_rational'] or o['cong_nonrational'] for o in S),
             nonrational_only=sum(o['cong_nonrational'] and not o['cong_rational'] for o in S),
             no_congruence=sum(not (o['cong_rational'] or o['cong_nonrational']) for o in S))
print(json.dumps(summ, indent=1))
for o in out:
    if o['positive'] and not o['R_vis']: print('R_vis miss:', o)
json.dump(dict(summary=summ, rows=out), open('d2_ms_results.json', 'w'), indent=1)
