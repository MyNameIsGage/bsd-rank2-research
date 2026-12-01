"""Per-curve verdicts for the named benchmark curves (bench_table.txt from bench.gp).
- E2 formula f = -(sqrt(logH/sqrt T) + log tam)/logH (rank-0 trained, frozen): percentile among Sha=1 curves of the same
  rank (Cremona sample for ranks 0,1; rank-2 search set for rank 2). High percentile = formula 'predicts' large Sha.
- R_vis (Direction 2) where the level is < 10^4 (a_p table); 2-descent output and dim Sel_2."""
import json, math, glob, sys
sys.path.insert(0, '.')
from d1_run import parse, load_cremona
known = {'389a1': (2, 1), '433a1': (2, 1), '571b1': (2, 1), '1141a1': (2, 1), '2834d1': (0, 25), '196794cd1': (1, 25), '194040.cu1': (2, 4), '53295337.a1': (2, 9)}
E2f = lambda d: -(math.sqrt(d['logH'] / math.sqrt(d['tors'])) + math.log(d['tam'])) / d['logH']
crem = load_cremona()
meta = {r['label']: r for r in json.load(open('rank2_meta.json'))}
r2 = []
for l in open('featr2_all.txt'):
    d = parse(l); d.update(meta[d['label']]); r2.append(d)
ref = {0: [E2f(d) for d in crem if d['rank'] == 0 and d['sha'] == 1], 1: [E2f(d) for d in crem if d['rank'] == 1 and d['sha'] == 1],
       2: [E2f(d) for d in r2 if d['sha'] == 1]}
exec(open('d2_visibility.py').read().split("res = {}")[0])
out = []
for l in open('bench_table.txt'):
    p = l.strip().split(';'); lab = p[0]; d = parse(';'.join([lab] + p[1:19])); rk, sha = known[lab]
    v = E2f(d); pct = sum(x < v for x in ref[rk]) / len(ref[rk])
    row = dict(curve=lab, N=d['N'], rank=rk, sha_an=sha, tam=d['tam'], tors=d['tors'], moddeg_over_c2=d['md'] if d['md'] > 0 else None,
               nonsurj_flags_2_3_5_7_11_13=d['ns'], root_number=d['w'], E2_formula=v, E2_percentile_vs_sha1_same_rank=round(pct, 3),
               ellrank=json.loads(p[19]), dim_Sel2=int(p[20]), torsion=p[21])
    if d['N'] < 10000:
        cls = lab.rstrip('0123456789')
        for q in (3, 5, 7):
            if irred(cls, q):
                row[f'R_vis_q{q}'] = any(opt[m]['rank'] > rk and irred(m, q) and cong(cls, m, d['N'], q) for m in bylevel[d['N']] if m != cls)
    out.append(row); print(json.dumps(row))
json.dump(out, open('bench_results.json', 'w'), indent=1)
