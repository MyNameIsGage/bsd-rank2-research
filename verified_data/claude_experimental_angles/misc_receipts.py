"""Receipts for numbers first computed inline: rank-2 visibility counts (N<10^4), twist-set size, rank-2 positive factorizations."""
import json, glob, subprocess
exec(open('d2_visibility.py').read().split("res = {}")[0])
out = {'rank2_optimal_N_lt_1e4_with_rank_ge3_congruent_partner': {}}
for q in (3, 5, 7):
    n = v = 0
    for k, d in opt.items():
        if d['rank'] != 2 or not irred(k, q): continue
        n += 1
        if any(opt[m]['rank'] > 2 and irred(m, q) and cong(k, m, d['N'], q) for m in bylevel[d['N']] if m != k): v += 1
    out['rank2_optimal_N_lt_1e4_with_rank_ge3_congruent_partner'][f'q={q}'] = f'{v}/{n}'
out['twist_rank2_rows'] = sum(1 for g in glob.glob('searches/tw*_*.txt') for _ in open(g))
out['twist_rank2_sha_gt1'] = sum(1 for g in glob.glob('searches/tw*_*.txt') for l in open(g) if l.split(';')[4] not in ('1', 'NA'))
M = json.load(open('rank2_meta.json'))
pos = [r for r in M if r['sha'] > 1]
gp = r'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe'
cmd = 'foreach([' + ','.join(str(r['N']) for r in pos) + '],N,print(N," ",factor(N)))'
fac = subprocess.run([gp, '-q'], input=cmd, capture_output=True, text=True).stdout.strip().splitlines()
out['rank2_sha4_factorizations'] = {r['ainvs']: f for r, f in zip(pos, [l for l in fac if not l.startswith(' ')])}
print(json.dumps(out, indent=1)); json.dump(out, open('misc_receipts.json', 'w'), indent=1)
