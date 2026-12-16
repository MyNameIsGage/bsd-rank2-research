"""Recompute all raw bin totals with direct PARI calls, retaining the normalization factor."""
import csv
import json
import subprocess
import sys
from pathlib import Path
from math import comb

here = Path(__file__).resolve().parent
previous = here.parent / 'obligation1_codex_ranks23'


def check():
    sys.path.insert(0, str(previous))
    from audit import run
    rows = {int(v['r']): v for v in csv.DictReader((previous / 'rows.csv').open())}
    code = ''
    for r in (281, 1171, 10711, 1831):
        v = rows[r]
        q, g, n = map(int, (v['q'], v['g'], v['N']))
        model = '[0,1,1,-2,0]' if n == 389 else '[1,0,0,0,1]'
        code += f"""E=ellinit({model});[M,s]=msfromell(E,1);D=denominator(s);
r={r};q={q};g=Mod({g},r);u=1;V=vector(q);
for(i=0,r-2,V[1+(-i)%q]+=D*mseval(M,s,[oo,lift(u)/r]);u*=g)
print([r,q,D,V])
"""
    lines = run(code)
    assert len(lines) == 4
    for line in lines:
        r, q, den, bins = json.loads(line)
        raw = sum(comb(i,2)*s for i,s in enumerate(bins))
        assert raw == int(rows[r]['raw'])
        assert raw*pow(den,-1,q)%q == int(rows[r]['h'])
        assert (r-1)%q == 0 and (r-1)%(q*q) != 0
        assert all(x%den == 0 for x in bins)
        print('[VERIFIED NUMERICALLY]', r, q, 'den', den, 'raw', raw,
              'bins', bins, 'normalized', [x//den for x in bins], 'h', rows[r]['h'])


if __name__ == '__main__':
    if len(sys.argv)==1:
        subprocess.run([sys.executable,'-B',__file__,'worker'],timeout=75,check=True)
    else:
        check()
