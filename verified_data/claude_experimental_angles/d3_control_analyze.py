"""Direction 3 positive control: p-adic BSD via PARI ellpadicbsd on rank-0 curves (N<5000), p=3,5 good ordinary.
Prediction: v_p(L_p) = v_p(#Sha_an). Also records cases where L_p != Sha mod p^4 (normalization factor)."""
import json
from collections import Counter
c = Counter(); odd = []; errs = Counter()
for l in open('pc_all.txt'):
    lab, p, s, tam, o = l.strip().split(';'); p = int(p); s = int(s)
    if o.startswith('err'): errs['memory/stack' if 'stack' in o or 'memory' in o else o] += 1; continue
    r, v, val = eval(o); vs = 0; t = s
    while t % p == 0: vs += 1; t //= p
    c[f'p={p} v(Sha)={vs} v(Lp)={v}'] += 1
    if val % p**4 != s % p**4: odd.append(dict(curve=lab, p=p, sha=s, tam=tam, Lp_mod_p4=val, ratio_hint=val / s))
res = dict(table=dict(c), errors=dict(errs), mismatch_mod_p4=odd)
print(json.dumps(res, indent=1)); json.dump(res, open('d3_positive_control.json', 'w'), indent=1)
