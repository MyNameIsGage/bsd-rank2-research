"""Direction 2: Hecke-congruence ('visibility') fingerprint of Sha[q], no L-values used by the detector.
For each optimal curve E (Cremona number 1) of conductor N<10000 and q in {3,5,7}:
  F ~_q E  iff  a_p(E) = a_p(F) mod q for every prime p<400 with p not dividing N*q (heuristic: below Sturm bound for large N).
Rules fixed by Cremona-Mazur / Agashe-Stein visibility theory BEFORE looking at data:
  R_vis : exists F ~_q E at the same level with rank(F) > rank(E)
  R_cong: exists F ~_q E at the same level (any rank)
Only curves with certified-irreducible rho_bar_q (some Frobenius with irreducible char poly mod q) are scored.
Ground truth: q | Sha_an(E) from Cremona's allbsd. Frozen split: train N<7000, test 7000<=N<10000."""
import glob, json, collections
def primes(n):
    s=[1]*n; s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=[0]*len(s[i*i::i])
    return [i for i in range(n) if s[i]]
P = primes(400)
ap = {}
for f in glob.glob('ap_*.txt'):
    for l in open(f):
        k, v = l.strip().split(';'); ap[k] = [int(x) for x in v.strip('[]').split(',')]
rows = [l.split() for l in open(r'C:/Users/BanyAI/Documents/Codex/2026-11-27/g/work/ten/allbsd.txt')]
opt = {r[0]+r[1]: dict(N=int(r[0]), rank=int(r[4]), sha=int(round(float(r[10]))), tam=int(r[6]), tors=int(r[5])) for r in rows if r[2]=='1'}
bylevel = collections.defaultdict(list)
for k, d in opt.items(): bylevel[d['N']].append(k)
def leg(a, q):
    a %= q
    return 0 if a == 0 else (1 if pow(a, (q-1)//2, q) == 1 else -1)
def irred(k, q):
    """True if some good p<400 has x^2 - a_p x + p irreducible mod q (certifies rho_bar_q irreducible)."""
    N = opt[k]['N']
    return any(leg(x*x - 4*p, q) == -1 for p, x in zip(P, ap[k]) if N % p and p != q)
def cong(a, b, N, q):
    return all((x-y) % q == 0 for p, x, y in zip(P, ap[a], ap[b]) if N % p and p != q)
res = {}
examples = collections.defaultdict(list)
for q in (3, 5, 7):
    tab = {s: collections.Counter() for s in ('train', 'test')}
    for k, d in opt.items():
        N = d['N']; split = 'train' if N < 7000 else 'test'
        if not irred(k, q): continue   # visibility theory needs rho_bar_q irreducible; Eisenstein congruences excluded
        partners = [m for m in bylevel[N] if m != k and irred(m, q) and cong(k, m, N, q)]
        vis = any(opt[m]['rank'] > d['rank'] for m in partners)
        pos = d['sha'] % q == 0
        tab[split][(pos, vis, bool(partners))] += 1
        if pos and len(examples[q]) < 400:
            examples[q].append(dict(curve=k, rank=d['rank'], sha=d['sha'], vis=vis, partners=[(m, opt[m]['rank']) for m in partners]))
    out = {}
    for s, c in tab.items():
        P1 = sum(v for (p, vv, cc), v in c.items() if p); N0 = sum(v for (p, vv, cc), v in c.items() if not p)
        tp = sum(v for (p, vv, cc), v in c.items() if p and vv); fp = sum(v for (p, vv, cc), v in c.items() if (not p) and vv)
        tpc = sum(v for (p, vv, cc), v in c.items() if p and cc); fpc = sum(v for (p, vv, cc), v in c.items() if (not p) and cc)
        out[s] = dict(positives=P1, negatives=N0,
                      R_vis=dict(recall=tp/P1 if P1 else None, false_pos_rate=fp/N0, precision=tp/(tp+fp) if tp+fp else None, tp=tp, fp=fp),
                      R_cong=dict(recall=tpc/P1 if P1 else None, false_pos_rate=fpc/N0, precision=tpc/(tpc+fpc) if tpc+fpc else None, tp=tpc, fp=fpc))
    res['q=%d' % q] = out
    print(q, json.dumps(out))
json.dump(dict(results=res, examples=examples), open('d2_visibility.json', 'w'), indent=1)
