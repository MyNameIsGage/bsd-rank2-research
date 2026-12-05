"""Reproducibility record: the job generators that were run inline during the session, collected in one file.
Each function writes the GP job files into jobs/ exactly as used. Run order and gp invocations are in README.md.
NOTE: rank2_meta.json is the frozen record of the rank-2 dataset and its train/test split (split = parity of the
last integer in the source file name, decided before any rank-2 analysis). Rebuilding it re-reads searches/."""
import json, glob, random, re
import os

ALLBSD = os.environ.get('BSD_ALLBSD', 'allbsd.txt')  # Cremona allbsd.txt


def allbsd():
    return [l.split() for l in open(ALLBSD)]


def sha(r):
    return int(round(float(r[10])))


def rank2_meta():
    rows, seen = [], set()
    for f in sorted(glob.glob('searches/rank2_search*.txt')):
        for l in open(f):
            p = l.strip().split(';'); a = p[0].replace(' ', '')
            if a in seen: continue
            seen.add(a); rows.append(dict(ainvs=a, N=int(p[1]), sha=int(p[2]), shaf=p[3], file=f.split('/')[-1], src='random_search'))
    for f in sorted(glob.glob('searches/tw*_*.txt')):
        for l in open(f):
            p = l.strip().split(';')
            if p[4] == 'NA' or p[2].replace(' ', '') in seen: continue
            a = p[2].replace(' ', ''); seen.add(a)
            rows.append(dict(ainvs=a, N=int(p[3]), sha=int(p[4]), shaf=p[5], file=f.split('/')[-1], src='twist_' + p[0] + '_d' + p[1]))
    for i, r in enumerate(rows):
        k = int(re.findall(r'\d+', r['file'])[-1]); r['split'] = 'test' if k % 2 else 'train'; r['label'] = 'R2_%05d' % i
    return rows


def gens_table():
    g = {}
    for f in glob.glob('searches/rank2_search*.txt'):
        for l in open(f):
            p = l.strip().split(';'); g[p[0].replace(' ', '')] = p[4].replace(' ', '')
    for f in glob.glob('searches/tw*_*.txt'):
        for l in open(f):
            p = l.strip().split(';')
            if p[4] != 'NA': g[p[2].replace(' ', '')] = p[6].replace(' ', '')
    return g


def jobs_rank2_features(M, ch=24):   # gp -q features.gp jobs/job_r2_XX.gp  -> featr2_*.txt
    for i in range(ch):
        part = M[i::ch]
        open(f'jobs/job_r2_{i:02d}.gp', 'w').write('L=[' + ','.join(r['ainvs'] for r in part) + '];\nT=[' + ','.join('"%s"' % r['label'] for r in part) + '];\n'
            + f'for(i=1,#L, write("featr2_{i:02d}.txt", Str(T[i],";",feat(L[i],0))));\n')


def jobs_ap(ch=24):                  # gp -q jobs/job_ap_XX.gp -> ap_*.txt (a_p, p<400, one curve per isogeny class)
    reps = [r for r in allbsd() if r[2] == '1']
    for i in range(ch):
        part = reps[i::ch]
        open(f'jobs/job_ap_{i:02d}.gp', 'w').write('L=[' + ','.join(r[3] for r in part) + '];\nT=[' + ','.join('"%s%s"' % (r[0], r[1]) for r in part) + '];\n'
            + f'for(i=1,#L, my(E=ellinit(L[i])); write("ap_{i:02d}.txt", Str(T[i],";",vector(primepi(400),k,ellap(E,prime(k))))));\n')


def jobs_d3_rank1_cremona(ch=24):    # gp -q d3.gp jobs/job_d3_XX.gp -> d3_*.txt  (rank-1 Cremona; p=2 fails: no 2-adic heights)
    rows = allbsd(); random.seed(9); J = []
    for p in (2, 3):
        pos = [r for r in rows if r[4] == '1' and sha(r) % p == 0 and int(r[0]) % p]
        neg = random.sample([r for r in rows if r[4] == '1' and sha(r) % p and int(r[0]) % p], 70)
        J += [(p, r, 1) for r in pos] + [(p, r, 0) for r in neg]
    for i in range(ch):
        part = J[i::ch]
        open(f'jobs/job_d3_{i:02d}.gp', 'w').write('J=[' + ','.join('[%d,%s,%d,"%s%s%s"]' % (p, r[3], s, r[0], r[1], r[2]) for p, r, s in part) + '];\n'
            + f'for(i=1,#J, my(o=iferr(d3(J[i][2],J[i][1],12,1),e,Str("err ",e))); write("d3_{i:02d}.txt", Str(J[i][4],";",J[i][1],";",J[i][3],";",o)));\n')


def jobs_positive_control(ch=24):    # gp -q d3.gp jobs/job_pc_XX.gp -> pc_*.txt (ellpadicbsd, rank 0, p=3,5)
    rows = allbsd(); random.seed(17); J = []
    for p in (3, 5):
        pos = [r for r in rows if r[4] == '0' and sha(r) % p == 0 and int(r[0]) % p and int(r[0]) < 5000]
        pos = random.sample(pos, min(len(pos), 40))
        neg = random.sample([r for r in rows if r[4] == '0' and sha(r) % p and int(r[0]) % p and int(r[0]) < 5000], 40)
        J += [(p, r) for r in pos + neg]
    for i in range(ch):
        part = J[i::ch]
        open(f'jobs/job_pc_{i:02d}.gp', 'w').write('J=[' + ','.join('[%d,%s,%d,"%s%s%s",%s]' % (p, r[3], sha(r), r[0], r[1], r[2], r[6]) for p, r in part) + '];\n'
            + f'for(i=1,#J, my(E=ellinit(J[i][2]),p=J[i][1],o); if(ellap(E,p)%p==0, next); o=iferr(my(B=ellpadicbsd(E,p,8)); [B[1],valuation(B[2],p),lift(B[2]+O(p^4))],e,Str("err ",e)); write("pc_{i:02d}.txt",Str(J[i][4],";",p,";",J[i][3],";",J[i][5],";",o)));\n')


def jobs_d3_rank1_search(ch=12):     # gp -q d3.gp jobs/job_d3r1_XX.gp -> d3r1_*.txt
    rows, seen = [], set()
    for f in sorted(glob.glob('searches/rank1_search_*.txt')):
        for l in open(f):
            p = l.strip().split(';'); a = p[0].replace(' ', '')
            if a in seen: continue
            seen.add(a); rows.append((a, int(p[1]), int(p[2]), p[4].replace(' ', '')))
    random.seed(21)
    J = [r for r in rows if r[2] == 9] + random.sample([r for r in rows if r[2] == 1], 200) + random.sample([r for r in rows if r[2] == 4], 60)
    for i in range(ch):
        part = J[i::ch]
        open(f'jobs/job_d3r1_{i:02d}.gp', 'w').write('default(parisize,3*10^8); default(parisizemax,10^9);\nJ=[' + ','.join('[%s,%s,%d]' % (r[0], r[3], r[2]) for r in part) + '];\n'
            + 'for(i=1,#J, my(E=ellinit(J[i][1]),g=[J[i][2]],o); foreach([3,5,7],p, if(ellglobalred(E)[1]%p==0 || ellap(E,p)%p==0, next); '
            + 'o=iferr(my(R=ellpadicregulator(E,p,10,g)); [valuation(R,p), depth(E,g[1],p)],e,Str("err ",e)); '
            + f'write("d3r1_{i:02d}.txt",Str(J[i][1],";",ellglobalred(E)[1],";",J[i][3],";",p,";",o))));\n')


def jobs_wildcard(M, ch=24):         # gp -q jobs/job_w_XX.gp -> w_*.txt (ellrank on every rank-2 curve)
    for i in range(ch):
        part = M[i::ch]
        open(f'jobs/job_w_{i:02d}.gp', 'w').write('default(parisize,3*10^8); default(parisizemax,1500*10^6);\nJ=[' + ','.join('[%s,%d,"%s"]' % (r['ainvs'], r['sha'], r['label']) for r in part) + '];\n'
            + f'for(i=1,#J, my(E=ellinit(J[i][1]),o=iferr(ellrank(E)[1..3],e,"err")); write("w_{i:02d}.txt",Str(J[i][3],";",J[i][2],";",o)));\n')


def jobs_modsym(ch=28):              # gp -q d2_ms.gp jobs/job_ms_XX.gp -> ms_*.txt ; job list d2_ms_jobs.json
    exec(open('d2_visibility.py').read().split("res = {}")[0], globals())
    rows = allbsd(); ainv = {r[0] + r[1]: r[3] for r in rows if r[2] == '1'}
    random.seed(3); jobs = []
    for q in (3, 5, 7):
        pos = [k for k, d in opt.items() if d['sha'] % q == 0 and d['N'] <= 4000 and irred(k, q)]
        neg = random.sample([k for k, d in opt.items() if d['sha'] % q and d['N'] <= 4000 and irred(k, q)], 40)
        for k, ispos in [(k, True) for k in pos] + [(k, False) for k in neg]:
            N = opt[k]['N']; partners = [m for m in bylevel[N] if m != k and irred(m, q) and cong(k, m, N, q)]
            jobs.append(dict(cls=k, q=q, pos=ispos, vis=any(opt[m]['rank'] > opt[k]['rank'] for m in partners), rank=opt[k]['rank'], sha=opt[k]['sha']))
    json.dump(jobs, open('d2_ms_jobs.json', 'w'), indent=0)
    uniq = sorted({j['cls'] for j in jobs}, key=lambda k: opt[k]['N'])
    for i in range(ch):
        part = uniq[i::ch]
        open(f'jobs/job_ms_{i:02d}.gp', 'w').write('L=[' + ','.join(ainv[k] for k in part) + '];\nT=[' + ','.join('"%s"' % k for k in part) + '];\n'
            + f'for(i=1,#L, write("ms_{i:02d}.txt", Str(T[i],";",cong(L[i]))));\n')


def jobs_rank2_algebraic():          # gp -q jobs/job_r2_alg.gp -> r2_alg.txt ; gp -q d3.gp jobs/job_d3r2.gp -> d3r2.txt ; gp -q jobs/job_sel2.gp -> sel2.txt
    M = json.load(open('rank2_meta.json')); g = gens_table()
    random.seed(5)
    S = [r for r in M if r['sha'] > 1] + random.sample([r for r in M if r['sha'] == 1], 400)
    open('jobs/job_r2_alg.gp', 'w').write('L=[' + ','.join(r['ainvs'] for r in S) + '];\nG=[' + ','.join(g[r['ainvs']] for r in S) + '];\nT=[' + ','.join('"%s"' % r['label'] for r in S) + '];\n'
        + 'for(i=1,#L, my(E=ellinit(L[i]),rk=ellrank(E),R=matdet(ellheightmatrix(E,G[i]))); write("r2_alg.txt", Str(T[i],";",rk[1..3],";",R,";",ellbsd(E))));\n')
    random.seed(13)
    S = [r for r in M if r['sha'] > 1 and r['N'] % 2] + random.sample([r for r in M if r['sha'] == 1 and r['N'] % 2], 500)
    open('jobs/job_d3r2.gp', 'w').write('/* p=2 heights unsupported in PARI: depth-only run; first field -1 = no regulator */\nJ=[' + ','.join('[%s,%s,%d,"%s"]' % (r['ainvs'], g[r['ainvs']], r['sha'], r['label']) for r in S) + '];\n'
        + 'for(i=1,#J, my(E=ellinit(J[i][1]),o); if(ellap(E,2)%2==0, write("d3r2.txt",Str(J[i][4],";",J[i][3],";skip")); next); '
        + 'o=iferr(my(g=ellsaturation(E,J[i][2],100),R=-1); [R,vector(2,k,depth(E,g[k],2))],e,Str("err ",e)); write("d3r2.txt",Str(J[i][4],";",J[i][3],";",o)));\n')
    random.seed(4)
    S = [r for r in M if r['sha'] > 1] + random.sample([r for r in M if r['sha'] == 1], 17)
    open('jobs/job_sel2.gp', 'w').write('default(parisize,3*10^8); default(parisizemax,2*10^9);\nJ=[' + ','.join('[%s,%d,"%s",%d]' % (r['ainvs'], r['sha'], r['label'], r['N']) for r in S) + '];\n'
        + 'for(i=1,#J, my(E=ellinit(J[i][1]),c=iferr(#ell2cover(E),e,-1)); write("sel2.txt",Str(J[i][3],";",J[i][4],";",J[i][2],";",c,";",elltors(E)[2])));\n')


if __name__ == '__main__':
    print('generators recorded; see README.md. Not re-run automatically (would overwrite jobs/).')
