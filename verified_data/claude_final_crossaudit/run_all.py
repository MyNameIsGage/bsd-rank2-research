"""One-command replay of Claude's final cross-audit (verified_data/claude_final_crossaudit).
Usage:  python -B run_all.py [path/to/gp.exe] [--full]
GP path: argument, else env BSD_GP. Every GP subprocess is limited to 90 s. --full adds the 12 direct
(lambda,mu) runs on the conductor-19061 twist (about 10 s each, 3 at a time)."""
import os, subprocess, sys, json, concurrent.futures as cf
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
args = [a for a in sys.argv[1:] if not a.startswith('--')]
GP = args[0] if args else os.environ.get('BSD_GP')
if not GP: sys.exit('give the gp executable as argument or set BSD_GP')
def gp(script, pre=''):
    src = pre + open(script).read()
    r = subprocess.run([GP, '-q'], input=src, capture_output=True, text=True, timeout=90)
    return '\n'.join(l for l in (r.stdout + r.stderr).splitlines() if 'Warning' not in l)
CHECKS = [
 ('A_brackets.gp', ['admissible count (incl 19): 39', 'pairs 38  delta_b!=0 (=> kappa!=0 only via Codex reciprocity) 30  both(delta,u!=0) 26  only-b(u=0) 4  zero(delta=0) 8',
                    'only-b list [349, 769, 4889, 5939]', 'zero list [509, 2539, 2789, 4969, 5519, 7759, 7789, 9929]', 'zero with v_b=(0,0): [2789, 4969]',
                    '[349, -10, [4, 3], 0, 1, 2, [67, 236]]', '[1049, 0, [3, 2], 3, 1, 2, [169, 762]]']),
 ('B_fields.gp', ['q=11 c=593 s=5851 adm=[1, 1] vc~[1, 4] vs~[1, 5] det!=0:1 u_c!=0:1 u_s!=0:1', 'q=47 c=22277 s=61381 adm=[1, 1] vc~[1, 32] vs~[1, 46] det!=0:1 u_c!=0:1 u_s!=0:1',
                  'D=-19 q=13 c=6421 s=6473 adm=[1, 1] vc~[1, 0] vs~[1, 3] det!=0:1 u_c!=0:1 u_s!=0:1']),
 ('B_lambdamu.gp', ['q=5 a_q=-3 E:[2, 0] twist(D=-7):[3, 0]', 'q=47 a_q=-2 E:[2, 0] twist(D=-7):[1, 0]']),
 ('B_extra.gp', ['kronecker(-19,389) = 1', 'q=7 D=-11  E:[2, 0]  twist via D:[1, 0]', 'q=7 D=-19  E:[2, 0]  twist via D:[1, 0]', '857@13 D=-7: inert 1  13|858 1  13|a_857 1  u_857=2', '857@13 D=-19: inert 1  13|858 1  13|a_857 1  u_857=0']),
 ('C_mu.gp', ['rounded [1, 0, 0, -2, 0, 0, 1, 0, 0]']),
 ('C2_imprimitive.gp', ['N=154 a3=0', 'class sums=[0, -3, 3]']),
 ('E_heights.gp', ['Gram/log_5(6) mod 125: [68, 12; 12, 26]', '6*Gram mod 125: [33, 105; 105, 83]', 'D_I = det(U)^2 * b1*b2 mod 5 = Mod(1, 5)', 'c0/25 mod 5 = Mod(4, 5)', 'mod5 Mod(4, 5)  (Codex c_{r+2}=4)', 'mod 5: Mod(2, 5)   predicted c2 = eps*R_gamma*Tam/T^2 = Mod(2, 5)']),
 ('H_sw_range.gp', ['N=63183133 |disc|=63183133 <=1e12:1']),
]
ok = True; report = {}
with cf.ThreadPoolExecutor(8) as ex:
    futs = {ex.submit(gp, s): (s, exp) for s, exp in CHECKS}
    for f in cf.as_completed(futs):
        s, exp = futs[f]; out = f.result(); miss = [e for e in exp if e not in out]
        report[s] = 'PASS' if not miss else 'FAIL: missing ' + repr(miss); ok &= not miss
r = subprocess.run([sys.executable, '-B', 'D_algebra.py'], capture_output=True, text=True, timeout=90); d = json.loads(r.stdout)
alg = d['cauchy_binet'] == '300/300' and d['complementary_minor_constant_c'].split('/')[0] == d['complementary_minor_constant_c'].split('/')[1] \
      and d['vertical_coefficient'] == '60/60' and all(x['boxed_ok'] for x in d['cassels_tate_table']) and d['sel3_rows_det']['mod3'] == 2
report['D_algebra.py'] = 'PASS' if alg else 'FAIL'; ok &= alg
if '--full' in sys.argv:
    def direct(q): return gp('B_lambdamu_direct.gp', pre=f'Q={q};\n')
    with cf.ThreadPoolExecutor(3) as ex:   # each run grows a ~2 GB PARI stack; 12 at once exhausts memory
        res = dict(zip([5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47], ex.map(direct, [5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47])))
    good = all(('twist direct:[3, 0]' if q == 5 else 'twist direct:[1, 0]') in o for q, o in res.items())
    report['B_lambdamu_direct.gp x12'] = 'PASS' if good else 'FAIL'; ok &= good
for k in sorted(report): print(f'{report[k]:6s}  {k}')
print('ALL PASS' if ok else 'SOME CHECKS FAILED'); sys.exit(0 if ok else 1)
