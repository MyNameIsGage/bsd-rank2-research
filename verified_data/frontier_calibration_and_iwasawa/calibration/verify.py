"""Replay the Manin congruence, ninety-one predictions and integral strict-lattice checks."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import re
from lattice import evaluate

HERE = Path(__file__).resolve().parent

def read(name):
    return json.loads((HERE/name).read_bytes())

def main():
    e,f = read('cochain.json'),read('visible_cochain.json')
    assert len(e['edges']) == len(f['edges']) == 3*14*110
    assert e['places'] == f['places'] and len(e['places']) == 14
    assert e['mass'] == 25 and f['mass'] == 0
    assert {u for u in range(5) if all((a-u*b)%5==0 for a,b in zip(e['edges'],f['edges']))}=={1}
    local = {r[0]:r for r in read('visibility.json')['rows']}
    totals = read('pairs.json')
    old = (HERE.parents[1]/'preprint_claude_audit/probe_B_sha.log').read_text()
    old_rows={(int(a),int(b)):int(v) for a,b,v in re.findall(r'pair (\d+) (\d+)\s+D=(-?\d+)',old)}
    assert len(old_rows)==15
    rows=totals['rows']
    assert [tuple(r['primes']) for r in rows]==list(combinations(e['places'],2))
    for row in rows:
        l,m=row['primes']
        (a,b),(c,d)=local[l][5],local[m][5]
        determinant=(a*d-b*c)%5
        in_f=local[l][4]*local[m][4]*determinant**2%5
        in_e=4*in_f%5
        assert row['det']==determinant and (row['D_F'],row['D_E'])==(in_f,in_e)
        assert row['E_integer']%5==row['E_digit']==in_e
        assert row['F_integer']%5==row['F_digit']==4*in_f%5
        assert row['sign_terms']==8*(l-1)*(m-1)//25 and row['seconds']<80
        if (l,m) in old_rows:
            assert old_rows[l,m]==row['E_integer']
    assert sum(r['E_digit']!=0 for r in rows)==65
    assert (rows[0]['E_integer'],rows[0]['D_E'])==(-2048,2)
    assert len(read('lattice.json'))==12
    for i,r in enumerate(read('lattice.json')):
        assert evaluate(r['q'],read('lattice-local.json')[f'pair{i}'])==r
    for name in ('odd-controls.json','odd-43.json'):
        for l,q,trace,b,x,ci,s,tam,tors,ratio in read(name)['controls']:
            assert ratio*b*x*x*ci%q==s%q and ratio==q-1 and (tam,tors)==(1,1)
    for n,disc,ranks,tam,tors,ci,c,u in read('zero-controls.json')['curves']:
        assert ranks==[0,0] and Fraction(*u)==Fraction(tam,tors**2)==Fraction(*c)/ci
    for curve,q in [('389a1',5),('1141a1',5),('53295337.a1',3),('196794cd1',5)]:
        for l,n,g,H,T,t,b in read('weights-'+curve+'.json')['weights']:
            assert 0<b<q and pow(g,((l-1)//q)*b,l)==t and n%q==0
    print('4,620 Manin edges, 91 transported determinants, all 15 archived integers, 12 strict lattices and all period/sign controls passed.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions to verify the receipts.')
    main()
