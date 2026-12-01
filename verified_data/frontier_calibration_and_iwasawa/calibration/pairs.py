"""Exact mixed derivatives on the two 2834 curves from their full Manin cochains."""
from itertools import combinations
import json
from pathlib import Path
from time import monotonic
import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent

def load(name):
    return json.loads((HERE / name).read_bytes())

@njit(cache=True)
def path_sum(a, n, tables, symbols):
    # Infinity -> 0 followed by consecutive simple convergents of a/n.
    # Successive determinant signs alternate. Negating the first column
    # for the negative steps preserves both cusps and gives an SL_2 lift.
    num, den = n, a
    earlier, current, sign = 0, 1, -1
    left, right = symbols[0,0], symbols[0,1]
    while den:
        quotient = num // den
        num, den = den, num % den
        following = quotient*current + earlier
        c, d = current*sign, following
        code = (tables[0,c%2,d%2]*14 + tables[1,c%13,d%13])*110 + tables[2,c%109,d%109]
        left += symbols[code,0]
        right += symbols[code,1]
        earlier, current, sign = current, following, -sign
    return left, right

@njit(cache=True)
def mix(l, m, log_l, log_m, tables, symbols):
    v_e, v_f, terms = 0, 0, 0
    for a in range(1,(l*m+1)//2):
        weight = log_l[a%l] * log_m[a%m]
        if weight:
            terms += 1
            e,f = path_sum(a,l*m,tables,symbols)
            v_e += weight*e
            v_f += weight*f
    return v_e, v_f, terms

def log_table(l,g):
    tab = np.zeros(l,dtype=np.int64)
    v = 1
    for i in range(l-1):
        tab[v] = i%5
        v = v*g%l
    return tab

def main():
    e,f = load('cochain.json'),load('visible_cochain.json')
    sources = (e['edges'],f['edges'])
    symbols = np.ascontiguousarray(np.array(sources,dtype=np.int64).T)
    tables = np.zeros((3,109,109),dtype=np.int64)
    for i,p in enumerate([2,13,109]):
        for c in range(p):
            for d in range(p):
                tables[i,c,d] = c*pow(d,-1,p)%p if d else p
    for k in range(len(e['controls'])):
        a,n,x=e['controls'][k]
        b,m,y=f['controls'][k]
        assert (a,n)==(b,m) and path_sum(a,n,tables,symbols)==(x,y)
    local = {r[0]:r for r in load('visibility.json')['rows']}
    logs = {l:log_table(l,r[2]) for l,r in local.items()}
    curves = load('visibility.json')['invariants']
    assert curves[4]==24 and curves[5]==1
    rows=[]
    for l,m in combinations(e['places'],2):
        start=monotonic()
        e_sum,f_sum,terms=mix(l,m,logs[l],logs[m],tables,symbols)
        assert terms == 8*(l-1)*(m-1)//25
        (a,b),(c,d) = local[l][5],local[m][5]
        det=(a*d-b*c)%5
        on_f=local[l][4]*local[m][4]*det**2%5
        on_e=4*on_f%5
        rows.append(dict(primes=[l,m],det=det,D_F=on_f,D_E=on_e,E_integer=e_sum,
                         F_integer=f_sum,E_digit=e_sum%5,F_digit=f_sum%5,
                         sign_terms=terms,seconds=round(monotonic()-start,4)))
    for u in range(5):
        assert ((symbols[:,0]-u*symbols[:,1])%5==0).all() == (u==1)
    record=dict(cochain_classes=len(symbols),cochain_multiplier=1,
                visible_weil_multiplier_square=4,unit_rows=sum(r['D_E']!=0 for r in rows),rows=rows)
    (HERE/'pairs.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    print('Pairs:',len(rows),'units:',record['unit_rows'],'E ratios:',
          {r['E_digit']*pow(r['D_E'],-1,5)%5 for r in rows if r['D_E']},
          'max seconds:',max(r['seconds'] for r in rows))

if __name__=='__main__':
    main()
