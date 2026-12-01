"""First cyclotomic coefficient of the rank-one curve on its trivial branch."""
from fractions import Fraction
import json
from math import gcd
import numpy as np
from triple import ANFILE, HERE, LIMIT, N, real_grid, recognize

def main():
    an = np.memmap(ANFILE,dtype="<i4",mode="r",shape=(LIMIT+1,))
    record = json.loads((HERE/"fourier.json").read_bytes())
    omega = tuple(map(Fraction,record["positive_connected_period"]))
    levels = {}
    for depth in range(1,5):
        n = 5**depth
        real,den,error,_,_ = real_grid(an,(n,))
        level = {}
        for a in range(1,(n+1)//2):
            if a%5==0:
                continue
            b = -pow(N*a,-1,n)%n
            paired,_ = recognize(Fraction(real[a]-real[b],den),error,omega)
            level[a] = paired
        levels[n] = level
    rows = []
    for h in range(1,4):
        M = 5**h
        depth = h+1
        n = 5*M
        alpha, = (k for k in range(2,M,5) if (k*k-2*k+5)%M==0)
        logs = {pow(6,4*j,n):j for j in range(M)}
        assert len(logs)==M
        digits = [0]*M
        for a,v in levels[n].items():
            j = logs[pow(a,4,n)]
            u = a%M
            parent = levels[M][min(u,M-u)]
            digits[j] += pow(alpha,-depth,M)*v-pow(alpha,-depth-1,M)*parent
        c1 = sum(j*x for j,x in enumerate(digits))%M
        rows.append(dict(modulus=M,denominator=n,unit_root=alpha,c1=c1,
                         full_measure_residues_by_log=[x%M for x in digits]))
    out = dict(generator=6,regulator_mod3125=1126,tamagawa_product=4,rows=rows,
               paired_symbols={str(n):list(level.values()) for n,level in levels.items()})
    (HERE/"ordinary.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print([[r["modulus"],r["c1"]] for r in rows])


if __name__=="__main__":
    main()
