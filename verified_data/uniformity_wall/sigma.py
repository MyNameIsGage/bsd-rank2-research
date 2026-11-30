"""Compute Katz's first digit and check the sigma-height determinant by division polynomials."""
import argparse
import csv
import ctypes
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'prime16231'))
from finite_layer import compile_native

POINTS = ((0,0), (1,0), (-2,-1))  # P, Q and P+Q in the given model


def coordinates(n, point, modulus):
    """Signed denominator and normalized numerators, reduced only at the end points of each recurrence."""
    x, y = point
    t2 = 2*y+1
    b2, b4, b6, b8 = 4,-4,1,-3
    psi3 = 3*x**4+b2*x**3+3*b4*x*x+3*b6*x+b8
    psi4 = t2*(2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x
               +(b2*b8-b4*b6)*x+b4*b8-b6*b6)
    initial = (0,1,t2,psi3,psi4)
    inv_t2 = pow(t2,-1,modulus)

    @lru_cache(maxsize=None)
    def psi(j):
        if j < len(initial):
            return initial[j] % modulus
        k = j//2
        if j % 2:
            return (psi(k+2)*psi(k)**3-psi(k-1)*psi(k+1)**3) % modulus
        return (psi(k)*inv_t2*(psi(k+2)*psi(k-1)**2-psi(k-2)*psi(k+1)**2)) % modulus

    d = psi(n)
    a = (x*d*d-psi(n+1)*psi(n-1)) % modulus
    delta = (psi(n+2)*psi(n-1)**2-psi(n-2)*psi(n+1)**2) % modulus
    b = ((delta*inv_t2-d**3)*pow(2,-1,modulus)) % modulus
    psi.cache_clear()
    return a,b,d


def heights(p, n, e2):
    """Three SW-normalized heights mod p^2 at p not dividing n."""
    q, modulus = p*p, p**3
    beta = ((8+e2)*pow(24,-1,p)) % p
    heights_out = []
    for point in POINTS:
        a,b,d = coordinates(n,point,modulus)
        if d % p or not a % p or not b % p:
            raise ValueError(f'coordinates at {p}, {point}')
        if (b*b+b*d**3-a**3-a*a*d*d+2*a*d**4) % modulus:
            raise ValueError('weighted Weierstrass equation')
        t = (-a*d*pow(b,-1,modulus)) % modulus
        unit = -b*pow(a,-1,modulus) % modulus
        v = pow(unit,p-1,modulus)-1
        raw_log = (v-v*v*pow(2,-1,modulus))*pow(p-1,-1,modulus) % modulus
        # log(d/sigma(t)) = log(-B/A) - beta*t^2 (mod p^3), up to sign of d.
        value = (raw_log-beta*t*t) % modulus
        if value % p:
            raise ValueError('nonprincipal logarithm')
        log_gamma_over_p = (1-p*pow(2,-1,q)) % q
        height = 2*(value//p)*pow(n*n*log_gamma_over_p,-1,q) % q
        fermat_quotient = (pow(a, p-1, q) - 1) // p
        if (n*n*height + fermat_quotient) % p:
            raise ValueError(f'first-digit numerator formula at {p}, {point}')
        heights_out.append(height)
    mixed = (heights_out[2]-heights_out[0]-heights_out[1])*pow(2,-1,q) % q
    return heights_out, (heights_out[0]*heights_out[1]-mixed*mixed) % q


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--output', type=Path, default=HERE/'sigma.csv')
    args=parser.parse_args()
    with (HERE/'census'/'regulators.csv').open(encoding='ascii',newline='') as src:
        rows=list(csv.DictReader(src))
    primes=[int(row['p']) for row in rows]
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as directory:
        path, command, compiler=compile_native(directory,str(HERE/'cartier.c'))
        library=ctypes.CDLL(str(path))
        library.cartier.argtypes=[ctypes.c_int,ctypes.POINTER(ctypes.c_int)]
        library.cartier.restype=None
        def get(p):
            out=(ctypes.c_int*2)()
            library.cartier(p,out)
            return list(out)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            ab=list(pool.map(get,primes))
    computed, matches, e2_zeros = [], 0, []
    for row,p,(a,b) in zip(rows,primes,ab,strict=True):
        ap=int(row['ap'])
        if p==389:
            computed.append([p,ap,'bad','','','','','','',''])
            continue
        if a != ap%p:
            raise ValueError(f'trace from Cartier coefficient at {p}')
        if a==0:
            computed.append([p,ap,'supersingular',a,b,'','','','',''])
            continue
        e2=(4+12*b*pow(a,-1,p))%p
        if e2==0:
            e2_zeros.append(p)
        n=1+p-ap
        if n%p==0:
            computed.append([p,ap,'anomalous',a,b,e2,'','','',''])
            continue
        hs,reg=heights(p,n,e2)
        v,unit=int(row['valuation']),int(row['leading_digit'])
        if v not in (0,1) or reg%p**(v+1)!=unit*p**v:
            raise ValueError(f'normalized regulator from division polynomials at {p}: {reg}')
        computed.append([p,ap,'ordinary',a,b,e2,*hs,reg])
        matches+=1
    with args.output.open('w',newline='',encoding='ascii') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['q','a_q','reduction','cartier_omega','cartier_xomega','E2_mod_q',
                         'h_gamma_P_mod_q2','h_gamma_Q_mod_q2','h_gamma_PplusQ_mod_q2','reg_gamma_mod_q2'])
        writer.writerows(computed)
    print(json.dumps(dict(primes=len(primes),regulator_checks=matches,E2_zero_mod_q=e2_zeros,
                          compiler=compiler,python=sys.version.split()[0])))


if __name__=='__main__':
    main()
