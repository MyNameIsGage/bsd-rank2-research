"""Compare one primitive twisted L-value against the Fourier series directly."""
from decimal import Decimal
import json
from pathlib import Path
import numpy as np
from numba import njit

from triple import ANFILE, HERE, LIMIT, N, PI, ROOTS


@njit
def twisted_sums(an, log, short, bases):
    out = np.zeros(5)
    for k in range(1,len(an)):
        j = log[k%len(log)]
        if j>=0:
            out[j] += (an[k]/k)*short[k%len(short)]*bases[k//len(short)]
    return out


def main():
    triple = json.loads((HERE/"fourier.json").read_bytes())["rows"][-1]
    primes = triple["primes"]
    n = triple["conductor"]
    h = 2*PI/(Decimal(n)*Decimal(N).sqrt())
    zeta = np.exp(2j*np.pi/5)
    index = np.arange(n)
    logs = np.zeros(n,dtype=np.int32)
    unit = np.ones(n,dtype=bool)
    for p in primes:
        tab = np.zeros(p,dtype=np.int32)
        for k in range(p-1):
            tab[pow(ROOTS[p],k,p)]=k%5
        logs+=tab[index%p]
        unit &= index%p!=0
    logs%=5
    logs[~unit] = -1
    roots = zeta**np.arange(5)
    gauss = np.sum(roots[logs[unit]]*np.exp(2j*np.pi*index[unit]/n))
    assert abs(abs(gauss)**2/n-1)<1e-11
    B = 8192
    short = np.array([float((-h*i).exp()) for i in range(B)])
    bases = np.array([float((-h*i*B).exp()) for i in range(LIMIT//B+1)])
    an = np.memmap(ANFILE,dtype="<i4",mode="r",shape=(LIMIT+1,))
    terms = twisted_sums(an,logs,short,bases)
    schi = terms@roots
    # Character is even. The Fricke sign of this curve is -1.
    chiN = roots[logs[N%n]]
    full_period = 2*float(json.loads((HERE/"fourier.json").read_bytes())["positive_connected_period"][0])
    direct = (gauss.conjugate()*schi - chiN*gauss*schi.conjugate())/full_period
    polynomial = np.zeros(5,dtype=np.int64)
    bins=np.asarray(triple["grid"],dtype=np.int64)
    for j in np.ndindex(bins.shape):
        polynomial[-sum(j)%5]+=bins[j]
    polynomial-=polynomial[-1]
    exact_value = polynomial@roots
    difference = abs(direct-exact_value)
    assert difference < 1e-6
    receipt = dict(primes=primes,local_character_exponents=[1,1,1],
                   gauss_normalized_full_period_power_basis=polynomial[:-1].tolist(),
                   embedding="zeta5=exp(2*pi*i/5); tau(bar chi)*L(E,chi,1)/Omega_full",
                   series_value=[float(direct.real),float(direct.imag)],
                   bin_value=[float(exact_value.real),float(exact_value.imag)],
                   absolute_difference=float(difference),terms=LIMIT)
    (HERE/"twisted.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")
    print(receipt)


if __name__ == "__main__":
    main()
