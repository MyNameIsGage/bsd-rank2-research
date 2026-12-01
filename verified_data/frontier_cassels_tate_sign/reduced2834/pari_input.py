"""Emit exact definitions for the non-Galois PARI relative norm equation."""
import json
from math import gcd
from pathlib import Path


def definitions():
    data=json.loads((Path(__file__).resolve().parent/'absolute.json').read_text())
    degree=data['degree']
    # eta=theta/2. Coefficient divisibility proves eta is still integral.
    p=[]
    for i,c in enumerate(data['polynomial']):
        coefficient,remainder=divmod(c,2**(degree-i))
        assert remainder==0
        p.append(coefficient)
    q=[c*2**i for i,c in enumerate(data['numerator_polynomial'])]
    den=data['scalar_denominator']*2**(degree-1)
    common=gcd(den,*q)
    q=[c//common for c in q]
    return (f'base=Polrev({p},y);\nrelative=Polrev({data["relative_norm_polynomial"]},x);\n'
            f'target=Mod(Polrev({q},y),base)/(({den//common})*Mod(deriv(base,y),base));\n')


if __name__=='__main__':
    print(definitions(),end='')
