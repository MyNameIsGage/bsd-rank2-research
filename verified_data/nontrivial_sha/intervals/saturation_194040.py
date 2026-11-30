"""Exhaustive finite-group witnesses for 2- and 3-saturation of 194040.cu1."""

import json
from fractions import Fraction as F

A = -456382227
B = -3752677112114
P = (F(255990), F(129052966))
Q = (F(618065, 16), F(385385049, 64))
T = (F(-12334), F(0))


def affine(point, prime):
    if point is None:
        return None
    return tuple(x.numerator*pow(x.denominator,-1,prime)%prime for x in point)


def add(p, q, prime):
    if p is None or q is None:
        return q if p is None else p
    x,y=p
    z,w=q
    if x==z and (y+w)%prime==0:
        return None
    slope=((3*x*x+A)*pow(2*y,-1,prime) if p==q else (w-y)*pow(z-x,-1,prime))%prime
    xx=(slope*slope-x-z)%prime
    return xx,(slope*(x-xx)-y)%prime


def times(k,p,ell):
    result=None
    for _ in range(k):
        result=add(result,p,ell)
    return result


def witnesses(p):
    outstanding=[(i,j,t) for i in range(p) for j in range(p) if i or j
                 for t in range(2 if p==2 else 1)]
    answers=[]
    for ell in (13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97):
        assert 194040%ell and all(ell%d for d in range(2,int(ell**0.5)+1))
        group=[None]+[(x,y) for x in range(ell) for y in range(ell)
                      if (y*y-x**3-A*x-B)%ell==0]
        images={times(p,pt,ell) for pt in group}
        points=[affine(pt,ell) for pt in (P,Q,T)]
        assert all(v in group for v in points)
        for (i,j,t) in outstanding.copy():
            r=None
            for n,pt in zip((i,j,t),points):
                r=add(r,times(n,pt,ell),ell)
            if r not in images:
                answers.append({"i":i,"j":j,"torsion":t,"ell":ell,
                                "group_size":len(group),"image_size":len(images),"R":r})
                outstanding.remove((i,j,t))
        if not outstanding:
            break
    assert not outstanding
    return answers


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    print(json.dumps({str(p):witnesses(p) for p in (2,3)},indent=2))
