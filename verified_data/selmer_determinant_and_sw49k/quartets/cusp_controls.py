"""Independent exact single-cusp checks at the largest conductors and exceptional projective rows."""
import json
from math import prod
from pathlib import Path
import sys

from compute import HERE,CACHE,OLD,Engine,all_quartets,read

def test():
    dll=CACHE/("layer.dll" if sys.platform=="win32" else "layer.so")
    e=Engine(dll)
    generating={r[0]:r[2] for r in read(OLD/"quartets/weights.json")["rows"]}
    log={l:{pow(g,i,l):i%3 for i in range(l-1)} for l,g in generating.items()}
    cases=[]
    for s in all_quartets()[-5:]:
        n=prod(s)
        stop=n//2
        samples=set()
        for i in range(1,18):
            a=stop*i//17
            for u in range(a,max(0,a-100),-1):
                if all(u%l and log[l][u%l] for l in s):
                    samples.add(u)
                    break
        level=53295337
        samples.update(range(level,stop+1,level))
        for y in sorted(samples):
            actual=e.window(s,y,y+1)
            if any(y%l==0 for l in s):
                expected_bin=-1
            else:
                v=[log[l][pow(y,-1,l)] for l in s]
                expected_bin=sum((x-1)<<(3-i) for i,x in enumerate(v)) if all(v) else -1
            x,z=n,y
            steps,inf_edges=[],0
            while z:
                residue=z%level
                if not residue:
                    inf_edges+=1
                    value=0
                else:
                    t=x*pow(residue,-1,level)%level
                    value=int(e.edge[t])
                steps.append(value)
                x,z=z,x%z
            symbol=sum(steps)
            bins=[0]*16
            counts=[0]*16
            if expected_bin>=0:
                bins[expected_bin]=symbol
                counts[expected_bin]=1
            assert actual==(bins,counts),(s,y)
            cases.append(dict(n=n,path_argument=y,cell=expected_bin,symbol=symbol,euclidean_steps=len(steps),
                              denominators_zero_mod_level=inf_edges))
    assert any(r["cell"]>=0 and r["denominators_zero_mod_level"] for r in cases)
    assert any(r["n"]>2**31 for r in cases)
    doc=dict(method="Python integer Euclidean path, built-in modular inverse for each nonexceptional edge, separate numerator-log table. Compare each individual C bin and count.",
             prime_level=53295337,cases=cases)
    (HERE/"cusp_controls.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf8")
    print(len(cases),"cusp controls;",sum(r["cell"]>=0 and r["denominators_zero_mod_level"]>0 for r in cases),"contributing controls with exceptional projective rows")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this arithmetic verification.")
    test()
