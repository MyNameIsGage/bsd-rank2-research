"""Filter short products of the explicit norm phase factors at split embeddings."""
from itertools import combinations_with_replacement
from run import gp, load, write, HERE
import json
p0,old,second=(load(s) for s in ("points","cocycle","first-chord"))
t=json.loads((HERE/"tower.json").read_text())
args=[t["quartic"],t["first_quintic"],t["second_quintic"],old["jacobian_orbit_function"],second["jacobian_difference_xy"],old["cocycle_xy"],
      [p0["generator_denominator"],p0["generator_numerators"]]]
records=[]; places=[]
for p in [10529,39439]:
    r=gp("phase",[*args,p])
    records.extend(r);places.extend([p]*len(r))
goal=tuple(r[0] for r in records)
columns=list(zip(*(r[1] for r in records)))
good=[i for i,v in enumerate(columns) if all(v)]
def inverse(v):
    return tuple(pow(x,-1,p) for p,x in zip(places,v))
def multiply(x,y):
    return tuple(a*b%p for p,a,b in zip(places,x,y))
atoms={}
for i in good:
    v=columns[i]
    atoms.setdefault(v,i+1)
    atoms.setdefault(inverse(v),-i-1)
identity=(1,)*len(places)
atoms[identity]=0
pairs={}
for (u,i),(v,j) in combinations_with_replacement(atoms.items(),2):
    pairs.setdefault(multiply(u,v),(i,j))
candidates=set()
for v,ij in pairs.items():
    kl=pairs.get(multiply(goal,inverse(v)))
    if kl is not None:
        candidates.add(tuple(sorted(ij+kl)))
write("phase-check",dict(split_primes=sorted(set(places)),total_embeddings=len(places),phase_values=goal,total_factors=len(columns),fully_evaluable_factors=len(good),
                         skipped=[i+1 for i in range(len(columns)) if i not in good],distinct_signatures_including_inverses_and_identity=len(atoms),
                         pair_signatures=len(pairs),maximum_word_length=4,surviving_words=sorted(candidates)))
print("phase filter:",len(columns),"factors,",len(good),"evaluable,",len(atoms),"unique powers ±1 and identity,",len(candidates),"surviving words")
