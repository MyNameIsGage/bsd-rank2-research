from run import gp,load,write
g=load("first-orbit"); d=load("points")
pr=[2,7,13,19,109]
P=gp("modelK48",[g["field"],g["sqrt13"],d["quartic"]])
print("verified 48 field",flush=True)
v=gp("localK48",[P,pr])
write("local-base",dict(degree=48,polynomial=P,primes=pr,prime_decompositions=v,
                       basis_scope="maximal locally at the five primes passed to nfinit"))
for p,data in zip(pr,v):
    print(p, {str(x):data.count(x) for x in data})
