"""Use maximal orders in both quintics and the cyclic quartic to certify local input."""
from run import gp, load, write
d=load("points")
def run():
    polys=[d["first"]["field"],d["second"]["field"],d["quartic"]]
    data=gp("localFacts",[polys,[2,5,7,13,19,109]])
    write("local-fields",dict(polynomials=polys,field_discriminants=[t[0] for t in data],primes=[2,5,7,13,19,109],
                               prime_decompositions=[[row for row in t[1]] for t in data],
                               columns="per field and prime, sorted pairs [ramification degree e, residue degree f]"))
    for t in data:print(t)
if __name__=="__main__":run()
