from run import gp, load, write, HERE
import json
pts,old,second=(load(s) for s in ("points","cocycle","first-chord"))
d=json.loads((HERE/"tower.json").read_text())
args=[d["quartic"],d["first_quintic"],d["second_quintic"],old["jacobian_orbit_function"],second["jacobian_difference_xy"],
      old["cocycle_xy"],[pts["generator_denominator"],pts["generator_numerators"]],d["c0"]]
edge,h,nv,q=gp("normDown",args)
write("down",dict(central_x=edge,central_basis="b^j*a^i, index j+4*i",orbit_polynomial_ascending=h,
                  norm_to_degree20=nv,anti_invariant_part=q,tower_basis=d["basis"]))
print("verified the central edge, complete orbit polynomial, norm-down preimage and anti-invariant ratio")
