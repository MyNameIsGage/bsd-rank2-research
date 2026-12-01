from run import gp, load,write
d=load("points")
r=gp("tameSlope",[d["first"]["field"],d["generator_numerators"],d["generator_denominator"]])
write("local-slopes",dict(vandermonde_mod4_descending=r[0],one_plus_d_over_two_mod2_ascending=r[1],
                          rows_b_exponent_then_sigma_exponent=r[2],tau_exponent=1,
                          inertia="t -> zeta*t; r[i]/t² = zeta^(2i) mod t"))
print(r)
