from run import HERE, gp, write
import json
d=json.loads((HERE/"absolute.json").read_text())
P, h, c = gp("small40", [d["polynomial"],d["scalar_denominator"],d["numerator_polynomial"]])
write("small",dict(degree=40,polynomial=P,old_theta_in_new=h,scalar_denominator=c[0],numerator_polynomial=c[1],
                   scalar_representation="Q(eta)/(D*Pprime(eta))",relative_norm_polynomial=d["relative_norm_polynomial"]))
print("Reduced polynomial size",max(len(str(abs(t))) for t in P))
