from run import gp, HERE,write
import json
t=json.loads((HERE/"tower.json").read_text())
r=gp("heights",[t["quartic"],t["second_quintic"],t["theta"],t["c0"]])
assert r[0]==r[1]
write("heights",dict(targets=["d","1/s(d)","d/s(d)","d*delta^10","d/delta^10"],values=[dict(degree=x,height_times_1e8=y) for x,y in r],precision_decimal_digits=200))
print(r)
