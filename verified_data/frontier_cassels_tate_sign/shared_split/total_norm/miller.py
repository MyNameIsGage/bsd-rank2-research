import json
import run
from run import here,data,read,call
run.src+='read("miller.gp");\n'
theta=read(data.parent/"order4/scalar.json")["generator_in_48"]
star=read(data.parent/"order4/total.json")["total_norm"]
small=read(here/"degree24.json")["target"]
rev=read(data.parent/"reduced2834/tower.json")["mirror_first"]
d=read(data/"2834-first-orbit.json")["sqrt13"]
out=[]
for p in read(here/"primes.json")[:3]:
    v=call("millerChecks("+",".join(map(str,[p,theta,star,small,rev,d]))+")")
    out.append(v)
(here/"miller.json").write_text(json.dumps(out,separators=(",",":"))+"\n")
print([(v[0],v[1],v[2]) for v in out])
