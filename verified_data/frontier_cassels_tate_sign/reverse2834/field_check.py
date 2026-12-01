"""Check the reduced field and support of the rational norm with bounded partial factoring."""
from pari_input import definitions
from run import GP,write
import json
import subprocess
source=definitions()+"""
check()={
  my(K=nfinit(base),nn=norm(target),x1=factor(abs(numerator(nn)),10^5),x2=factor(denominator(nn),10^5));
  if(#nfcertify(K),error("uncertified maximal order"));
  [Vec(nfdisc(base)),poldegree(minpoly(target)),sign(nn),vector(matsize(x1)[1],i,[x1[i,1],x1[i,2],isprime(x1[i,1])]),vector(matsize(x2)[1],i,[x2[i,1],x2[i,2],isprime(x2[i,1])])];
};
iferr(print(check()),e,print(e);quit(1));quit(0)
"""
out=subprocess.run([GP,"-fq","-s","220M"],input=source,text=True,capture_output=True,timeout=60)
if out.returncode or out.stderr.strip():
    raise RuntimeError((out.stdout[-300:],out.stderr[-400:]))
r=json.loads(out.stdout)
write("field-check",dict(discriminant=r[0][0],target_degree=r[1],norm_sign=r[2],norm_numerator_factors=r[3],norm_denominator_factors=r[4],factor_rows="factor, exponent, isprime"))
print("field discriminant",r[0][0],"scalar degree",r[1],"norm support sizes",len(r[3]),len(r[4]))
