"""Verify recorded finite localizations in an independent PARI number-field calculation."""
import json
from pathlib import Path
import subprocess
import sys


here = Path(__file__).resolve().parent
gp = sys.argv[1]
data = json.loads((here / "localizations.json").read_text())
alpha_lines = (here / "explicit_elements.gp").read_text("ascii").splitlines()


def gpvec(values):
    return "[" + ",".join(str(v) for v in values) + "]"


commands = [
    'default(parisizemax,"750M");',
    'f=y^8-4*y^7+7*y^6-7*y^5+1693*y^4-3379*y^3+6040*y^2-4351*y-236639;',
    'K=nfinit(f); U=Mod(y,f); coeff=[1,-1,0,94,9];',
    # Compute short-model tangent directly, independent of the generated PVAL,QVAL.
    'w=2*U-1; X=w^2/3; Y=(3*X^2+1501)/(2*w);',
    *[line for line in alpha_lines if line.startswith(("A1=", "A2="))],
    'vals=[24-Y-w*(-1-X),280-Y-w*(31-X),A1,A2];',
    'sp=List();forprime(p=2,23311,if(p==3,next);g=ellgroup(ellinit(coeff,p));if(#g==2 && g[2]%3==0,listput(sp,p)));',
    'if(Vec(sp)!=' + gpvec([row["prime"] for row in data["first_50"]]) +
    ',error("independent complete split-prime enumeration"));',
    'print("full split enumeration verified using PARI ellgroup: ",#sp);',
    'checked=0;',
    'checkrow(p,u,rootunity,expected)={my(prs=idealprimedec(K,p),pr,g=2);'
    'for(i=1,#prs,if(prs[i].f==1 && lift(nfmodpr(K,U,prs[i]))==u,pr=prs[i];break));'
    'if(type(pr)!="t_VEC",error("could not identify embedding"));'
    'while(lift(Mod(g,p)^((p-1)/3))!=rootunity,g++);'
    'for(i=1,4,if(!nfislocalpower(K,pr,vals[i]/g^expected[i],3),'
    'error("PARI local class differs ",[p,u,i,expected[i]])));checked++;};',
]
for row in data["auxiliary"] + data["first_50"]:
    for u, expected in zip(row["basis_roots"], row["selmer_rows"]):
        commands.append(f'checkrow({row["prime"]},{u},{row["mu3_generator"]},{gpvec(expected)});')
commands += ['print("PARI checked ",checked," rows and ",4*checked," local cube classes");', 'quit']
result = subprocess.run([gp, "-fq"], input="\n".join(commands)+"\n", text=True,
                        capture_output=True, check=True)
output = result.stdout + result.stderr
(here / "verify_local.log").write_text(output, "utf-8")
if ('PARI checked 102 rows and 408 local cube classes' not in output
        or 'error(' in output or 'at top-level' in output):
    raise RuntimeError(output[-5000:])
print(result.stdout)
