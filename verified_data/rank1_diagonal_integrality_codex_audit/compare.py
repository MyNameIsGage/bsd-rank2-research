"""Compare only after computation. Reads Git blobs as data, never runs target code."""
from math import comb
from itertools import combinations
import hashlib
import json
import subprocess
from produce import HERE
from theta import TABLE, compare, polynomial, shifted, unitroot

REV="7dd8cfd5f6e3f4c725dc030a51c465b4a068bd74"
PREFIX="verified_data/rank1_diagonal_integrality/"


def git(*args):
    return subprocess.check_output(["git",*args],cwd=HERE.parents[1],timeout=10)


def read(rel):
    return git("show",f"{REV}:{PREFIX}{rel}")


def phase(s,t,p,m):
    # 6 times t in the standard basis. j*t=(v+w delta)*t mod p*m.
    a,b,c,d=t
    a,b,c,d=6*a-3*b-3*d,3*b+2*c-d,-3*d,2*c-d
    y=[-389*c,389*d,a,-b]
    t=[a,b,c,d]
    M=p*m
    u=[x*pow(9,-1,M)%M for x in (-174*b-1167*d,58*a-389*c,3*b-174*d,a+58*c)]
    for i,j in combinations(range(4),2):
        det=t[i]*u[j]-t[j]*u[i]
        if det%p:
            v=(y[i]*u[j]-y[j]*u[i])*pow(det,-1,M)%M
            w=(t[i]*y[j]-t[j]*y[i])*pow(det,-1,M)%M
            assert all((v*x+w*z-r)%M==0 for x,z,r in zip(t,u,y))
            ratio=(v+s*w)*pow(v-s*w,-1,M)%M
            k=next(l for l in range(m) if pow(ratio*pow(1+p,l,M),p-1,M)==1)
            return [v,w,ratio,k]
    raise ValueError("line not transverse")


def mulx(f,b,m):
    return [sum(comb(b,j)*f[k-j] for j in range(k+1))%m for k in range(len(f))]


def run():
    source=git("ls-tree","-r","--name-only",REV,"--",PREFIX,"synthesis/rank1_diagonal_integrality.md").decode().splitlines()
    assert len(source)==21
    hashes={}
    for rel in source:
        b=git("show",f"{REV}:{rel}")
        hashes[rel]=hashlib.sha256(b).hexdigest()
    (HERE/"snapshot.json").write_text(json.dumps(hashes,indent=1)+"\n")
    vertices=json.loads((HERE/"vertices.json").read_text())
    raw=json.loads((HERE/"theta.json").read_text())
    out={}
    for key,peer in sorted(json.loads(read("theta_389_D139_results.json")).items()):
        p,n=peer["q"],peer["n_layer"]
        M=p**n
        name=f"139-{p}"
        item=raw[name]["levels"][str(n)]
        z=item["measure"]
        pp,depth,s,rho,t=vertices[name]["root"][0]
        witness=phase(s,t,p,M)
        assert witness[-1]==item["k"]
        want=peer["plus_s0_mod_qn"]
        assert unitroot(p,raw[name]["trace"],p*M)==peer["alpha_mod_qn1"]
        # No scale adjustment. Obtain the origin from the cubic term only.
        fits=compare(z,want,p,M)
        assert len(fits)==2 and all(x==1 for x,b,e in fits)
        b=fits[0][1]
        k=(item["k"]-2*b)%M
        assert k=={(5,2):14,(5,3):114,(7,2):18,(11,2):84,(13,2):86}[p,n]
        assert polynomial(shifted(z,b),p,M)==want
        assert polynomial(shifted(shifted(z,b),0,-1),p,M)==mulx(want,k,M)
        assert peer["minus_s0_mod_qn"]!=want
        out[key]=dict(prediction=witness,shift=b,poly=want,k=k)
    assert out["q5_n3"]["shift"]%25==out["q5_n2"]["shift"]
    C=raw["2-11"]
    patched=json.loads(read("verify_ch_app6_matrices.json"))
    assert (C["c"],C["log_c"])==(patched["c_shift_mod_1331"],patched["origin_shift_delta_mod_121"])
    level=C["levels"]["2"]
    fits=compare(level["measure"],TABLE,11,121)
    assert fits==[[25,25,1],[25,15,-1]]
    assert 25==(-pow(C["alpha"],-1,121))%121
    assert [25*t%121 for t in mulx(level["theta"],25,121)]==TABLE
    out["calibration"]=dict(table=TABLE,fits=fits)
    for key,row in patched["cases"].items():
        control=level["controls"][("0" if key.startswith("tilde") else "84")+"_"+str(int(key.endswith("printed")))]
        assert row["distribution_compat_n1_to_n2_mismatches"]==len(control["bad"])
        assert mulx(control["poly"],(25-78)%121,121)==row["theta_n2_mod_121"]
        out[key]=dict(origin=68,mismatches=len(control["bad"]),fits=control["fits"])
    for name in ("2-11","2-17"):
        d=raw[name]
        p=int(name.split("-")[1])
        A=d["alpha"]
        f=d["levels"]["2"]["controls"]
        factor=(-1+p*(1-pow(A,-2,p*p)))*pow(A,-1,p*p)%(p*p)
        assert [t*factor%(p*p) for t in f["0_0"]["poly"]]==f["0_1"]["poly"]
        out[name+"_reverse_multiplier"]=factor
    print(json.dumps(out))
    (HERE/"comparison.json").write_text(json.dumps(out,indent=1)+"\n")


if __name__=="__main__":
    run()
