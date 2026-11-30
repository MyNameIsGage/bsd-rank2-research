"""Check sigma digits against canonical heights and resolve anomalous denominators."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
import subprocess

from sigma import HERE, POINTS, coordinates


def anomalous_gram(p,e2):
    # m=p. Return m² times each normalized diagonal height mod p³.
    k = p**3
    modulus = p*k
    beta = (8+e2)*pow(24,-1,p*p) % (p*p)
    values = []
    for point in POINTS:
        a,b,d = coordinates(p,point,modulus)
        t = (-a*d*pow(b,-1,modulus))%modulus
        u = -b*pow(a,-1,modulus)%modulus
        v = pow(u,p-1,modulus)-1
        logarithm = (v-v*v*pow(2,-1,modulus)+v**3*pow(3,-1,modulus))*pow(p-1,-1,modulus)
        logarithm = (logarithm-beta*t*t-pow(2,-1,modulus)*t**3)%modulus
        if logarithm%p or t%p:
            raise ValueError('formal point or logarithm')
        l = 1-p*pow(2,-1,k)+p*p*pow(3,-1,k)
        values.append(2*(logarithm//p)*pow(l,-1,k)%k)
    mixed = (values[2]-values[0]-values[1])*pow(2,-1,k)%k
    return values,(values[0]*values[1]-mixed*mixed)%k


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp',default=os.environ.get('BSD_GP','gp'))
    parser.add_argument('--jobs',type=int,default=3)
    args=parser.parse_args()
    with (HERE/'sigma.csv').open(encoding='ascii',newline='') as src:
        all_rows=list(csv.DictReader(src))
    with (HERE/'census'/'regulators.csv').open(encoding='ascii',newline='') as src:
        checks={int(row['p']):row for row in csv.DictReader(src)}
    controls={5,7,11,23,97,2383,16231,18089,49999,100003,199999}
    chosen=[r for r in all_rows if r['reduction']=='anomalous' or
            (r['reduction']=='ordinary' and int(r['q']) in controls)]
    gp=r"""
f(p)={
  my(E=ellinit([0,1,1,-2,0]),B=[[0,0],[1,0]],n=1+p-ellap(E,p),a=(n%p==0));
  my(s=ellpadics2(E,p,3),e=4-12*s,H=ellpadicheightmatrix(E,p,7,B));
  my(D=(H[1]-s*H[2])/log(1+p+O(p^11)),t=if(a,p^2,1),k=if(a,3,2));
  my(U=t*[D[1,1],D[2,2],D[1,1]+D[2,2]+2*D[1,2]]);
  if(padicprec(e,p)<2 || vecmin(apply(z->padicprec(z,p),U))<k,error("insufficient precision"));
  print([lift(Mod(lift(e),p^2)),apply(z->lift(Mod(lift(z),p^k)),U)]);
};
"""
    def check(row):
        p=int(row['q'])
        code=gp+f'\niferr(f({p}),e,print(e);quit(1));\nquit(0)\n'
        run=subprocess.run([args.gp,'-fq','-s','128M','--default','parisizemax=1800000000'],
                           input=code,text=True,capture_output=True)
        if run.returncode or not run.stdout.strip().startswith('['):
            raise RuntimeError((p,run.stderr[-400:],run.stdout[-400:]))
        e2,canonical=json.loads(run.stdout)
        if e2%p!=int(row['E2_mod_q']):
            raise ValueError(f'Cartier vs unit-root splitting at {p}')
        record=dict(q=p,reduction=row['reduction'],E2_mod_q2_from_Frobenius=e2)
        if row['reduction']=='anomalous':
            hs,det=anomalous_gram(p,e2)
            unit,rem=divmod(det,p*p)
            if rem or unit!=int(checks[p]['leading_digit']) or int(checks[p]['valuation'])!=-2:
                raise ValueError(f'anomalous regulator digit at {p}')
            record.update(q2_scaled_heights_mod_q3=hs,regulator_valuation=-2,
                          q2_scaled_regulator_mod_q=unit)
        else:
            hs=[int(row[f'h_gamma_{name}_mod_q2']) for name in ('P','Q','PplusQ')]
            record.update(heights_mod_q2=hs)
        if hs!=canonical:
            raise ValueError(f'normalized heights at {p}: {hs} vs {canonical}')
        return record
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        out=list(pool.map(check,chosen))
    (HERE/'sigma_controls.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(f'{len(out)} Cartier and height controls, including every anomalous prime.')


if __name__=='__main__':
    main()
