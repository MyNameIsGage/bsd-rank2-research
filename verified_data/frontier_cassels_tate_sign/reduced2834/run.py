"""Construct and check a degree-120 norm target for the 2834 marked example."""
from pathlib import Path
import json
import os
import shutil
import subprocess

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'cyclic_fields'
GP=os.environ.get('BSD_GP') or shutil.which('gp.exe') or shutil.which('gp') or str(
    Path.home()/'Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe')
SRC=(DATA/'norm.gp').read_text()+'\n'+(HERE/'reduce.gp').read_text()


def gp(name,args,precision=None):
    setting=f'default(realprecision,{precision});' if precision else ''
    expr=name+'('+','.join(map(str,args))+')'
    code=SRC+'\n'+setting+'iferr(print('+expr+'),e,print(e);quit(1));quit(0)\n'
    cp=subprocess.run([GP,'-fq','-s','400M'],input=code,text=True,capture_output=True,timeout=75)
    if cp.returncode or cp.stderr.strip():
        raise RuntimeError((cp.stdout[-800:],cp.stderr[-1000:]))
    return json.loads(cp.stdout)


def read(n):
    return json.loads((DATA/(n+'.json')).read_text())


if __name__=='__main__':
    pts=read('2834-points')
    first=read('2834-first-orbit')
    scalar=read('2834-norm')
    fc,f,k4=pts['first']['field'],pts['second']['field'],pts['quartic']
    g,d=first['field'],first['sqrt13']
    auto=[pts['generator_denominator'],pts['generator_numerators']]
    cc=[scalar['denominator'],scalar['numerators']]
    mirror=gp('mirrorFirst',[fc])
    c0,theta=gp('fixedInit',[g,d,mirror,f,auto,cc])
    tower=dict(mirror_first=mirror,primitive_generator='w*a+reverse(w)*sigma(a)',theta=theta,c0=c0,
               basis='w^k*b^j*a^i; index k+24*j+48*i',delta='sigma(a)-a')
    (HERE/'tower.json').write_text(json.dumps(tower,separators=(',',':'))+'\n')
    print('exact involution, invariant scalar and reconstruction',flush=True)
    args=[fc,f,k4,auto,c0,theta]
    controls=[gp('finiteFixed',[*args,p]) for p in [10529,39439,47869,240631,331031]]
    print('finite orbits',controls,flush=True)
    assert any(v[1]==120 for v in controls)
    rec=gp('identifyFixed',args,precision=1300)
    checks=gp('verifyFixed',[g,d,f,c0,theta,rec]);assert checks==[120,119,1]
    result=dict(degree=120,polynomial=rec[0],numerator_polynomial=rec[1],scalar_denominator=c0[0],
                scalar_representation='Q(theta)/(D*Pprime(theta))',relative_norm_polynomial=fc,
                split_prime_orbits=controls,exact_checks=checks)
    (HERE/'absolute.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('exact absolute checks',checks)
