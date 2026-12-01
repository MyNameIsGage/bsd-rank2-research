"""Check finite necessary conditions for the preregistered family of norm preimages."""
from pathlib import Path
import json
import os
import shutil
import subprocess

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'cyclic_fields'
GP=os.environ.get('BSD_GP') or shutil.which('gp.exe') or shutil.which('gp') or str(
    Path.home()/'Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe')
SOURCE=(HERE/'test.gp').read_text()


def call(name,args):
    expr=name+'('+','.join(map(str,args))+')'
    code=SOURCE+'\niferr(print('+expr+'),e,print(e);quit(1));quit(0)\n'
    proc=subprocess.run([GP,'-fq','-s','200M'],input=code,text=True,capture_output=True,timeout=75)
    if proc.returncode or proc.stderr.strip():
        raise RuntimeError((proc.stdout[-500:],proc.stderr[-900:]))
    return json.loads(proc.stdout)


def labels():
    out=[f'r+({e})+({k})' for e in ['0','a','-a','b','-b','a+b','a-b','a*b'] for k in range(-2,3)]
    out+=['r+a*s','r+b*s','r*s+a','r*t+b','r^2+a','r^2+b']
    for d in ['one-step','two-step','H-5R']:
        for u in ['T','sigmaT','T+sigmaT']:
            for q in ['x(D)','y(D)','x(D+U)','y(D+U)','x(D-U)','y(D-U)','dx','dy',
                      'dn*dx-dy*dd','dd*dx','ellnum(next one-step)']:
                out.append(f'{d};{u};{q}')
    return out


def load(name):
    return json.loads((DATA/(name+'.json')).read_text())


def gp_inputs():
    first,second=load('2834-first-chord'),load('2834-points')
    orbit,scalar=load('2834-first-orbit'),load('2834-norm')
    fc=first['quintic']
    f=second['second']['field']
    return call('splitPrimes',[fc,f]),[fc,first['jacobian_difference_xy'],orbit['field'],
              orbit['curve_function_coefficients']+[orbit['sqrt13']],second['quartic'],f,
              load('2834-cocycle')['cocycle_xy'],[scalar['denominator'],scalar['numerators']],
              [second['generator_denominator'],second['generator_numerators']]]


if __name__=='__main__':
    primes,inputs=gp_inputs(); names=labels()
    (HERE/'columns.json').write_text(json.dumps(names,indent=2)+'\n')
    for p in primes:
        prime,root,keys,discarded,rows,(rk,aug,dual,coefficients)=call('normRank',[p,*inputs])
        assert len(keys)+len(discarded)==240 and len(set(map(tuple,keys+discarded)))==240
        assert all(len(r)==len(names)+1 for r in rows)
        if aug>rk:
            assert [sum(r[j]*z for r,z in zip(rows,dual))%5 for j in range(len(names)+1)]==[0]*len(names)+[1]
        data=dict(prime=prime,root_order5=root,columns=len(names),rank=rk,augmented_rank=aug,
                  embedding_keys=keys,excluded_embeddings=discarded,rows_as_base5_digits=[''.join(map(str,r)) for r in rows],
                  left_kernel_target_one=dual,solution_if_any=coefficients)
        (HERE/f'{p}.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
        print(p,len(rows),len(discarded),rk,aug,flush=True)
