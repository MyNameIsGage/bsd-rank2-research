"""Verify the two anti-isometries without computing a genus-two curve model."""
from pathlib import Path
import json
import os
import re
import shutil
import subprocess

HERE=Path(__file__).resolve().parent
GP=os.environ.get('BSD_GP') or shutil.which('gp.exe') or shutil.which('gp') or str(
    Path.home()/'Documents/Codex/2026-11-27/g/work/cyclotomic-tools/bin/gp.exe')
MODELS={2834:([1,-1,1,-8109,-279017],[1,0,0,-607,5721],[[-10,109],[-28,45]],[4931,5531,6971]),
        196794:([1,-1,0,-672055191,-6705708066275],[1,-1,0,234,256],[[2,26],[-1,5],[29,161]],[6451,10301,12491])}


def run_case(target,data):
    e,f,points,places=data
    src=(HERE.parent/'models196/marking.gp').read_text()+'\n'+(HERE/'check.gp').read_text()+'\n'
    txt=(HERE.parent/'pairing'/f'map-{target}.txt').read_text()
    for prefix,var in [('x_E(phi(T)) = ','xMap'),('Y_E(phi(T))/Y_F(T) = ','yMap')]:
        poly,=[v[len(prefix):] for v in txt.splitlines() if v.startswith(prefix)]
        assert re.fullmatch(r'[y0-9+\-/*^ ]+',poly)
        src+=var+'='+poly+';\n'
    inputs=','.join(map(str,[target,e,f,points]))
    def calc(exp):
        proc=subprocess.run([GP,'-fq','-s','100M'],input=src+'iferr(print('+exp+'),e,print(e);quit(1));quit(0)\n',
                            text=True,capture_output=True,timeout=70)
        if proc.returncode or proc.stderr.strip():
            raise RuntimeError((proc.stdout[-300:],proc.stderr[-800:]))
        return json.loads(proc.stdout)
    cubic,model,marked,special,e_degrees,f_degrees=calc('exact('+inputs+')')
    checks=[]
    for prime in places:
        for slot in range(1,4 if target==2834 else 2):
            row=calc(f'finite({inputs},{prime},{slot})')
            if not row:break
            checks.append(row)
    assert len(set(row[0] for row in checks))>=2
    assert all(any(row[-1][i] for row in checks) for i in range(len(points)))
    result=dict(target=target,F=f,E=e,base_polynomial=cubic or None,ordered_points=points,
                isogeny_degree=2 if target==2834 else 3,new_partner=model,transported_points=marked,
                specialization_traces=special,rational_isogeny_degrees=[e_degrees,f_degrees],
                coordinate_encoding='[denominator,numerators ascending in u]; empty polynomial is zero',
                finite_columns=['prime','cubic root or zero over Q','independent Weil values on Fprime and E',
                    'full additions checked','nonzero torsion-pair multiplier tests','signed Kummer tests','nonidentity counts per marked point'],finite=checks)
    (HERE/f'{target}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(target,special,[(r[0],r[1],r[-1]) for r in checks])


if __name__=='__main__':
    for target,data in MODELS.items():run_case(target,data)
