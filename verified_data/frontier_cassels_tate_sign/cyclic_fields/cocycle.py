"""Compute the marked row-5 difference and its orbit function on the 2834 Jacobian."""
import json
import run

data=json.loads((run.HERE/'2834-points.json').read_text())
rows=json.loads((run.MODELS/'fisher2834.json').read_text())['rows']
row=rows[4]
run.SOURCE+='\n'+(run.MODELS/'marking.gp').read_text()+'\n'+(run.HERE/'cocycle.gp').read_text()
p=data['second']
args=[row,p['point_numerators'],p['denominator'],p['field'],data['quartic'],
      data['generator_numerators'],data['generator_denominator']]
T,miller=run.gp('markedCocycle('+','.join(map(str,args))+')')
result=dict(row=5,target=[1,-1,1,-8109,-279017],cocycle_xy=T,
            jacobian_orbit_function_basis=['1','X','Y','X^2','X*Y'],jacobian_orbit_function=miller,
            checks=['5 conjugates distinct','5*T nonzero','all partial sums equal chart differences',
                    'trace zero','orbit function kernel rank four','normalized pole order five',
                    'coefficients fixed by sigma and lie in quartic base'])
(run.HERE/'2834-cocycle.json').write_text(json.dumps(result,indent=2)+'\n')

p=data['first']
args=[rows[10],p['point_numerators'],p['denominator'],p['field']]
A=run.gp('firstChord('+','.join(map(str,args))+')')
(run.HERE/'2834-first-chord.json').write_text(json.dumps(dict(row=11,quintic=p['field'],
    basis='u^i*v^j in index i+5*j, i=0..4, j=0..3, f(u)=0 and f(v)/(v-u)=0',
    jacobian_difference_xy=A,checks=['on target','reversing the roots gives -A','5*A nonzero']),indent=2)+'\n')
