"""Compute the cyclic norm scalar over a degree-240 field and check it at split primes."""
import json
import run

def read(name):
    return json.loads((run.HERE/name).read_text())

def write(name,obj):
    (run.HERE/name).write_text(json.dumps(obj,separators=(',',':'))+'\n')

run.SOURCE+='\n'+(run.HERE/'norm.gp').read_text()
first=read('2834-first-chord.json')
orbit=run.gp('orbitOne('+str(first['quintic'])+','+str(first['jacobian_difference_xy'])+')')
write('2834-first-orbit.json',dict(field=orbit[0],curve_function_coefficients=orbit[1][:5],sqrt13=orbit[1][5],
                                   basis='1,X,Y,X^2,XY; coefficient of XY is -1',
                                   generator='w = sum r[i]*r[i+1]^2 around the oriented five-cycle'))
pt=read('2834-points.json')
tc=read('2834-cocycle.json')['cocycle_xy']
args=[orbit[0],orbit[1],pt['quartic'],pt['second']['field'],tc]
scalar=run.gp('normScalar('+','.join(map(str,args))+')')
write('2834-norm.json',dict(degree=240,quartic_gluing='b^2-(sqrt13+1)b/2+50*sqrt13+217=0',
    element='c=N_tau(g)=1/F(T)',basis='w^k b^j a^i, index k+24*j+48*i, 0<=k<24, 0<=j<2, 0<=i<5',
    denominator=scalar[0],numerators=scalar[1]))
args=[first['quintic'],first['jacobian_difference_xy'],*args,scalar]
controls=run.gp('normControls('+','.join(map(str,args))+')')
write('2834-norm-controls.json',dict(columns=['p','row11 roots in cycle order','w','sqrt13','b','a','exported scalar',
    'each [variable point on E, F(point), two [evaluation point Z, translated reciprocal chord product]]'],controls=controls))
