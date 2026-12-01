"""Reconstruct both quintic points and an explicit generator of the F20 Sylow subgroup."""
import json
from run import HERE, MODELS, gp


def point(row, h, model):
    poly, denominator, coords = gp(f'pointCertificate({model},{h})')
    return dict(row=row,h=h,field=poly,denominator=denominator,point_numerators=coords)


def build():
    shared=json.loads((HERE/'2834-shared.json').read_text())['pairs']
    (first,second),= [ab for ab in shared if [r['row'] for r in ab]==[11,5]]
    models=json.loads((MODELS/'fisher2834.json').read_text())['rows']
    points=[point(r['row'],r['h'],models[r['row']-1]) for r in (first,second)]
    assert [p['field'] for p in points]==[r['reduced'] for r in (first,second)]
    base,base_disc,splitting,den,image=gp(f"cyclicGenerator(Polrev({second['reduced']}))")
    data=dict(first=points[0],second=points[1],quartic=base,quartic_disc=base_disc,
              splitting_degree20=splitting,generator_denominator=den,generator_numerators=image)
    # Verify the exported automorphism by composition directly in the quartic/quintic tower.
    validate=(f"my(b=Mod(y,Polrev({base},y)),a=Mod(x,Polrev({second['reduced']})*b^0),"
              f"cc={image}/{den},s=sum(j=0,3,sum(i=0,4,cc[1+i+5*j]*a^i*b^j)),"
              "u=a);if(subst(a.mod,x,s)!=0,error(\"generator does not preserve polynomial\"));"
              "for(k=1,5,u=subst(lift(u),x,s);if((u==a)!=(k==5),error(\"generator order\")));"
              f"[core(nfdisc(Polrev({first['reduced']}))),core(nfdisc(Polrev({second['reduced']}))),"
              "polgalois(Polrev("+str(base)+"))[1]]")
    assert gp(validate)==[13,13,4]
    (HERE/'2834-points.json').write_text(json.dumps(data,indent=2)+'\n')


if __name__=='__main__':
    build()
