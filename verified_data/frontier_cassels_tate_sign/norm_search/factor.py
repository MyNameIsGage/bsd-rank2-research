"""Test the degree-five transfer equation and verify each irreducibility witness."""
import json
import run


def polynomial_product(a,b,p):
    v=[0]*(len(a)+len(b)-1)
    for i,c in enumerate(a):
        for j,d in enumerate(b):
            v[i+j]=(v[i+j]+c*d)%p
    return v


def modmul(a,b,f,p):
    g=polynomial_product(a,b,p)
    for i in range(len(g)-1,4,-1):
        for j in range(5):
            g[i-5+j]=(g[i-5+j]-g[i]*f[j])%p
    return (g+[0]*5)[:5]


def xpower(n,f,p):
    acc=[1,0,0,0,0]
    y=[0,1,0,0,0]
    while n:
        if n%2:
            acc=modmul(acc,y,f,p)
        y=modmul(y,y,f,p)
        n//=2
    return acc


parts=[(1,1,1,1,1),(1,1,1,2),(1,1,3),(1,2,2),(1,4),(2,3),(5,)]
primes,inputs=run.gp_inputs()
for p in primes:
    prime,keys,types,cert=run.call('normRank',[p,*inputs,1])
    orig=json.loads((run.HERE/f'{p}.json').read_text())
    assert p==prime and keys==orig['embedding_keys'] and len(keys)==240
    hist=[[sum(row[j]==i for row in types) for i in range(1,8)] for j in range(len(cert))]
    assert len(cert)==145
    for j,w in enumerate(cert):
        if not w:
            continue
        k,c,vals,f=w
        assert types[k][j]==7 and pow(orig['root_order5'],int(orig['rows_as_base5_digits'][k][-1]),p)==pow(c,(p-1)//5,p)
        coefficients=[1]
        for v in vals:
            coefficients=polynomial_product(coefficients,[-v,1],p)
        coefficients[0]=(coefficients[0]-c)%p
        assert coefficients==f
        x=[0,1,0,0,0]
        assert xpower(p**5,f,p)==x and xpower(p,f,p)!=x
    outcome=dict(prime=p,embedding_order_source=f'{p}.json',partitions=parts,
                 factor_type_counts_by_column=hist,factor_types_by_embedding=[''.join(map(str,row)) for row in types],
                 irreducibility_witnesses_by_column=cert,
                 witness_format=['zero-based embedding index','c','five conjugate U values','ascending monic quintic coefficients'])
    (run.HERE/f'factor-{p}.json').write_text(json.dumps(outcome,separators=(',',':'))+'\n')
    print(p,len(keys),sum(bool(w) for w in cert),min(r[-1] for r in hist),max(r[-1] for r in hist),flush=True)
