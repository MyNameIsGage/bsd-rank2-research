import json, time, sys, subprocess
from functools import cache
from audit import root, run

def numerator(x,y,n,modulus):
    # Ward recurrence for the integral model [0,1,1,-2,0].
    b2,b4,b6,b8=4,-4,1,-3
    w2=2*y+1
    init=[0,1,w2,3*x**4+b2*x**3+3*b4*x*x+3*b6*x+b8,
          w2*(2*x**6+b2*x**5+5*b4*x**4+10*b6*x**3+10*b8*x*x+
              (b2*b8-b4*b6)*x+b4*b8-b6*b6)]
    @cache
    def w(j):
        if j<5: return init[j]%modulus
        k=j//2
        if j%2: return (w(k+2)*w(k)**3-w(k-1)*w(k+1)**3)%modulus
        return (w(k)*w2*(w(k+2)*w(k-1)**2-w(k-2)*w(k+1)**2))%modulus
    assert w(n)**2%modulus==0
    return (x*w(n)**2-w(n+1)*w(n-1))%modulus

def probe():
    start=time.monotonic()
    geometry=run((root/'geometry.gp').read_text(encoding='utf-8-sig'))
    assert len(geometry)==4 and geometry[-1].endswith('[5, 1]')
    for line in geometry:
        print(line)
    print('[VERIFIED NUMERICALLY] q a F(P,Q,S) Rmodq^2 c2modq chi(PQ) nonsquare_shears')
    test_rows=run((root/'digits.gp').read_text(encoding='utf-8-sig'))
    assert len(test_rows)==14
    for line in test_rows:
        q,a,d,R,c,lm=json.loads(line)
        m=q+1-a
        ns=[numerator(x,y,m,q*q) for x,y in [(0,0),(1,0),(-2,-1)]]
        F=[(pow(n,q-1,q*q)-1)//q for n in ns]
        if q==16231:
            archived=json.loads((root.parent/'uniformity_lemma/theta.json').read_text())['positive_regulators'][0]
            assert ns==[z['x_numerator_mod_q2'] for z in archived['formal']]
            assert R==1930*q
            receipt=json.loads((root.parent/'prime16231/certificate_16231.json').read_text())
            assert receipt['weighted_sum_mod_p2']==9534*q
            c='0(archive)'
        else:
            assert F==d and c and lm==[2,0],(line,F)
        x,y,z=F
        b=(z-x-y)*pow(2,-1,q)%q
        det=(x*y-b*b)%q
        assert R%q==det*pow(m,-4,q)%q
        ratio=ns[2]*pow(ns[0]*ns[1],-1,q*q)%(q*q)
        product=pow(ns[0],4*y,q*q)*pow(ratio,-(z-x-y),q*q)%(q*q)
        assert (pow(product,q-1,q*q)-1)//q==4*det%q
        def chi(a):
            s=pow(a,(q-1)//2,q)
            return -1 if s==q-1 else s
        count=sum(chi(x*(y+2*b*t+x*t*t))==-1 for t in range(q))
        assert count==((q-chi(-det))//2 if x and det else 0)
        print(q,a,F,R,c,chi(x*y),count)
    print('[VERIFIED NUMERICALLY] product identities: 13 analytic, 14 regulator')
    print('seconds',round(time.monotonic()-start,2))

if __name__=='__main__':
    if len(sys.argv)>1: probe()
    else: subprocess.run([sys.executable,'-B',__file__,'worker'],check=True,timeout=80)
