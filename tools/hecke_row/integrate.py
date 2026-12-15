"""Depth m+2 Taylor reduction with a separate unpaired raw-moment pass."""
from math import comb, factorial
from pari import require
from rows import direct


def valuation(n,p):
    require(n!=0, "valuation of zero requires a precision bound")
    v = 0
    while n%p==0:
        n //= p
        v += 1
    return v


def depth_shift(r,p):
    m = 0
    while r>=p:
        m += 1
        r //= p
    return m


def unit_inverse(ap,p,k):
    q = p**k
    ia = pow(ap,-1,q)
    for _ in range(k-1):
        ia = pow(ap-p*ia,-1,q)
    require((1-ap*ia+p*ia*ia)%q==0, "Hensel lift")
    return ia


def logarithm(x,p,n):
    """Recover y with x^(p-1) = (1+p)^((p-1)y) modulo p^(n+1)."""
    modulus = p**(n+1)
    u = pow(x,p-1,modulus)
    inv = pow(1+p,1-p,modulus)
    y,h = 0,1
    for _ in range(n):
        digit = -(u//(p*h))%p
        y += h*digit
        u = u*pow(inv,digit,modulus)%modulus
        inv = pow(inv,p,modulus)
        h *= p
    require(u==1, "logarithm lift")
    return y


def stirling(raw, c, q, ci, p):
    first,second = [1],[1]
    converted = []
    for j in range(len(raw)):
        if j:
            first = [a-(j-1)*b for a,b in zip([0]+first,first+[0])]
            second = [a+i*b for i,(a,b) in enumerate(zip([0]+second,second+[0]))]
        reverse = ci*sum(s*factorial(i)*c[i] for i,s in enumerate(second))
        require((reverse-raw[j])%q==0,f"inverse Stirling mismatch at {j}")
        numerator = sum(a*b for a,b in zip(first,raw))
        div = p**valuation(factorial(j),p)
        require(numerator%div==0,"nonintegral divided moment")
        converted.append(numerator//div*pow(ci*(factorial(j)//div),-1,q)%q)
    require(converted==c,"forward Stirling mismatch")
    return converted


def integrate(row,curve,p,k,r):
    m = depth_shift(r,p)
    h,d,n = p**m,m+2,m+k
    q = p**k
    ci = curve["components"]
    ia = unit_inverse(curve["trace"],p,k)
    U = 4 if p==3 else (1+p*pow(2,-1,p))%(p*p)
    parent, deep = p**d,p**n
    width = p**valuation(factorial(r),p)
    c,raw = [0]*(r+1),[0]*(r+1)

    def mass(a,depth):
        s = row(a,depth)[0]
        old = row(a%(p**(depth-1)),depth-1)[0]
        return pow(ia,depth,q)*(s-ia*old)%q

    # Compute paired binomials. Derivatives are scaled by h and h^2.
    for b in range(1,parent//2+1):
        if b%p==0:
            continue
        y = logarithm(b,p,n)
        base = mass(b,d)
        inv = pow(b,-1,q)
        if k==2:
            linear = p*inv*ia**(d+1)*row(b,d)[1]
            square = 0
        else:
            X = Y = D = total = 0
            for t in range(p):
                a = b+parent*t
                w = mass(a,d+1)
                total += w
                X += t*w
                Y += t*t*w
                D += row(a,d+1)[1]
            require((base-total)%q==0,"child additivity")
            linear = inv*(p*U*X+p*p*ia**(d+2)*D)
            square = p*p*inv**2*Y
        f,g,e = 1,0,0
        for j in range(r+1):
            v = f*base+h*g*linear+h*h*e*square
            den = factorial(j)
            factor = p**valuation(den,p)
            require(v%factor==0,"scaled jet")
            c[j] = (c[j]+2*(v//factor)*pow(ci*(den//factor),-1,q))%q
            f,g,e = (y-j)*f,(y-j)*g+f,(y-j)*e+g

    # Independently visit every depth-n disc, retaining extra digits of the
    # same linear functional on powers when factorials contain p.
    for a in range(1,deep):
        if not a%p:
            continue
        s,H = row(a,n)
        require(s==row(deep-a,n)[0],"evenness after transport")
        y = logarithm(a,p,n)
        w = mass(a,n)
        corr = p**(n-1)*(ia**(n+1)*H*pow(a,-1,p)%p)
        power,deriv = 1,0
        for j in range(r+1):
            raw[j] = (raw[j]+power*w+deriv*corr)%(q*width)
            power,deriv = power*y,deriv*y+power
    converted = stirling(raw,c,q,ci,p)
    moments = [v%q for v in raw]
    return dict(alpha=pow(ia,-1,q), parent_depth=d, frozen_depth=n+1,
                paired_parents=(p-1)*parent//(2*p), unpaired_discs=deep-deep//p,
                coefficients=c, c_r=c[-1], moments=moments,
                lifted_functional=raw, functional_modulus=q*width,
                from_stirling=converted, lower_moments_zero=not any(moments[:-1]),
                lower_coefficients_zero=not any(c[:-1]))


def control(gp,curve,p,k,r):
    ia = unit_inverse(curve["trace"],p,k)
    ans = [0]*(r+1)
    for y,w in direct(gp,curve,p,k,depth_shift(r,p),ia):
        for j in range(r+1):
            ans[j] = (ans[j]+w*comb(y,j))%(p**k)
    return ans
