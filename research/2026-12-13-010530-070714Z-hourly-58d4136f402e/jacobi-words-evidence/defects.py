"""Sample the complete factored defect record and its unmasked invariant sign word."""
from math import gcd
from word import jacobi


def activated_primes(gate):
    d=2
    while gate>1:
        if gate%d==0:
            yield d
            while gate%d==0:
                gate//=d
        d+=1


def layers(p,e,k):
    modulus=p**e
    mass=[(p-2)*(modulus//p)]
    for v in range(1,e):
        mass.append(2*(p-1)*p**(e-v-1+2*k*v))
    return mass+[2*modulus**(2*k)]


def components(n,k,rng):
    if k<1 or n<=1 or not n%2:
        raise ValueError("positive power and odd modulus required")
    gate=gcd(rng.randrange(n),n)
    bad=[]
    for p in activated_primes(gate):
        e,d=1,p
        while n%(d*p)==0:
            e+=1;d*=p
        weights=layers(p,e,k);off=sum(weights[:-1]);total=off+weights[-1]
        assert p*off<total
        if rng.randrange(total)>=p*off:
            continue
        ticket=rng.randrange(off)
        for v,m in enumerate(weights[:-1]):
            if ticket<m:
                break
            ticket-=m
        if v==0:
            x=2+rng.randrange(p-2)+p*rng.randrange(d//p)
        else:
            remaining=d//(p**v)
            unit=rng.randrange(1,p)+p*rng.randrange(remaining//p)
            x=(rng.randrange(2)+p**v*unit)%d
        bad.append((p,e,x))
    return bad,gate


def mark(c,b,y):
    return y*(y*y+b*y+c)


def draw_invariants(n,a,bs,k,rng):
    c=a*(a-1)
    if jacobi(c,n)!=-1 or any(gcd(1-2*a+b,n)!=1 for b in bs):
        raise ValueError("invalid reciprocal sign parameters")
    bad,gate=components(n,k,rng)
    remaining=n;cofactor=1
    for p,e,x in bad:
        d=p**e
        remaining//=d
        cofactor*=d//gcd(x*(x-1),d)
    signs=[]
    for b in bs:
        j=jacobi(1-2*a+b,remaining)
        for p,e,x in bad:
            j*=jacobi(mark(c,b,x-a),p**e)
        signs.append(j if j else 1-2*rng.randrange(2))
    return cofactor,tuple(signs),1-2*rng.randrange(2),gate
