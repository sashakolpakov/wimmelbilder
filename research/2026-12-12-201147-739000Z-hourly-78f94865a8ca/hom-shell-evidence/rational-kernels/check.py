from fractions import Fraction
from math import gcd, isqrt
import json

def primes(lo, hi, classes):
    return [z for z in range(lo, hi + 1) if z % 20 in classes
            and all(z % d for d in range(2, isqrt(z) + 1))]

def local_kernels(r):
    kernels = set()
    for t in range(r):
        if (5*t*t + 2*t + 1) % r == 0:
            kernels.add((0,t))
        if (t*t - 4*t - 1) % r == 0:
            kernels.update((s,t) for s in range(r) if (s*s-6*t+2) % r == 0)
    return sorted(kernels)

def check_poly(n,s,t):
    def add(u,v):
        return tuple((a+b)%n for a,b in zip(u,v))
    def scale(k,u):
        return tuple(k*a%n for a in u)
    def mul(u,v):
        a,b=u
        c,d=v
        return ((a*c-t*b*d)%n,(a*d+b*c+s*b*d)%n)
    def power(v,e):
        u=(1,0)
        for _ in range(e):
            u=mul(u,v)
        return u
    def evaluate(terms):
        u=(0,0)
        for d,k in terms:
            u=add(u,scale(k,power((0,1),d)))
        return u
    f=evaluate([(3,1),(1,-1)])
    g=evaluate([(6,1),(4,-5),(2,-5),(0,1)])
    h=evaluate([(4,3),(2,-6),(0,-1)])
    assert add(scale(32,mul(power(f,2),g)),scale(-1,power(h,3)))==(0,0)
    assert add(scale(4,mul(f,(s,-1))),scale(-1,power(evaluate([(2,1),(0,1)]),2)))==(0,0)
    assert gcd(s*s-4*t,n)==1

def crt(a,p,b,q):
    return a+p*((b-a)*pow(p,-1,q)%q)

def run_five():
    ps=primes(53,350,(13,17))
    qs=primes(79,401,(11,19))
    kernels={r:local_kernels(r) for r in ps+qs}
    for r, pairs in kernels.items():
        assert len(pairs)==2
        for s,t in pairs:
            check_poly(r,s,t)
            assert (s==0)==(r in ps)
    found=0
    sample=None
    for p in ps:
        for q in qs:
            for sp,tp in kernels[p]:
                for sq,tq in kernels[q]:
                    n=p*q
                    s=crt(sp,p,sq,q)
                    t=crt(tp,p,tq,q)
                    check_poly(n,s,t)
                    assert gcd(2*s,n)==p
                    found+=1
                    if sample is None:
                        sample={'n':n,'s':s,'t':t,'gcd':gcd(2*s,n)}
    return {'ordinary primes':len(ps),'inert primes':len(qs),'products':len(ps)*len(qs),
            'local kernels':sum(map(len,kernels.values())),'conditional recoveries':found,
            'first':sample}

def loops(q,l,t):
    m=l**t
    bound=isqrt(4*m//q)
    total=primitive=noncm=0
    for c in range(-bound,bound+1):
        for d in range(-bound,bound+1):
            target=4*m-q*(c*c+d*d)
            if target<0:
                continue
            for a in range(-isqrt(target),isqrt(target)+1):
                if (a-c)%2:
                    continue
                b0=isqrt(target-a*a)
                if a*a+b0*b0!=target:
                    continue
                for b in {b0,-b0}:
                    if (b-d)%2:
                        continue
                    total+=1
                    if all(z%l==0 for z in (a,b,c,d)) and (a//l-c//l)%2==0 and (b//l-d//l)%2==0:
                        continue
                    primitive+=1
                    noncm+=bool(c or d)
    kernelcount=(l+1)*l**(t-1) if t else 1
    assert total%4==primitive%4==noncm%4==0
    assert 0<=noncm<=primitive<=4*kernelcount
    assert 4*m>=q or noncm==0
    assert kernelcount%Fraction(noncm,4*kernelcount).denominator == 0
    return {'all endomorphisms':total,'cyclic closed kernels':primitive//4,
            'noncommuting closed kernels':noncm//4,'all cyclic kernels':kernelcount}

if __name__=='__main__':
    data={'five':run_five(),'quaternion':{f'{q}/{l}/{t}':loops(q,l,t)
                for q in (19,31,59) for l in (2,3) for t in range(7)}}
    print(json.dumps(data,sort_keys=True,indent=2))
