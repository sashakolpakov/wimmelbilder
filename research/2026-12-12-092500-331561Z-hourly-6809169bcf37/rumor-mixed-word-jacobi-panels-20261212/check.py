from fractions import Fraction as F
from itertools import product
from math import gcd
from collections import Counter
import json

def leg(x,p):
    return 0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1)

def value(coeff,x,p):
    y=1
    for a in reversed(coeff): y=(y*x+a)%p
    return y

def local(p,k,U,signs):
    sites=[pow(U,i,p) for i in range(1,k+1)]
    blocks={x:[signs[i] for i,y in enumerate(sites) if y==x] for x in set(sites)}
    def block(x):
        ss=blocks[x]
        if len(set(ss))>1: return [F(1)]+[F(0)]*(p-1),False,None
        eps=ss[0]; th=F(1,1+(p-1)*2**(len(ss)-1))
        return [th if z==0 else (2*(1-th)/(p-1) if leg(z,p)==eps else F(0)) for z in range(p)],True,eps
    if sites[0]==sites[1]: return [F(1)]+[F(0)]*(p-1),'C',None
    a,pa,ea=block(sites[0]); b,pb,eb=block(sites[1])
    dist=[sum(a[x]*b[(x-d)%p] for x in range(p)) for d in range(p)]
    if not pa and not pb: return dist,'C',None
    if pa and pb: return dist,'H',None
    return dist,'S',ea if pa else leg(-1,p)*eb

out={'field':[],'ring':[]}
for p in (3,5,7):
    cases=coeffchecks=0; types=Counter(); maxH=maxS=F(0)
    for k in (2,3,4):
        for U in range(1,p):
            sites=[pow(U,i,p) for i in range(1,k+1)]
            hist=Counter(tuple(value(c,x,p) for x in sites) for c in product(range(p),repeat=k))
            coeffchecks+=p**k
            for signs in product((-1,1),repeat=k):
                raw=[0]*p
                for vals,count in hist.items():
                    weight=count
                    for z,s in zip(vals,signs):
                        weight*=1 if z==0 else (2 if leg(z,p)==s else 0)
                    raw[(vals[0]-vals[1])%p]+=weight
                Z=sum(raw); assert Z>0
                actual=[F(v,Z) for v in raw]
                expected,typ,eps=local(p,k,U,signs)
                assert actual==expected
                _,flipped,eps2=local(p,k,U,tuple(-s for s in signs))
                assert typ==flipped
                if typ=='C': assert actual==[F(1)]+[F(0)]*(p-1)
                elif typ=='H':
                    tv=sum(abs(x-F(1,p)) for x in actual)/2
                    assert tv<=F(3,p); maxH=max(maxH,tv)
                else:
                    assert eps2==-eps
                    shell=[F(2,p-1) if leg(x,p)==eps else F(0) for x in range(p)]
                    tv=sum(abs(x-y) for x,y in zip(actual,shell))/2
                    assert tv<=F(1,p); maxS=max(maxS,tv)
                types[typ]+=1; cases+=1
    out['field'].append({'p':p,'coefficient_parent_pairs':coeffchecks,'conditional_laws':cases,'types':dict(types),'maximum_H_TV':str(maxH),'maximum_S_TV':str(maxS)})

for n,p in ((9,3),(25,5)):
    units=[x for x in range(n) if gcd(x,n)==1]
    coeffchecks=obschecks=0
    for U in units:
        t1=U; t2=U*U%n
        H0=t1*t2%n; H1=-(t1+t2)%n
        for c in units:
            images=set()
            for a,b in product(range(n),repeat=2):
                aa=(c*a+(1-c)*H0)%n; bb=(c*b+(1-c)*H1)%n
                images.add((aa,bb))
                for t in (t1,t2):
                    assert value((aa,bb),t,n)==c*value((a,b),t,n)%n
                coeffchecks+=1
            assert len(images)==n*n
    for z in range(n):
        for v,w,c,a in product(units,repeat=4):
            r=z*v*v%n if z%p else w
            zz=c*z%n; vv=a*v%n; ww=c*a*a*w%n
            rr=zz*vv*vv%n if zz%p else ww
            assert rr==c*a*a*r%n
            obschecks+=1
    out['ring'].append({'n':n,'coefficient_bijection_checks':coeffchecks,'observation_checks':obschecks})
print(json.dumps(out,indent=2,sort_keys=True))
