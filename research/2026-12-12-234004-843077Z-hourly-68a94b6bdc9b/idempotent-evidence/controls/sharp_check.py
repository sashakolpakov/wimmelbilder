from fractions import Fraction
from math import gcd
from flint import arb,acb,ctx
import json
ctx.prec=192
TOL=arb(2)**-110
def ar(x):return arb(x.numerator)/x.denominator if isinstance(x,Fraction) else arb(x)
def root(a,n):
    t=arb(2*(a%n))/n
    return acb(t.cos_pi(),t.sin_pi())
def weight(z):return (z*z.conjugate()).real
def zero(x):assert x.contains(0) and x.abs_upper()<TOL,str(x)
def le(x,y):assert (x-y).upper()<TOL,(str(x),str(y))
def factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0:n//=p;e+=1
            out.append((p,e))
        p+=1
    if n>1:out.append((n,1))
    return out
def amp(t,H,n,roots):return acb(1) if t==0 else (roots[t]**H-1)/(H*(roots[t]-1))

sharp=[];counter=[];balanced=[];height_checks=0
for n in (15,21,35,77,105,143,221,385,1001,9,25,27,45,125):
    fac=factors(n);squarefree=all(e==1 for _,e in fac);R=2**len(fac)
    fibers=[0]*n
    for u in range(n):fibers[u*(u-1)%n]+=1
    if not squarefree:
        assert max(fibers)>R
        counter.append({'n':n,'reference_factors':fac,'idempotent_count':R,'maximum_fiber':max(fibers),'oversized_fibers':[(i,v) for i,v in enumerate(fibers) if v>R]})
        continue
    assert max(fibers)<=R
    H=1
    while H<n:H*=2
    s=H%n;roots=[root(t,n) for t in range(n)]
    ws=[weight(amp(t,H,n,roots)) for t in range(n)]
    raw_fourier=sum(ws,arb(0))*H*H
    zero(raw_fourier-ar(H*H+s*(n-s)))
    leakage=sum((fibers[t]*ws[t] for t in range(1,n)),arb(0))
    bound=Fraction(R*s*(n-s),H*H)
    le(leakage,ar(bound));assert bound<=Fraction(R,8)
    total=ar(R)+leakage
    rootprob=ar(R-2)/total
    le(ar(Fraction(8*(R-2),9*R)),rootprob)
    proper=sum((ws[u*(u-1)%n] for u in range(n) if 1<gcd(u,n)<n),arb(0))/total
    sharp.append({'n':n,'H':H,'reference_factors':fac,'R':R,'max_fiber':max(fibers),'s':s,'leakage':str(leakage),'sharp_bound':str(bound),'nontrivial_root_probability':str(rootprob),'proper_gcd_probability':str(proper)})

for n,p,q in ((15,3,5),(21,3,7),(35,5,7),(77,7,11),(143,11,13),(221,13,17),(437,19,23)):
    assert p*q==n and 4*p*p>=n
    roots=[root(t,n) for t in range(n)]
    qs=[u*(u-1)%n for u in range(n)]
    term=[acb(1) for _ in range(n)]
    sums=[acb(0) for _ in range(n)]
    ratios=[];snapshots=[]
    for H in range(1,n+1):
        sums=[x+y for x,y in zip(sums,term)]
        # Exact residue indexing avoids exponential rectangular-ball wrapping.
        term=[roots[(H*q0)%n] for q0 in qs]
        ws=[weight(z/H) for z in sums]
        total=sum(ws,arb(0))
        numerator=sum((ws[u] for u in range(n) if 1<gcd(u,n)<n),arb(0))
        le(numerator,ar(4)+ar(Fraction(2*(p+q),H)))
        if 16*H*H<=n:le(ar(Fraction(3*n,4*H)),total)
        le(4/(arb.pi()**2)*(arb(n)/H).sqrt(),total)
        hit=numerator/total;ratio=hit/(arb(H)/n).sqrt()
        le(ratio,arb(60));height_checks+=1
        ratios.append((ratio,H))
        if H in {1,n,n//2,max(1,int(n**0.5)//4)}:
            snapshots.append({'H':H,'total':str(total),'numerator':str(numerator),'proper_probability':str(hit),'scaled_ratio':str(ratio)})
    best=max(ratios,key=lambda x:float(x[0].mid()))
    balanced.append({'n':n,'reference_pq':[p,q],'heights_tested':n,'largest_ratio_height':best[1],
                     'max_ratio_lower':str(max(x.lower() for x,_ in ratios)),'max_ratio_upper':str(max(x.upper() for x,_ in ratios)),'snapshots':snapshots})

print(json.dumps({'scope':'Forward squarefree leakage and balanced-length grades, not an acquired quadratic sampler','sharp':sharp,'non_squarefree_fiber_countercontrols':counter,'balanced':balanced,'height_checks':height_checks,'failures':[]},indent=2,sort_keys=True))
