from fractions import Fraction as F
from math import gcd, prod
from collections import Counter
import json

def factors(n):
    out=[]; p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def leg(x,p):
    return 0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1)

def kernel(z,r,ps):
    ans=1
    for p in ps:
        if z%p: ans*=2 if leg(z,p)==leg(r,p) else 0
    return ans

def local(p,h,t,sign):
    u=F(2*p-1,p); delta=F(2*p-1,p*p)
    w=u**(h+t) if sign==1 else u**h/F(p)**t
    return delta+(1-delta)*w/(p-2+w)

def mean(ps,h,t):
    return prod((local(p,h,t,1)+local(p,h,t,-1))/2 for p in ps)

out={'literal':[],'threshold':[]}; differing=False
for n in (9,15,25,35):
    ps=factors(n); units=[u for u in range(1,n) if gcd(u,n)==1]; L=(2*n-1).bit_length()
    kernels={}; collisions={}; count=0
    for U in units:
        t1=U; t2=U*U%n
        hist=Counter((((t1*t1+A*t1+B)%n),((t2*t2+A*t2+B)%n)) for A in range(n) for B in range(n))
        count+=n*n
        for b in units:
            acc=sum(mult*kernel(z1,1,ps)*kernel(z2,b,ps) for (z1,z2),mult in hist.items())
            kernels[U,b]=F(acc,n*n)
        acc=sum(mult*kernel(z1,1,ps)*kernel(z2,1,ps) for (z1,z2),mult in hist.items() if pow((z1-z2)%n,L,n)==0)
        collisions[U]=F(acc,n*n)
    rows=[]
    for h in range(1,5):
        for t in range(1,5):
            nd=[]
            for b in units:
                den=sum(kernels[U,1]**h*kernels[U,b]**t for U in units)
                num=sum(collisions[U]*kernels[U,1]**(h-1)*kernels[U,b]**t for U in units)
                assert den>0
                nd.append((num,den))
            external=sum(num/den for num,den in nd)/len(units)
            forward=sum(num for num,den in nd)/sum(den for num,den in nd)
            expected=mean(ps,h,t)
            assert external==expected
            if h>1: assert expected>=mean(ps,h-1,t)
            differing |= external!=forward
            rows.append({'h':h,'t':t,'external':str(external),'forward':str(forward),'different':external!=forward})
    out['literal'].append({'n':n,'coefficient_parent_pairs':count,'local_kernel_entries':len(kernels),'cases':rows})
assert differing
for n,ps in ((13*17,[13,17]),(13*17*19,[13,17,19]),(13,[13]),(13*13*17,[13,17])):
    L=(2*n-1).bit_length(); P=max(ps); u=F(2*P-1,P)
    ceil_log=(20*L-1).bit_length(); g=8*ceil_log
    lower=upper=ratios=0
    for t in (1,2,4):
        values={h:mean(ps,h,t) for h in range(1,161)}
        for h in range(2,161):assert values[h]>=values[h-1]
        for h in range(1,161):
            if u**(h+10)<=P**t*(P-2):
                assert values[h]<F(3,5); lower+=1
            if h>=g and u**(h-g)>=P**t*(P-2):
                assert values[h]>F(19,20); upper+=1
        for h in range(1,17):
            for s in range(5):
                R=values[h]/values[h+s]
                telescope=prod(values[j]/values[j+1] for j in range(h,h+s))
                assert 0<R<=1 and R==telescope
                ratios+=1
    out['threshold'].append({'n':n,'L':L,'lower_implications':lower,'upper_implications':upper,'nearby_ratio_cases':ratios,'upper_slack':g})
print(json.dumps(out,indent=2,sort_keys=True))
