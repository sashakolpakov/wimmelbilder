"""Exact finite forward-versus-reversed posterior audit; Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod
import json

def blocks(n):
    d=2
    parts=[]
    while n>1:
        if n%d==0:
            h=1
            while n%d==0:
                n//=d
                h*=d
            parts.append((d,h))
        d+=1
    return parts

def units(n):
    return [v for v in range(n) if gcd(v,n)==1]

def local_sign(r,p):
    s=pow(r,(p-1)//2,p)
    return 1 if s==1 else -1

def crt(a,h,b,g):
    value=a%h
    return value+h*((b-value)*pow(h,-1,g)%g) if g>1 else value

def forward(n):
    us=units(n)
    rows=[]
    for z in range(n):
        g=gcd(n,pow(z,n.bit_length(),n)); h=n//g
        rows.append(Counter(crt(z*u*u,h,v,g) for u,v in product(us,repeat=2)))
    return rows

def reverse(n,r):
    us=units(n)
    histogram=Counter()
    for z0,u in product(range(n),us):
        g=gcd(n,pow(z0,n.bit_length(),n)); h=n//g
        z=crt(r*pow(u,-2,h),h,z0,g) if h>1 else z0
        histogram[z]+=1
    return [F(histogram[z],n*len(us)) for z in range(n)]

def run(n):
    parts=blocks(n); us=units(n)
    hist=forward(n)
    for r in us:
        post=reverse(n,r)
        total=sum(row[r] for row in hist)
        assert [F(row[r],total) for row in hist]==post
    flags=lambda d:tuple(p for p,h in parts if d%p==0)
    proposals=Counter(flags(u*v) for u,v in product(range(n),repeat=2))
    for mask,count in proposals.items():
        incidence=prod(1-F((p-1)**2,p*p) if p in mask else F((p-1)**2,p*p) for p,h in parts)
        assert F(count,n*n)==incidence
    out=[]
    candidates=(1,next(r for r in us if local_sign(r,parts[0][0])<0 and all(local_sign(r,p)>0 for p,h in parts[1:])))
    for r in candidates:
        ans={}
        for p,h in parts:
            signs=local_sign(r,p)
            q=F(p+(p-1)*signs,p*p+(p-1)*signs)
            assert 0<=q<=1-F((p-1)**2,p*p)
            base1,base2=reverse(h,1),reverse(h,r%h)
            ans[p]=(q,base1,base2)
        previous={}
        observed_delta=Counter()
        counted=0
        for d in range(n):
            mask=flags(d)
            if mask not in previous:
                expected={}
                for z,z2 in product(range(n),repeat=2):
                    w=F(1)
                    for p,h in parts:
                        q,b1,b2=ans[p]
                        if p in mask:
                            if z%p!=z2%p:
                                w=0; break
                            if local_sign(r,p)<0:
                                w*=p if z%p==0 else 0
                            elif z%p==0:
                                w*=F(p,2*p-1)
                            else:
                                w*=F(4*p,2*p-1) if local_sign(z,p)>0 else 0
                        else:
                            w*=h*h*b1[z%h]*b2[z2%h]
                    expected[z,z2]=w
                previous[mask]=expected
            expected=previous[mask]
            for t in range(n) if n in (9,15) else (0,):
                t2=(t+d)%n
                pairs=[((t*t*t+a*t+b)%n,(t2*t2*t2+a*t2+b)%n) for a,b in product(range(n), repeat=2)]
                raw=Counter(pairs)
                mass=sum(m*hist[z][1]*hist[z2][r] for (z,z2),m in raw.items())
                for z,z2 in raw:
                    assert n*n*hist[z][1]*hist[z2][r]==mass*expected[z,z2]
                observed_delta[d]+=mass
                if d==0 and t==0:
                    total=mass
                    proper=sum(m*hist[z][1]*hist[z2][r] for (z,z2),m in raw.items() if 1<gcd(n,z)<n)
                counted+=len(pairs)
        complete=sum(observed_delta.values())
        for d in range(n):
            prob=prod(ans[p][0]/(h//p) if d%p==0 else (1-ans[p][0])/(h-h//p) for p,h in parts)
            assert F(observed_delta[d],complete)==prob
        if n in (15,35) and r!=1:
            assert F(proper,total)==1-F(1,2*parts[1][0]-1)
        out.append({'target':[1,r], 'curve_address_configurations':counted,'equal_address_proper_gcd':str(F(proper,total)),
                    'posterior_collision':[str(ans[p][0]) for p,h in parts]})
    return {'N':n,'one_output_targets':len(us),'gcd_proposal_pairs':n*n,'shared_curve_tests':out}

if __name__=='__main__':
    print(json.dumps([run(n) for n in (9,15,25,35,45)],sort_keys=True,indent=2))
