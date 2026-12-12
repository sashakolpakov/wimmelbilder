"""Standalone exhaustive arithmetic for the archived small examples."""
from collections import Counter
from fractions import Fraction
from math import gcd, prod, isqrt
import json

def units(n):
    return [i for i in range(n) if gcd(i,n)==1]

def primes(n):
    return [i for i in range(2,n+1) if n%i==0 and all(i%j for j in range(2,isqrt(i)+1))]

def chi(x,p):
    return (p + 1) // 2 if p == 2 else (0 if x%p==0 else (1 if pow(x,(p-1)//2,p)==1 else -1))

def f(t,a,b,n):
    return (t*t*t+a*t+b)%n

def local(p,a,b):
    return sum(chi(f(t,a,b,p),p) for t in range(p))

def geometry(p,a,b):
    points = 1+sum(y*y%p == f(t,a,b,p) for t in range(p) for y in range(p))
    return p+1-points

def kernels(n,us):
    rows=[]
    for ft in range(n):
        g=gcd(pow(ft,n.bit_length(),n),n)
        h=n//g
        counts=Counter()
        for u in us:
            value=ft*u*u%h
            for v in us:
                actual = value+h*((v-value)*pow(h,-1,g)%g) if g>1 else value
                counts[actual]+=1
        assert sum(counts.values())==len(us)**2 and set(counts)<=set(us)
        rows.append(counts)
    return rows

def main():
    curves=[(0,0),(-1,0),(-3,2),(2,3),(1,1)]
    data={'rows':[],'fixed_addresses':[],'trace_table':[],'family_second_moments':[]}
    for n in (9,15,25,35,45):
        us=units(n)
        rows=kernels(n,us)
        ps=primes(n)
        for a,b in curves:
            tally=Counter()
            for t in range(n):
                tally.update(rows[f(t,a,b,n)])
            traces=[local(p,a,b) for p in ps]
            for r in us:
                theory=prod(1+Fraction(chi(r,p)*s,p) for p,s in zip(ps,traces))
                assert Fraction(tally[r],n*len(us))==theory
            data['rows'].append([n,a,b,traces,n*len(us)**2])
        if n in (15,25,35):
            for j in (0,1,3,5,7):
                counts=Counter()
                pair=Counter((b,f(j,a,b,n)) for a in range(n) for b in range(n))
                for (v1,v2),multiplicity in pair.items():
                    for x,c in rows[v1].items():
                        for y,d in rows[v2].items():
                            counts[x*y%n]+=multiplicity*c*d
                scale=n**2*len(us)**3
                for r in us:
                    prediction=prod(1+Fraction((p-1)*chi(r,p),p) for p in ps if j%p==0)
                    assert Fraction(counts[r],scale)==prediction
                data['fixed_addresses'].append([n,j,gcd(n,j),len(set(counts.values())),str(Fraction(counts[1],scale))])
    for p in (3,5,7,11,13,17,19):
        for a,b in curves:
            s=local(p,a,b)
            smooth=bool((4*a**3+27*b*b)%p)
            if smooth:
                assert s==-geometry(p,a,b)
            data['trace_table'].append([p,a,b,s,smooth])
        if p in (5,7,11,13):
            v=sum(local(p,a,b)**2 for a in range(p) for b in range(p))
            assert v==p*p*(p-1)
            data['family_second_moments'].append([p,v])
    data['opposite_sign_example']=next(([a,b,local(5,a,b),local(7,a,b)] for a in range(35) for b in range(35)
        if gcd(4*a**3+27*b*b,35)==1 and local(5,a,b)*local(7,a,b)<0),None)
    print(json.dumps(data,sort_keys=True,indent=2))

if __name__=='__main__':
    main()
