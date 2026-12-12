"""Exact finite controls for a regular coordinate of the masked quadric."""
import itertools
import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import gcd, prod


@cache
def factors(n):
    out = {}
    for p in range(2, n+1):
        while n % p == 0:
            out[p] = out.get(p, 0)+1
            n //= p
    return out


def units(n):
    return [a for a in range(1, n) if gcd(a,n)==1]


def sign(a,p):
    return 1 if pow(a,(p-1)//2,p)==1 else -1


def order(x,p,e):
    return next((j for j in range(e) if x % p**(j+1)), e)


@cache
def hist(n,a):
    return Counter((y*y-a*z*z)%n for y,z in itertools.product(range(n),repeat=2))


def local(p,e,a,b):
    v=order(b,p,e)
    if sign(a,p)>0:
        if v<e:
            return (v+1)*(p-1)*p**(e-1)
        return p**e+e*(p-1)*p**(e-1)
    if v==e:
        return p**(2*(e//2))
    return (p+1)*p**(e-1) if v%2==0 else 0


def main():
    out=Counter()
    for n in (9,15,25,27,45,77):
        for a in units(n):
            for t in range(n):
                b=1-t*t
                actual=hist(n,a)[b%n]
                assert actual==prod(local(p,e,a,b) for p,e in factors(n).items())
                out["coordinate_slices"]+=1
                if gcd(b,n)==1:
                    assert actual==n*prod(1-F(sign(a,p),p) for p in factors(n))
                    out["regular_slices"]+=1
    for n in (15,45,105):
        primes=list(factors(n)); us=units(n)
        panels=[(u,) for u in us]+list(itertools.product(us[:5],repeat=2))
        primitive=[(x,y) for x,y in itertools.product(range(n),repeat=2) if gcd(gcd(x,y),n)==1]
        for axes in (1,2):
            flags=Counter(tuple(p for p in primes if x%p==0 or (axes==2 and y%p==0))
                          for x,y in primitive)
            for S,num in flags.items():
                expected=prod(F(axes,p+1) if p in S else 1-F(axes,p+1) for p in primes)
                assert F(num,len(primitive))==expected
                out["primitive_axis_patterns"]+=1
        norms=Counter((b*b+c*c)%n for b,c in itertools.product(range(n),repeat=2)
                      if gcd(b*b+c*c,n)==1)
        assert set(norms)==set(us) and len(set(norms.values()))==1
        out["unit_norm_bins"]+=len(norms)
        for tags in panels:
            kernel=[S for k in range(len(primes)+1) for S in itertools.combinations(primes,k)
                    if all(prod(sign(g,p) for p in S)==1 for g in tags)]
            words=[prod(g**b for g,b in zip(tags,bits))%n
                   for bits in itertools.product(range(2),repeat=len(tags))]
            den=sum(sum(hist(n,a)[(1-x*x)%n] for x in range(n)) for a in words)
            for b,c in ((1,0),(1,1),(1,2)):
                w=(b*b+c*c)%n
                if gcd(w,n)!=1:
                    continue
                # Direct coordinate x is eliminated using b=1; no change-of-basis formula.
                num=sum(1 for a in words for y,z in itertools.product(range(n),repeat=2)
                        if ((-c*y)**2+y*y-a*z*z-1)%n==0)
                r=F(n*num,den)
                wp={S:F(1,prod(S)) for S in kernel}
                assert r==sum(wp[S]*prod(-sign(w,p) for p in S) for S in kernel)/sum(wp.values())
                out["masked_rotated_counts"]+=1
                if len(kernel)==2 and len(kernel[1])<len(primes) and r!=1:
                    D=prod(kernel[1])
                    assert (1-r)*n/(1+r)==n//D
                    out["recovered_even" if len(kernel[1])%2==0 else "recovered_odd"]+=1
    for n in (15,35,77):
        us=units(n)
        predicted=Counter()
        for z in range(n):
            d=gcd(z,n); md=n//d
            choices=units(d) if d!=1 else [0]
            for r in us:
                for a0 in choices:
                    # CRT by a short direct scan in these reference rings.
                    a=next(a for a in us if (a-a0)%d==0 and (a-r*r)%md==0)
                    predicted[a,z*r%n,z]+=F(1,n*len(us)*len(choices))
        direct={(a,y,z) for a in us for y,z in itertools.product(range(n),repeat=2)
                if (y*y-a*z*z)%n==0}
        assert set(predicted)==direct and set(predicted.values())=={F(1,len(direct))}
        out["free_squarefree_triples"]+=len(direct)
    for m in (15,21,45):
        dists={}
        for p,e in factors(m).items():
            n=p**(2*e); counts=Counter(); us=units(n)
            for z in range(n):
                g=gcd(z*z,n); mod=n//g
                for y in range(n):
                    if y*y%g:
                        continue
                    residue=0 if mod==1 else (y*y//g)*pow(z*z//g,-1,mod)%mod
                    if mod==1 or gcd(residue,mod)==1:
                        counts[order(z,p,e)]+=len(us) if mod==1 else g
            base=(p-1)**2*p**(4*e-2)
            assert all(counts[k]==base for k in range(e))
            assert counts[e]==base*F(p,p-1)
            dists[p]=[F(counts[k],sum(counts.values())) for k in range(e+1)]
        split=1-prod(row[0] for row in dists.values())-prod(row[-1] for row in dists.values())
        assert split>=F(39,100)
        out["squared_input_factor_probabilities"]+=1
    return dict(sorted(out.items()))


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
