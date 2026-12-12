"""Original exact-law controls. No cutoff source is accessed."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt
from random import Random
import json
from golden import UniformDigits, centered_sum, divisor_table, exact_cdf, golden_lag, moments, sample


def small_moments():
    total=0
    for n,m,a,b in product(range(12),range(1,9),range(-5,7),range(-5,7)):
        fs=[(a*i+b)//m for i in range(n)]
        assert moments(n,m,a,b)==(sum(fs),sum(i*f for i,f in enumerate(fs)),sum(f*f for f in fs))
        total+=1
    return total


def run_targets(n, draws, rng, physical):
    h=golden_lag(n);q=n//gcd(h,n);dtab=divisor_table(n)
    divisors=[d for d,phi in dtab]
    assert sum(phi for _,phi in dtab)==n
    st=Counter()
    if physical:
        residues=[min(h*y%n,(-h*y)%n) for y in range(n)]
        assert Q(2*sum(residues),n*n)==Q(q*q-1,2*q*q)
        for d,e in zip(divisors,divisors[1:]):
            totals=[0]*4
            for y in range(d,e):
                for a in range(n):
                    i=int(a*y%n<=n//2);j=int((a+h)*y%n<=n//2)
                    totals[2*i+j]+=1
            cdf=[Q(sum(totals[:i]),sum(totals)) for i in (1,2,3)]
            assert cdf==exact_cdf(n,h,d,e,dtab)==exact_cdf(n,h,d,e)
            assert centered_sum(n,h,d,e)==sum(residues[d:e])
            base=Q(q*q-1,4*q*q)
            assert all(abs(v-u)<=Q(8*n.bit_length()+1,e-d)+Q(1,isqrt(n))
                       for v,u in zip((Q(1,2)-base,Q(1,2),Q(1,2)+base),cdf))
            st['physical_pairs']+=sum(totals)
            st['gap_tables']+=1
        for a in range(n):
            for b in range(a,n+1):
                assert centered_sum(n,h,a,b)==sum(residues[a:b]);st['intervals']+=1
    for _ in range(draws):
        t=rng.randrange(1,n);seed=rng.getrandbits(128)
        lo=max(d for d in divisors if d<=t);hi=min(d for d in divisors if d>t)
        cdf=exact_cdf(n,h,lo,hi,dtab);expected=UniformDigits(n,Random(seed)).label(cdf)
        u,v=sample(n,t,Random(seed),st)
        assert expected==2*u+v;st['same_ticket']+=1
    return st


def box(v):
    return 1 if not v else 1<<(abs(v).bit_length()-1)


def lag_controls(N):
    """All-A mean of the finite dyadic guard via independent offset residue counts."""
    H=box(N//2)
    rr=range(-(N//2),N//2+1)
    p=divisor_table(N)[1][0]
    out=[]
    for h in dict.fromkeys((golden_lag(N),1,max(1,N//(12*p)))):
        diag=0;non=0
        counts={}
        for r1,r2 in product(rr,repeat=2):
            k=r1+r2;g=gcd(k,N);c=r2*h%g
            if (g,c) not in counts:
                counts[g,c]=g*sum(H//box(min(s,N-s)) for s in range(c,N,g) if s)
            term=(H//box(r1))*(H//box(r2))*counts[g,c]
            if not k:diag+=term
            else:non+=term
        # Direct per-A cyclic convolution, then sum the modular weights.
        direct=0
        if N<=77:
            for a in range(N):
                left=Counter();right=Counter()
                for z in rr:
                    left[a*z%N]+=H//box(z)
                    right[(a+h)*z%N]+=H//box(z)
                for s,v in left.items():
                    for t,w in right.items():
                        residue=(s+t)%N
                        if residue: direct+=N*v*w*(H//box(min(residue,N-residue)))
            assert Q(direct,N)==diag+non
        if h==golden_lag(N):
            assert Q(diag,H**3)<=64*N.bit_length()
        out.append({'h':h,'diagonal':str(Q(diag,H**3)),'off_diagonal_mean':str(Q(non,H**3)),
                    'independent_convolution':N<=77})
    return out


if __name__=='__main__':
    small=(9,15,21,35,49,77,105,143,221)
    rng=Random(202612121445)
    samples={n:run_targets(n,128,rng,True) for n in small}
    for n in (1009*1013,10007*10009):
        samples[n]=run_targets(n,200,rng,False)
    out={'floor_moment_tables':small_moments(),'samples':samples,'guard_means':{n:lag_controls(n) for n in small}}
    print(json.dumps(out,sort_keys=True,indent=2))
