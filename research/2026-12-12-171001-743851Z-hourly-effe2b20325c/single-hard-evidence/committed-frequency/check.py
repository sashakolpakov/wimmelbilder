"""Independent transformed-address grading by weighted Euclidean sums."""
from fractions import Fraction as F
from collections import Counter
from math import gcd,isqrt
from random import Random
import json
from address_base import Ticket,bank_at,native_count,least,moments,sample_pad
from periodic import sample,bounds,ceildiv

def count(p,c,a,r,end):
    s=(p-1)//2
    i=pow(p,-1,c)
    slope=-2*a*i
    ans=0
    for start,num,w0,d in [(1-s,s-1,1,1),(0,s-1,s-1,-1)]:
        intercept=a*r*i+slope*start
        u,ui,_=moments(num,c,slope,intercept)
        v,vi,_=moments(num,c,slope,intercept-end)
        ans+=w0*(u-v)+d*(ui-vi)
    return ans

def grade(n,c,a,r,p,cuts,rows,seeds,small):
    s=(p-1)//2
    q=n//p
    K=len(cuts)+sum(k for _,k in rows)
    g,psi=[Ticket(seed,(32*n*(K+1)).bit_length()) for seed in seeds]
    l,u=0,c-1
    while l<u:
        m=(l+u)//2
        if psi.cell(F(count(p,c,a,r,m+1),s*(s-1))):
            l=m+1
        else:
            u=m
    y=l
    v=y*pow(a,-1,c)%c
    w=(r-p*v)*pow(2,-1,c)%c
    if w>s-2:
        w-=c
    assert 1-s<=w<=s-2
    theta=(g.floor(q)+F((p*v+2*w)%(p*c),p*c))/q
    if small:
        wgt=Counter()
        for I in range(s-1):
            for J in range(s):
                w1=I-J
                v1=(r-2*w1)*pow(p,-1,c)%c
                wgt[(a*v1)%c]+=1
                if (I,J)==(0,0):
                    for j in range(q):
                        assert (p*(v1+c*j)+2*w1)%c==r
        assert sum(wgt.values())==s*(s-1)
        for t,wt in wgt.items():
            assert count(p,c,a,r,t+1)-count(p,c,a,r,t)==wt
    return sum(F(y,c)>=x for x in cuts),bank_at(theta,r,c,rows)

def blocks():
    checks=0
    for p in (7,13,23):
        for H in (1,2,4):
            if H>=p:continue
            B=2017
            for a in (B**2//40+1,-B+2,13*17):
                if a%p==0:continue
                for h in range(1,H+1):
                    for left in range(B,2*B,p):
                        right=min(2*B-1,left+p-1)
                        lifts=set()
                        hits=0
                        for c in range(left,right+1):
                            if c%p==0:continue
                            lo,hi=bounds(c,a,h,H)
                            z0=(-2*a*h*pow(c,-1,p))%p
                            numer=c*z0+2*a*h
                            y=F((2*numer+c*p)%(2*c*p)-c*p,2*c)
                            assert abs(y)<=F(p,2) and (y*c).denominator==1
                            if abs(y)<=F(H,h):
                                z=(y*c-2*a*h)/c
                                assert z.denominator==1 and lo<=z<=hi
                                assert z not in lifts
                                lifts.add(z)
                                hits+=1
                        assert hits <= 1+2*F(H,h)+F(2*h*abs(a)*p,B*B)
                        checks+=1
    return checks

def run():
    stats=Counter()
    rng=Random(12122631)
    cases=[]
    for n in (25,35,49,77,125,143,245,385,1009*1013):
        p=least(n); B=n**3
        a=(B if n%4==1 else -B**2//n)+1
        while gcd(n,a)>1:a+=1
        c=sample_pad(n,rng)
        cuts=[F(1,10),F(1,4),F(3,5)]
        rows=[(1,3),(-17,4)]
        for t in range(8):
            r=0 if t%2==0 else rng.randrange(c)
            seeds=[rng.getrandbits(96) for _ in range(2)]
            out,br,W=sample(n,c,a,r,cuts,rows,seeds,max_pairs=10**7,repair_limit=10**6)
            assert out==grade(n,c,a,r,p,cuts,rows,seeds,p<50)
            stats[br]+=1
        cases.append([str(n),str(a),str(c)])
    large=[]
    for p,q in ((1000003,1000033),(664613997892457936451903530140184963,996920996838686904677855295210326351)):
        n=p*q;B=n**3; a=n**5-1
        c=sample_pad(n,rng); rows=[(9,3),(-2**128+1,4)]; cuts=[F(1,16),F(1,8),F(1,4)]
        seeds=(177,91);r=0
        try:
            out,br,W=sample(n,c,a,r,cuts,rows,seeds,max_pairs=18000000,repair_limit=2000000)
            assert out==grade(n,c,a,r,p,cuts,rows,seeds,False)
            large.append(dict(n=str(n),bits=n.bit_length(),pad=str(c),branch=br,pairs=W))
        except RuntimeError as exc:
            large.append(dict(n=str(n),bits=n.bit_length(),pad=str(c),harness_stop=str(exc)))
    return dict(small=dict(stats),small_native_and_frequency_and_pad=cases,large=large,block_checks=blocks())
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
