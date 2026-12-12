"""Exact stage controls and known-factor generation for two separate receivers."""
from collections import Counter
from fractions import Fraction
from math import gcd,isqrt
from random import Random
import json
from quotient import chi,draw,parameters


def prime(ell):
    return ell>=2 and all(ell%k for k in range(2,isqrt(ell)+1))


def table(ell):
    vals=[-1]*ell
    for j in range(1,ell):
        vals[j*j%ell]=1
    vals[0]=0
    return vals


def small():
    count=Counter()
    rng=Random(12121749)
    for p,q in ((5,7),(5,5),(5,15),(7,55),(17,23),(101,103)):
        n=p*q
        for ell in range(7,128,4):
            if not prime(ell) or n%ell==0:
                continue
            epsilon,d=parameters(n,ell)
            chars=table(ell)
            trace=(p+epsilon*q)%ell
            binary=Counter(); raw=Counter(); oriented=Counter(); orientation=Counter()
            for a in range(1,ell):
                c=(a+d*pow(a,-1,ell))%ell
                y=chars[(a+p)*(a+epsilon*q)%ell]
                rr=chars[a]
                for fill in (-1,1):
                    label=y if y else fill
                    raw[c,y]+=1
                    binary[c,label]+=1
                    oriented[c,label*rr]+=1
                    orientation[c,rr]+=1
                    count['native_fill_atoms']+=1
            image=[]
            for c in range(ell):
                result=draw(n,ell,c,rng)
                if chars[(c*c-4*d)%ell]!=1:
                    assert result is None and all((c,v) not in binary for v in (-1,1))
                    count['empty_conditions']+=1
                    continue
                image.append(c)
                assert result[0]==c and result[1] in (-1,1)
                assert binary[c,-1]==binary[c,1]==orientation[c,1]==orientation[c,-1]==2
                z=chars[(c+trace)%ell]
                assert oriented[c,1]-oriented[c,-1]==4*z
                assert raw[c,0]==4*(z==0)
                count['prescribed_nonempty']+=1
            assert len(image)==(ell-1)//2
            native_total=2*(ell-1)
            tv=sum(abs(raw[c,v]-binary[c,v]) for c in image for v in (-1,0,1))
            assert Fraction(tv,2*native_total)==Fraction(2,ell-1)
            for t in range(ell):
                total=sum(chars[(c+trace)%ell]*chars[(c+t)%ell] for c in image)
                if t==trace:
                    assert total==len(image)-1
                else:
                    quartic=sum(chars[((c+trace)*(c+t)*(c*c-4*d))%ell] for c in range(ell))
                    assert 2*total==-1+quartic and quartic**2<=9*ell
                    count['wrong_trace_Weil_checks']+=1
            count['arms']+=1; count[f'epsilon_{epsilon}']+=1
            count['arms_with_repeated_native_base']+=int(gcd(p,q)>1)
    return dict(count)


def decode(n,local):
    x,P=0,1
    for ell,t in local:
        epsilon,_=parameters(n,ell)
        residue=t*t-2*epsilon*n
        x+=P*(((residue-x)*pow(P,-1,ell))%ell)
        P*=ell
    if P<=n*n:
        raise ValueError("insufficient CRT product")
    u=isqrt(x+2*n); v=isqrt(max(0,x-2*n))
    if u*u!=x+2*n or v*v!=x-2*n or (u-v)%2:
        raise ValueError("inconsistent trace records")
    factor=(u-v)//2
    assert 1<factor<n and n%factor==0
    return factor,P.bit_length()


def native(p,q,epsilon,d,ell,rng,chars):
    a=rng.randrange(1,ell)
    c=(a+d*pow(a,-1,ell))%ell
    raw=chars[(a+p)*(a+epsilon*q)%ell]
    filled=raw if raw else (1 if rng.getrandbits(1) else -1)
    return c,raw,filled,chars[a]


def large():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    rpub,rzero,rtrain=map(Random,(12121749,12121750,12121751))
    P=1; ell=263; zeros=[]; scores=[]; draws=0; public=0; worst=1
    sign_counts=Counter()
    while P<=n*n:
        if not prime(ell) or n%ell==0:
            ell+=4; continue
        epsilon,d=parameters(n,ell); chars=table(ell)
        sign_counts[epsilon]+=1
        c,y=draw(n,ell,rng=rpub)
        assert chars[(c*c-4*d)%ell]==1 and draw(n,ell,c,rpub)[0]==c
        public+=2
        while True:
            c,raw,_,_=native(p,q,epsilon,d,ell,rzero,chars)
            draws+=1
            if raw==0:
                zeros.append((ell,-c%ell)); break
        # The scoring routine sees only c and the product of the two signed reports.
        data=[]
        for _ in range(320):
            c,_,y,rr=native(p,q,epsilon,d,ell,rtrain,chars)
            data.append((c,y*rr))
        values=[sum(sg*chars[(c+t)%ell] for c,sg in data) for t in range(ell)]
        best=max(range(ell),key=values.__getitem__)
        second=max(v for j,v in enumerate(values) if j!=best)
        worst=min(worst,Fraction(values[best]-second,320))
        scores.append((ell,best))
        assert best==zeros[-1][1]==(p+epsilon*q)%ell
        P*=ell; ell+=4
    f,bits=decode(n,zeros); g,_=decode(n,scores)
    assert f==g==p
    return dict(n_bits=n.bit_length(),arm_count=len(zeros),arm_range=[zeros[0][0],zeros[-1][0]],
                signs=dict(sign_counts),CRT_product_bits=bits,bare_source_queries=public,
                labelled_zero_records=draws,marked_records=320*len(scores),minimum_score_gap=str(worst),
                receivers_verified_factor=str(f))


if __name__=="__main__":
    print(json.dumps(dict(small=small(),large=large()),indent=2))
