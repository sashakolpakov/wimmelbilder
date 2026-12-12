"""Registered finite controls. Run this file with python-flint."""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random
import json
from flint import arb,acb,ctx
from conditional import circle,exact_cut,progressions
from sampler import Ticket,tree,soft_cuts,graded,soft,hard,label
from roots import RootSearch


def tape(seed):
    return Ticket(Random(seed),512)


def forbidden(n):
    raise AssertionError('unexpected large factor callback')


def raw(P,T,a):
    s=(P-1)//2
    weights={}
    for i in range(s-1):
        for j in range(s):
            w=i-j
            if (w-P*a)%T==0:
                weights[w]=weights.get(w,0)+1
    return weights


def small():
    ctx.prec=600
    rows=records=windows=0
    paths={}
    for p,q in ((11,13),(17,19),(23,29),(53,61)):
        n=p*q
        for T in (2,3):
            for R in (0,1):
                a=R*pow(n,-1,T)%T
                def rule(path):
                    if not path: return n//5,True
                    return (0 if path[0] else -n//7),False
                leaves=tree(2,rule)
                for P in (p,n):
                    pr,norm=progressions(P,T,a)
                    weights=raw(P,T,a)
                    assert sum(weights.values())==norm
                    cum=arb(0)
                    symbolic=soft_cuts(P,T,a,leaves)
                    for bidx,bits in enumerate(product((0,1),repeat=2)):
                        mass=arb(0)
                        for w,count in weights.items():
                            term=arb(count)/norm
                            for i,b in enumerate(bits):
                                k,si=rule(bits[:i])
                                z=circle(k*w,P)
                                v=z.imag if si else z.real
                                term*=(1+(v if b else -v))/2
                            mass+=term
                        cum+=mass
                        target=symbolic[bidx] if bidx<3 else arb(1)
                        assert (cum-target).abs_upper()<arb(2)**-200
                        rows+=1
                    for k in (0,-37,123,n//5):
                        for c in (F(0),F(1,3),F(1,2),F(1),F((k*next(iter(weights)))%P,P)):
                            expected=F(sum(v for w,v in weights.items() if F((k*w)%P,P)<c),norm)
                            assert exact_cut(P,T,a,k,c)==expected
                            records+=1
                ss=RootSearch(n)
                got,info=soft(n,T,R,2,rule,tape(37),ss)
                assert got==graded(p,T,a,leaves,tape(37))
                paths[info['branch']]=paths.get(info['branch'],0)+1
                ss=RootSearch(n)
                cuts=(F(1,3),F(1,2),F(3,4))
                k=-n//2
                got,info=hard(n,T,R,k,cuts,tape(221),ss)
                assert got==label([exact_cut(p,T,a,k,c) for c in cuts],tape(221),0)
                paths[info['branch']]=paths.get(info['branch'],0)+1
        for x in (-2*n-69,-n-5,n//3,n+11):
            ss=RootSearch(n)
            for width in (3,17,80):
                got=ss.interval(x-width,x+width)
                expected=[j for j in range(x-width,x+width+1) if gcd(j,n)>=1<<ss.j]
                assert got==expected
                windows+=1
    return dict(path_cdfs=rows,verified_hard_cuts=records,exhaustive_gcd_windows=windows,sampler_branches=paths)


def large():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    T=2**24
    R=17
    a=R*pow(n,-1,T)%T
    center=2**45+3
    k=(center*p+T//2)//T
    s=RootSearch(n)
    f,r=s.screen(k*T,T)
    assert f==p and n%(center*p)!=0
    planted=dict(known_factor_only_for_plant_and_grading=True,interval_width=2*T+1,
                 genuine_nondivisor_multiple=str(center*p),**s.stats())
    def public(path):
        if not path: return n//7,True
        return (n//11 if path[0] else -(n//13)),False
    s=RootSearch(n)
    out,st=soft(n,T,R,2,public,tape(1201226),s,forbidden)
    assert st['branch']=='public' and out==graded(p,T,a,tree(2,public),tape(1201226))
    soft_result=dict(labels=out,**st)
    k=(n+T-1)//T
    s=RootSearch(n)
    cuts=(F(1,4),F(1,2),F(3,4))
    out,st=hard(n,T,R,k,cuts,tape(832025),s,forbidden)
    known=label([exact_cut(p,T,a,k,c) for c in cuts],tape(832025),0)
    assert st['branch']=='shared-public' and out==known and st['residual']!=0
    sharp_result=dict(label=out,**st)
    s=RootSearch(n)
    for h in range(1,9):
        center=h*(n//7)*T
        radius=8*T//h
        proper,shared=s.screen(center,radius)
        native={P:(center+P//2)%P-P//2 for P in (p,q,n)}
        # All three moduli exceed twice the search width at this fixture.
        expected_proper={P for P in (p,q) if abs(native[P])<=radius and (center-native[P])%n}
        if expected_proper:
            assert proper in expected_proper and shared is None
        else:
            assert proper is None and shared==(native[n] if abs(native[n])<=radius else None)
    return dict(bits=n.bit_length(),T=T,R=R,planted=planted,soft=soft_result,hard=sharp_result,
                eight_additional_graded_certificates=s.stats())


def interface():
    p,q,T=11,13,151
    n=p*q
    counts={"positive":0,"empty":0,"empty_zero_depth_or_cuts":0}
    for R in range(T):
        a=R*pow(n,-1,T)%T
        weights=raw(p,T,a)
        sample=lambda path:(-7,True)
        cuts=(F(1,2),)
        z,st=soft(n,T,R,1,sample,tape(89),RootSearch(n))
        h,info=hard(n,T,R,-7,cuts,tape(33),RootSearch(n))
        if weights:
            assert st['branch']==info['branch']=='direct'
            assert z==graded(p,T,a,tree(1,sample),tape(89))
            expect=F(sum(v for w,v in weights.items() if F((-7*w)%p,p)<F(1,2)),sum(weights.values()))
            assert h==label((expect,),tape(33),0)
            counts['positive']+=1
        else:
            assert z is None and h is None and st['branch']==info['branch']=='empty'
            assert soft(n,T,R,0,sample,tape(89),RootSearch(n))[0] is None
            assert hard(n,T,R,-7,(),tape(33),RootSearch(n))[0] is None
            counts['empty']+=1
            counts['empty_zero_depth_or_cuts']+=2
    return counts


def terminal():
    p,n,T,R=53,53*61,2,1
    a=R*pow(n,-1,T)%T
    rule=lambda path:(5,False)
    out,soft_info=soft(n,T,R,1,rule,tape(91),RootSearch(n))
    assert out==graded(p,T,a,tree(1,rule),tape(91))
    out,hard_info=hard(n,T,R,5,(F(1,2),),tape(159),RootSearch(n))
    assert out==label([exact_cut(p,T,a,5,F(1,2))],tape(159),0)
    assert soft_info['branch']==hard_info['branch']=='terminal'
    assert soft_info['height']>1 and hard_info['height']>1
    return dict(soft=soft_info,hard=hard_info)


if __name__=='__main__':
    print(json.dumps(dict(small=small(),large=large(),direct_range=interface(),terminal=terminal()),indent=2))
