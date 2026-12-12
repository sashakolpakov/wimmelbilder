import json
from collections import Counter
from math import isqrt
from random import Random
from flint import acb, arb, ctx
from check import direct_joint
import harmonic_sampler as hs

def expected(n,p,m,a,b):
    den,sites=direct_joint(n,n//p)
    weights=Counter()
    for (x,y),number in sites.items():
        weights[(a*x+b*y)%m]+=number
    return sum((hs.root(m,t)*w for t,w in weights.items()),acb(0))/den

def main():
    ctx.prec=160
    rng=Random(20261212)
    totals=Counter()
    tape=[]
    class Tracer(hs.Ticket):
        def __init__(self,rng):
            super().__init__(rng)
            tape.append(self)
    hs.Ticket=Tracer
    def check_bit(bit,ref):
        if not tape:
            totals['public_degenerate']+=1
            return
        T=tape[-1]
        lo,hi=arb(T.prefix)/(1<<T.bits),arb(T.prefix+1)/(1<<T.bits)
        target=(1+ref)/2
        if bit:
            assert hi<=target.upper()+arb(2)**-128
        else:
            assert lo>=target.lower()-arb(2)**-128
        totals['ticket_prefix_verified']+=1
    for n in (25,35,49,55,77,125,175,245,343):
        p=hs.least_through(n,isqrt(n))
        for m in range(2,10):
            for a in range(m):
                for b in range(m):
                    actual=hs.mean_ball(n,m,a,b,p,145)
                    assert actual.overlaps(expected(n,p,m,a,b))
                    totals['known_prime_direct_ball_comparisons']+=1
        for m in (5,8,17,31):
            for i in range(24):
                tape.clear()
                component=('real','imag')[i%2]
                s,b,bit=hs.exposed_direction(n,m,lambda s:(3*s+i)%m,component,rng=rng)
                assert b==(3*s+i)%m
                check_bit(bit,getattr(expected(n,p,m,s-b,b),component))
                totals['exposed_full_draws']+=1
    for n in (35,77,143,221,323):
        p=hs.least_through(n,isqrt(n))
        for m in range(2,isqrt(n)+1):
            for component in ('real','imag'):
                for s,b in ((1,0),(m-1,m//3)):
                    a=s-b
                    tape.clear()
                    kind,bit=hs.fixed_direction(n,m,a,b,component,semiprime=True,rng=rng)
                    assert kind=='bit'
                    check_bit(bit,getattr(expected(n,p,m,a,b),component))
                    totals['fixed_semiprime_full_draws']+=1
                    kind,output=hs.fixed_direction(n,m,a,b,component,rng=rng)
                    if kind=='factor':
                        assert 1<output<n and n%output==0
                    totals['fixed_general_'+kind]+=1
    for n in (2,3,4,6,7,11,12,21):
        for m in (1,4,17):
            for component in ('real','imag'):
                s,b,bit=hs.exposed_direction(n,m,lambda s:s-2,component,rng=rng)
                assert 0<=s<m and 0<=b<m and bit in (0,1)
                totals['direct_edge_cases']+=1
    print(json.dumps(dict(totals),sort_keys=True,indent=2))

if __name__=='__main__':
    main()
