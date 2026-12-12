"""Exact CRT clocks versus independently enumerated first-hit coupling."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import json


def bases(n):
    return tuple(p for p in range(2,n+1) if n%p==0 and all(p%i for i in range(2,p)))


def flag(value,primes):
    return sum(1<<i for i,p in enumerate(primes) if value%p==0)


def increment_masks(n,primes,units):
    counts=Counter()
    for u,v in product(units,range(n)):
        fast=flag(u-1,primes)
        slow=fast & ~flag(v,primes)
        counts[fast,slow]+=1
    return counts


def raw_history(steps,h):
    # Keep capped first times (h+1 for a miss) via the complete bitmask histories.
    hist={((),()):1}
    for _ in range(h):
        after=Counter()
        for (a,b),m in hist.items():
            for (i,j),k in steps.items():
                after[a+((a[-1] if a else 0)|i,),b+((b[-1] if b else 0)|j,)]+=m*k
        hist=after
    return hist


def capped(rate,h):
    return [(t,rate*(1-rate)**(t-1)) for t in range(1,h+1)]+[(h+1,(1-rate)**h)]


def local_times(p,h):
    f,s=F(1,p-1),F(1,p)
    out=Counter()
    for a,v in capped(f,h):
        out[a,a]+=v*(1-s)
        for b,w in capped(s,h):
            out[a,min(h+1,a+b)]+=v*s*w
    return list(out.items())


def coupled_hist(primes,h):
    out=Counter()
    for atoms in product(*(local_times(p,h) for p in primes)):
        times=[ab for ab,_ in atoms]
        mass=prod(w for _,w in atoms)
        fast=tuple(sum(1<<k for k,(a,b) in enumerate(times) if a<=t) for t in range(1,h+1))
        slow=tuple(sum(1<<k for k,(a,b) in enumerate(times) if b<=t) for t in range(1,h+1))
        out[fast,slow]+=mass
    return out


def kernel_sizes(primes,tags):
    cols=[sum((pow(g,(p-1)//2,p)!=1)<<j for j,g in enumerate(tags)) for p in primes]
    def size(mask):
        cnt=0
        for selected in range(1<<len(primes)):
            if selected & ~mask:
                continue
            x=0
            for j,c in enumerate(cols):
                if selected>>j & 1:
                    x ^= c
            cnt+=(x==0)
        return cnt
    return [size(x) for x in range(1<<len(primes))]


def run():
    result=Counter()
    h=4
    for n in (15,45,105):
        ps=bases(n)
        units=[x for x in range(n) if gcd(x,n)==1]
        one=increment_masks(n,ps,units)
        histories=raw_history(one,h)
        total=sum(one.values())**h
        direct={ab:F(w,total) for ab,w in histories.items()}
        coupled=coupled_hist(ps,h)
        assert direct==coupled
        result['unit_residue_pairs']+=sum(one.values())
        result['joint_mask_histories']+=len(direct)
        for is_slow,draws in ((False,[u-1 for u in units]),(True,range(n))):
            counts=Counter(flag(v,ps) for v in draws)
            want=raw_history({(i,i):w for i,w in counts.items()},h)
            got=Counter()
            for ab,q in coupled.items():
                got[ab[int(is_slow)]]+=q
            assert got=={a:F(w,len(draws)**h) for (a,_),w in want.items()}
            result['direct_marginal_histories']+=len(got)
        for tags in ((),(2,),tuple(x for x in units if x>1 and x%2)[:2]):
            sizes=kernel_sizes(ps,tags)
            def signals(law):
                out=Counter()
                for (a,b),w in law.items():
                    out[tuple(sizes[i]-sizes[j] for i,j in zip(a,b))]+=w
                return out
            left,right=signals(direct),signals(coupled)
            assert left==right
            result['nonlinear_joint_histories']+=len(left)
    for p in (3,5,7,11):
        fast,slow=F(1,p-1),F(1,p)
        v=(1-slow)**(p-1)-(1-fast)**(p-1)
        assert F(1,3*p)<=v<=slow
        # Sum geometric series and their first derivatives.
        area=1/slow-1/fast
        linear=(1-slow)/slow**2-(1-fast)/fast**2
        assert area==1 and linear==2*(p-1)
        area2=slow*(2-slow)/slow**2
        assert area2-area**2==2*p-2
        for t in range(25):
            via=sum(slow*(1-fast)**(k-1)*fast*(1-slow)**(t-k) for k in range(1,t+1))
            assert via==(1-slow)**t-(1-fast)**t
            result['single_clock_date_checks']+=1
    return dict(sorted(result.items()))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
