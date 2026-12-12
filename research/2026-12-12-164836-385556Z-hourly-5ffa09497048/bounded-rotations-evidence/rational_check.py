from fractions import Fraction as F
from math import isqrt
from random import Random
from collections import Counter
import json

from golden_rows import adaptive_sample, adaptive_carrier

def main():
    stats=Counter()
    rng=Random(202612129)
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5)]:
        C=n*n
        q=n//p
        for v in range(C):
            c=adaptive_carrier(C,v); r=(c*v)%C
            assert 1<=c<=n and min(r,C-r)<=n
            stats['complete_address_checks']+=1
        m=n*C
        first=(0,m//5,m//2,m)
        second=(0,m//7,3*m//7,m)
        for v in (0,C//2,(C+2)//4,C-1,rng.randrange(C)):
            for t in range(8):
                k=(1,-1)[t%2]
                c,labels,(u,repaired,w)=adaptive_sample(n,C,k,v,first,second,rng=rng)
                if not repaired:
                    s=(p-1)//2
                    w=rng.randrange(s-1)-rng.randrange(s)
                y=(int(q*u)*p*C+(k*(p*v+2*w))%(p*C))%m
                y2=(y+n*c*(p*v+2*w))%m
                assert labels==tuple(sum(val>=d for d in cuts[1:-1]) for val,cuts in ((y,first),(y2,second)))
                stats['small_repaired' if repaired else 'small_clear']+=1
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    C=n*n;m=n*C
    cuts=(0,m//8,m//2,7*m//8,m)
    def stop():
        raise AssertionError('large instance opened an explicit native search')
    for j in range(32):
        v=rng.randrange(C)
        c,lab,(u,repaired,w)=adaptive_sample(n,C,1,v,cuts,cuts,rng=rng,on_repair=stop)
        assert not repaired and lab[0]==lab[1]
        stats['large_clear']+=1
    print(json.dumps(dict(sorted(stats.items())),indent=2,sort_keys=True))
if __name__=='__main__':
    main()
