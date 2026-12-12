from collections import Counter
from math import gcd,isqrt
from random import Random
import json

from progression import sample


def main():
    stats=Counter()
    rng=Random(202612127)
    for n,p,m,t in [(25,5,7,3),(35,5,11,3),(49,7,23,3),(77,7,29,3),
                    (143,11,43,3),(221,13,47,5),(143,11,677,3)]:
        s=(p-1)//2
        q=n//p
        for a in range(t):
            count=(m-1-a)//t+1
            m0=t*count
            stats['smaller_ring' if m0<m else 'larger_ring']+=1
            direct=Counter()
            fibers=Counter()
            ref=Counter()
            for A in range(a,m,t):
                for i in range(s-1):
                    for j in range(s):
                        w=i-j
                        B=q*(A-2*w)%m
                        good=(i//t<(s-1)//t or j//t<s//t)
                        direct[good,B]+=1
                        Z=(A-2*w)%m0
                        if good:
                            fibers[Z]+=1
                            if p>2*t+3 and min(q*Z%m,m-q*Z%m)>2*n and Z<m:
                                assert B==q*Z%m
                                stats['public_seam_certificates']+=1
                        else:
                            ref[False,B]+=1
                        stats['original_tuples']+=1
            assert not fibers or (len(fibers)==m0 and len(set(fibers.values()))==1)
            for Z in range(m0):
                for i in range(s-1):
                    for j in range(s):
                        if i>=t*((s-1)//t) and j>=t*(s//t): continue
                        w=i-j
                        if (a-Z-2*w)%t: continue
                        A=(Z+2*w)%m0
                        assert A%m==A and A%t==a
                        B=q*(A-2*w)%m
                        ref[True,B]+=1
                        if A-2*w!=Z:
                            stats['artificial_seam_wraps']+=1
            assert direct==ref
            for it in range(48):
                y,branch=sample(n,m,t,a,rng=rng)
                assert direct[True,y]+direct[False,y]>0
                stats['small_'+branch]+=1
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    t=2**99+1
    m=2**521-1
    assert gcd(n,m)==1
    def stop(n):
        raise RuntimeError("large repair unexpectedly requested")
    for i in range(32):
        y,path=sample(n,m,t,t//3,rng=rng,least_factor=stop,lower=isqrt(n//2))
        assert 0<=y<m and path=='clear'
        stats['large_100bit_admissions_no_factor']+=1
    print(json.dumps(dict(sorted(stats.items())),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
