"""Independent exact integer validation. Requires python-flint with fmpz.is_prime."""
from bisect import bisect_right
from math import comb, isqrt, prod
import json
from flint import fmpz


def pop_prefix(k, top, low, high):
    """Number of k-bit integers in [0,top] with low..high ones."""
    if top<0 or high<low:
        return 0
    ones=0
    acc=0
    for j in reversed(range(k)):
        if top & (1<<j):
            acc+=sum(comb(j,d) for d in range(max(0,low-ones),min(j,high-ones)+1))
            ones+=1
    return acc+int(low<=ones<=high)


def fixtures(k):
    t=8*k+10
    B=3**t
    W=B//(512*k*(1<<k))
    primes=[]
    for i in range(1,k+1):
        y=4*B**(2**i)
        u=y
        for _ in range(i):
            u=isqrt(u)
        assert u**(2**i)<=y<(u+1)**(2**i)
        first=u+int(u**(2**i)<y)
        p=first
        while not fmpz(p).is_prime():
            p+=1
        assert p-u<=W and p not in primes and p%3
        primes.append(p)
    for i,p in enumerate(primes):
        # p/B > product of later P_j/B.
        later=primes[i+1:]
        assert p*B**len(later)>B*prod(later)
    # Exact rational comparisons; numerical logarithms are unnecessary.
    subsets=[prod(p for i,p in enumerate(primes) if z&(1<<(k-i-1))) for z in range(1<<k)]
    pops=[z.bit_count() for z in range(1<<k)]
    scales=[B**h for h in pops]
    for z in range(1,1<<k):
        assert subsets[z]*scales[z-1]>subsets[z-1]*scales[z]
    data=[]
    for S in [1,7,43]:
        E=S+t*k
        K=3**E*prod(primes)
        powers=[3**a for a in range(E+t*k+1)]
        brute=sorted(powers[a]*prod_subset for a in range(E+1) for prod_subset in subsets)
        assert len(brute)==len(set(brute)) and brute[-1]==K
        locations={0,K,K+1,isqrt(K)-1,isqrt(K),isqrt(K)+1,*primes}
        for j in range(17):
            d=brute[j*(len(brute)-1)//16]
            locations.update([d-1,d,d+1])
        layers=[]
        prefix_checks=0
        for layer in range(E+t*k+1):
            low=max(0,(layer-E+t-1)//t)
            high=min(k,layer//t)
            if low>high:
                continue
            accepted=[z for z,h in enumerate(pops) if 0<=layer-t*h<=E]
            assert accepted==[z for z,h in enumerate(pops) if low<=h<=high]
            actual=[powers[layer-t*pops[z]]*subsets[z] for z in accepted]
            assert actual==sorted(actual)
            for top in range(-1,1<<k):
                assert pop_prefix(k,top,low,high)==bisect_right(accepted,top)
                prefix_checks+=1
            layers.append((layer,low,high))
        for x in locations:
            ans=0
            for layer,low,high in layers:
                l,r=-1,1<<k
                while r-l>1:
                    mid=(r+l)//2
                    if powers[layer]*subsets[mid]<=x*scales[mid]:
                        l=mid
                    else:
                        r=mid
                ans+=pop_prefix(k,l,low,high)
            assert ans==bisect_right(brute,x)
        data.append(dict(S=S,divisors=len(brute),rank_thresholds=len(locations),
                         local_prefixes=prefix_checks,nonempty_layers=len(layers)))
    return dict(k=k,primes=list(map(str,primes)),checks=data)


print(json.dumps([fixtures(k) for k in (3,4,6)],sort_keys=True,indent=2))
