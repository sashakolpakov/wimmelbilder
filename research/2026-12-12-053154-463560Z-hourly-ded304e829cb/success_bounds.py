"""Unconditional, post-outcome bounds for a field with a successful public key."""
import json
import math
import sys
from functools import lru_cache
from pathlib import Path
from sympy import factorint, kronecker_symbol, primerange

root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root))
from original_verifier import compose, power

def odd(n):
    return n//(n & -n)

E=odd(math.lcm(*range(1,1001)))
prime_powers=[(p,max(p**e for e in range(1,11) if p**e<=1000)) for p in primerange(3,1001)]
assert math.prod(pp for p,pp in prime_powers)==E


def stripped_order(form,D):
    unit=(1,D%2,(D%2-D)//4)
    assert power(form,E,D,unit)==unit
    def recurse(f,fs):
        if f==unit:return 1
        if len(fs)==1:
            p,pp=fs[0];a=1
            while f!=unit:
                f=power(f,p,D,unit);a*=p
                assert a<=pp
            return a
        mid=len(fs)//2;left,right=fs[:mid],fs[mid:]
        l=power(f,math.prod(v for _,v in right),D,unit)
        r=power(f,math.prod(v for _,v in left),D,unit)
        return recurse(l,left)*recurse(r,right)
    m=recurse(form,prime_powers)
    assert E%m==0 and power(form,m,D,unit)==unit
    assert all(power(form,m//p,D,unit)!=unit for p in factorint(m))
    return int(m)


def majorant(Y,D):
    s=math.isqrt(Y)
    exact_tau=2*sum(Y//x for x in range(1,s+1))-s*s
    W=1;primes=[]
    for p in primerange(2,200):
        if kronecker_symbol(D,p)!=-1:continue
        if W*p>200_000:break
        primes.append(int(p));W*=p
    prefix=[0]
    for i in range(1,W+1):prefix.append(prefix[-1]+int(math.gcd(i,W)==1))
    def coprimes(x):
        quot,rem=divmod(x,W)
        return quot*prefix[-1]+prefix[rem]
    sifted=2*sum(coprimes(Y//x) for x in range(1,s+1) if math.gcd(x,W)==1)-coprimes(s)**2
    return exact_tau,sifted,primes


def examine(job):
    i,N,ell,D,draws=job
    assert all(a['relation'] for a in draws)
    orders=[stripped_order(tuple(d['key']),D) for d in draws]
    m=math.lcm(*orders)
    r=2 if D%2 else 3
    height=max(d['e'] for d in draws)
    two_lower=2**(r+max(0,height-1))
    Y=math.isqrt((-D)//3)
    plain,sieve,primes=majorant(Y,D)
    cap=sieve//(m*two_lower)
    assert cap>0
    # |Godd|=m*d with odd d. Worst-case image occurs for a cyclic group of this order.
    # Recover the minimum pass probability over all admissible d, no group class computation.
    worst=max((m*d)//math.gcd(m*d,E) for d in range(1,cap+1,2))
    return dict(index=i,N=N,helper=ell,D=D,orders=orders,m=m,genus_rank=r,height=height,
                two_lower=two_lower,Y=Y,tau_upper=plain,inert_primes=primes,norm_upper=sieve,
                raw_index=plain//(m*2**r),sieve_index=cap,exact_upper_on_image=worst)


if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    known={x['N']:x for x in json.loads((root/'original_data.json').read_bytes()) if x['arm']=='prime'}
    jobs=[]
    for row in json.loads((root/'primary/lock.json').read_bytes()):
        runs=json.loads((root/'primary'/row['name']).read_bytes())
        for j,f in enumerate(runs['fields']):
            if f['draw']['relation']:
                all_draws=known[runs['N']]['draws'] if j==0 else [f['draw']]
                jobs.append((row['index'],runs['N'],f['ell'],f['D'],all_draws))
    with ProcessPoolExecutor(max_workers=4) as workers:out=list(workers.map(examine,jobs))
    print(json.dumps(out,indent=2))
