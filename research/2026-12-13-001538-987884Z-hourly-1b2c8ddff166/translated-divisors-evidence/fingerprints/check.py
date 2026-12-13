import json
import math
import random

def jacobi(a, n):
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0

def f(t, a, n):
    return (t-a)*(t-a-1) % n

def anchor(t, n):
    return f(t, 0, n)*f(t, 1, n) % n

def bank(n, length, seed):
    rng = random.Random(seed)
    result = []
    while len(result)<length:
        t = rng.randrange(n)
        if math.gcd(anchor(t,n),n)==1:
            result.append(t)
    return result

def polynomial(t,c,n):
    return anchor(t,n)*f(t,c,n)*f(t,1-c,n) % n

def check_prime(p):
    legs = [jacobi(i,p) for i in range(p)]
    peak = 0
    best = 0
    for c in range(p):
        values = [legs[polynomial(t,c,p)] for t in range(3,p)]
        if c in (0,1):
            assert min(values)==1
        else:
            peak=max(peak,abs(sum(values)))
            best=max(best,values.count(1))
    assert peak**2 <= 49*p
    assert 3*best <= 2*(p-3)
    return dict(p=p,max_absolute_character_sum=peak,max_passing=best,shifts=p-3)

def check_composite(p,q,seed):
    n=p*q
    k=0
    while n*64*2**k>3**k:
        k+=1
    choices=bank(n,k,seed)
    lp=[jacobi(i,p) for i in range(p)]
    lq=[jacobi(i,q) for i in range(q)]
    survivors=list(range(n))
    expected={c for c in range(n) if c*(c-1)%n==0}
    counts=[]
    for t in choices:
        base=anchor(t,n)
        next_survivors=[]
        for c in survivors:
            value=base*f(t,c,n)*f(t,1-c,n)%n
            sign=jacobi(value,n)
            assert sign==lp[value%p]*lq[value%q]
            if sign==1:
                next_survivors.append(c)
        survivors=next_survivors
        counts.append(len(survivors))
    assert expected.issubset(survivors)
    return dict(n=n,seed=seed,k=k,shifts=choices,counts=counts,roots=sorted(expected),
                survivors=survivors,first_exact=next((i+1 for i,z in enumerate(counts) if z==len(expected)),None))

out=dict(local=[check_prime(p) for p in (521,523,541)],
         global_runs=[check_composite(p,q,s) for p,q in ((521,523),(523,541)) for s in (0,1,2)])
print(json.dumps(out,sort_keys=True,indent=1))
