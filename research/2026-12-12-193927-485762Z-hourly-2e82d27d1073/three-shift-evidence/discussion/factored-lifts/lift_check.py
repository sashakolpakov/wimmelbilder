from collections import Counter
from math import gcd, isqrt, prod
import json


def factors(x):
    result=[]
    for d in range(2,isqrt(x)+1):
        while x%d==0:
            x//=d
            result.append(d)
    if x>1:
        result.append(x)
    return result


def check(n):
    units=[z for z in range(1,n) if gcd(z,n)==1]
    primes=[z for z in range(n,2*n) if factors(z)==[z]]
    bases=set(factors(n))
    count=0
    for x in units:
        visits=Counter()
        products=set()
        for u in units:
            v=n+(x*pow(u,-1,n))%n
            if v not in primes:
                continue
            product=u*v
            fs=factors(u)+[v]
            assert prod(fs)==product and factors(product)==fs and sum(z>=n for z in fs)==1
            assert product%n==x and product not in products
            assert all(pow(product,(p-1)//2,p)==pow(x,(p-1)//2,p) for p in bases)
            visits[v]+=1
            products.add(product)
        assert set(visits)==set(primes) and set(visits.values())=={1}
        count+=len(products)
    return dict(n=n,units=len(units),primes=len(primes),accepted_products=count)


print(json.dumps([check(n) for n in (15,45,77,143,221)],sort_keys=True,indent=2))
