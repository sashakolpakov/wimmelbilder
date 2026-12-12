"""Enumerate the leading-square norm stratum in both quadratic orders, including conductors."""
import json
import math
from collections import Counter, defaultdict
from sympy import factorint
from original_verifier import canonical, compose
from public_zero_masks import root_of_product


def enumerate_forms(discriminant):
    for a in range(1, math.isqrt(-discriminant // 3) + 1):
        for b in range(1-a, a+1):
            c, rem = divmod(b*b-discriminant, 4*a)
            if not rem and math.gcd(a,b,c)==1 and canonical(a,b,c)==(a,b,c):
                yield a,b,c


def check(n, s):
    d = -4*s*n
    forms = list(enumerate_forms(d))
    counts = defaultdict(Counter)
    for half in forms:
        target = compose(half,half,d)
        t = math.isqrt(target[0])
        if t*t != target[0] or t**4 > n or math.gcd(t,6*n)!=1:
            continue
        a,b,c = half
        j = 0
        while math.gcd(a+b*j+c*j*j,n)!=1:
            j+=1
        half = (a+b*j+c*j*j, b+2*c*j, c)
        root = root_of_product(half,[target],d,n)
        sign = (root*pow(t,-1,n))%n
        counts[target][min(sign,n-sign)]+=1
    square_points = {
        f for f in forms if math.isqrt(f[0])**2==f[0] and f[0]**2<=n and math.gcd(f[0],6*n)==1
    }
    assert set(counts)==square_points
    w=len(factorint(n))
    kernel=2 if s==2 else 4
    for target,bins in counts.items():
        assert len(bins)==2**(w-1) and set(bins.values())=={kernel}
    expected = Counter()
    for t in range(1,math.isqrt(math.isqrt(n))+1):
        if math.gcd(t,6*n)>1:
            continue
        primes=list(factorint(t))
        if all(pow(-s*n,(p-1)//2,p)==1 for p in primes):
            expected[t]=2**len(primes)
    assert Counter(math.isqrt(f[0]) for f in square_points)==expected
    return dict(n=n,s=s,classes=len(forms),targets=len(square_points),
                sheets_per_target=2**(w-1),half_classes_per_sheet=kernel,
                checked_halves=sum(sum(c.values()) for c in counts.values()),
                leading_roots=sorted(expected))


ns=[35,175,385,715,13475,17875,21275,43225,85085,1001*1009]
print(json.dumps([check(n,s) for n in ns for s in (2,6)],indent=2))
