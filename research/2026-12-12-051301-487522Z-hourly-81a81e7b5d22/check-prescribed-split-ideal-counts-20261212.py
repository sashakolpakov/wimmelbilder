from math import gcd, isqrt
from collections import Counter
from fractions import Fraction

def factors(n):
    out = []
    for p in range(2, isqrt(n) + 1):
        if n % p:
            continue
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        out.append((p, e))
    if n > 1:
        out.append((n,1))
    return out

def root_count(c, m, b):
    out = 1
    for p, e in factors(m):
        if c % p == 0:
            if e > 1:
                return 0
        elif p == 2 or pow(-c, (p-1)//2, p) != 1:
            return 0
        elif b%p:
            out *= 2
    return out

anchors = cases = roots = 0
for N in [35,77,143,221,323,1457,1927,10403]:
    for s in [2,6]:
        c = s*N
        for b in range(1,min(45,isqrt(c))+1):
            if gcd(b,6*N) != 1:
                continue
            for T in range(b):
                if (T*T+c) % b:
                    continue
                anchors+=1
                for mask in range(4):
                    outer_roots = Counter()
                    inner_roots = Counter()
                    for m in range(1,isqrt(4*c//3)//b+1):
                        if (mask & 1 and gcd(b,m)>1) or (mask & 2 and gcd(N,m)>1):
                            continue
                        a=m*b
                        compatible_roots=[t for t in range(T,a,b) if (t*t+c) % a == 0]
                        assert len(compatible_roots)==root_count(c,m,b)
                        for t in compatible_roots:
                            beta=2*t if 2*t<=a else 2*t-2*a
                            C=(beta*beta+4*c)//(4*a)
                            assert gcd(a,gcd(beta,C))==1
                            if C<a or C==a and beta<0:
                                continue
                            outer_roots[a]+=1
                            if a<=isqrt(c):
                                assert C>a
                                inner_roots[a]+=1
                        cases+=1
                    assert sum(inner_roots.values())>=1
                    assert all(0<v<=outer_roots[a] for a,v in inner_roots.items())
                    roots+=sum(inner_roots.values())
print("matched",anchors,"anchors",cases,"cofactor counts",roots,"inner root occurrences across both filters")
