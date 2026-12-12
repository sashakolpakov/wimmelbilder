from collections import Counter
from itertools import combinations, product
from math import gcd, prod
import json
from flint import fmpz_poly, fmpz_mod_poly_ctx
from check import prime

LEVELS = (4, 5, 7, 8, 9, 10, 12, 16)
TARGETS = (0, 1, -1)

def mobius(n):
    count = 0
    for p in range(2,n+1):
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            count += 1
    return (-1)**count

def ramanujan(m, j):
    return sum(d * mobius(m // d) for d in range(1,m+1) if gcd(m,j) % d == 0)

def public_scalar(n, m):
    ring = fmpz_mod_poly_ctx(n)
    modulus = ring(fmpz_poly.cyclotomic(m).coeffs())
    value = pow(1 + ring.gen(), n, modulus)
    return sum(int(a) * ramanujan(m,i) for i,a in enumerate(value.coeffs())) % n

def grade_native(p, q, m):
    ring = fmpz_mod_poly_ctx(p)
    z = ring.gen()
    modulus = ring(fmpz_poly.cyclotomic(m).coeffs())
    row = pow(1+z,q,modulus)
    diagonal = 0
    for index in range(modulus.degree()):
        diagonal += int(row[index])
        row = row * z % modulus
    return diagonal % p

def frontier(x):
    primes = [p for p in range(x,2*x) if prime(p)]
    totals = Counter()
    n_inputs = union = two_pairs = 0
    rows = []
    for p,q in combinations(primes,2):
        n_inputs += 1
        n = p*q
        hits = []
        for m in LEVELS:
            trace = public_scalar(n,m)
            assert trace % p == grade_native(p,q,m)
            assert trace % q == grade_native(q,p,m)
            for target in TARGETS:
                g = gcd(n,trace-target)
                outcome = 'proper' if 1<g<n else ('total' if g==n else 'unit')
                totals[f'{m}/{target}/{outcome}'] += 1
                if 1<g<n:
                    hits.append([m,target,g])
        if hits:
            rows.append([n,hits])
            union+=1
            two_pairs += any(m in (5,8,10,12) and b==0 for m,b,_ in hits)
    return dict(inputs=n_inputs, union=union, four_conjugates_zero_union=two_pairs,
                counts=totals, successful_records=rows)

def lemma():
    counts=Counter()
    for p in (17,31):
        generator = next(g for g in range(1,p) if len({pow(g,i,p) for i in range(p-1)})==p-1)
        for s in (2,3,4):
            for indices in combinations((0,1,2,4),s):
                bases = [pow(generator,i,p) for i in indices]
                minimum = min((p-1)//gcd(i-j,p-1) for i,j in combinations(indices,2))
                left,right=-2,2*p+3
                length=right-left
                for coeffs in product((1,-1),repeat=s):
                    zeros={t for t in range(left,right) if not sum(c*pow(a,t,p) for c,a in zip(coeffs,bases))%p}
                    width=min(minimum,length)
                    occupancy=[sum(t+h in zeros for h in range(width)) for t in range(left-width+1,right)]
                    assert sum(occupancy)==width*len(zeros)
                    assert sum(occupancy)**2<=len(occupancy)*sum(v*v for v in occupancy)
                    counts['Cauchy checks']+=1
                    for h in range(1,minimum):
                        new=[(c*(pow(a,h,p)-pow(bases[0],h,p)))%p for c,a in zip(coeffs,bases)]
                        assert new[0]==0 and all(new[1:])
                        counts['shift checks']+=1
                        for t in zeros:
                            if t+h in zeros:
                                assert not sum(c*pow(a,t,p) for c,a in zip(new,bases))%p
                                counts['zero pair inclusions']+=1
    return counts

if __name__=='__main__':
    print(json.dumps(dict(bands={x:frontier(x) for x in (128,256)},lemma=lemma()),indent=2,sort_keys=True))
