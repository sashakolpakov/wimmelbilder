from collections import Counter
from fractions import Fraction as F
from math import gcd, prod
from sympy import Poly, symbols
import json


def height(n):
    return (2*n - 1).bit_length()


def fill(n, h):
    low = 1 << (h - 2)
    power = 3
    while True:
        for candidate, kind in ((power, "three"), (5*(power//3), "three-five")):
            if n*candidate > low:
                return candidate, kind
        power *= 3


def local(p, h):
    delta = F(2*p - 1, p*p)
    return 1 - (p-2)*(1-delta)/(F(2*p-1, p)**h+p-2)


def correction(f, h):
    return prod(local(q, h) for q in (3,5) if f % q == 0)


def correction_test():
    count = 0
    largest = F(0)
    for fs in ((7,7), (7,11), (11,13), (7,7,11), (7,11,13)):
        n = prod(fs)
        for offset in (8,9,20,21):
            h = height(n) + offset
            f,_ = fill(n,h)
            m = n*f
            known = correction(f,h)
            origins = prod(local(p,h) for p in set(fs))
            padded = prod(local(p,h) for p in set(fs)|{q for q in (3,5) if f%q == 0})
            assert padded/known == origins and known >= F(5,9)*F(9,25)
            for sign in (-1,1):
                recovered = (padded + F(sign,m*m))/known
                err = 2**h*abs(origins-recovered)
                assert err <= 16*F(1,2**h)/known
                largest = max(largest,err)
                count += 1
    return dict(cases=count, max_scaled_error=float(largest))


def boundary(fs):
    n = prod(fs)
    L = height(n)
    values = []
    for h,sign in ((2*L,-1),(3*L,1)):
        f,_ = fill(n,h)
        m = n*f
        known = correction(f,h)
        exact = prod(local(p,h) for p in set(fs))
        perturbed = known*exact + F(sign,8*m)
        values.append(2**h*(1-perturbed/known))
    count = round(2*(values[1]-values[0])/L)
    middle = round(values[0] - (L-4)*count)
    assert count == len(set(fs))
    assert abs(middle-sum(set(fs))) <= 10
    X = symbols("X")
    for total in range(2,L+1):
        for e in range(1,total):
            for offset in range(-10,11):
                s = middle+offset
                for x in Poly(X**e*(s-X)**(total-e)-n,X).ground_roots():
                    if not x.is_Integer or x <= 1 or s-x <= 1:
                        continue
                    if int(x)**e*(s-int(x))**(total-e) == n:
                        recovered = sorted([int(x),s-int(x)])
                        assert recovered == sorted(set(fs))
                        return dict(n=n, heights=[2*L,3*L], count=count, sum_center=middle,
                                    sum_offset=offset, bases=recovered)
    raise AssertionError("factor search failed")


if __name__ == "__main__":
    coverage = Counter()
    for n in range(7,326,2):
        if gcd(n,15) != 1:
            continue
        for h in range(height(n)+4,height(n)+80):
            f,kind = fill(n,h)
            bound = 2**(h-2)
            grid = {3**j for j in range(1,h+1)} | {5*3**j for j in range(h)}
            smallest = min(g for g in grid if g*n > bound)
            assert f == smallest and height(n*f) == h
            coverage[kind] += 1
    assert len(coverage)==2
    print(json.dumps(dict(coverage=coverage, correction=correction_test(),
                          boundary=[boundary(fs) for fs in ((65537,65539),(65537,65537,65539))]),
                     indent=2,sort_keys=True))
