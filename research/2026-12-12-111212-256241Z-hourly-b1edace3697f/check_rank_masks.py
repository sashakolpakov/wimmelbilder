"""Exact enumeration for the shared-bit likelihood and low-count envelope."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
import json


def sub(word, container):
    return (word & container) == word


def xor_subset(columns, mask):
    v = 0
    for j, col in enumerate(columns):
        if mask & (1 << j):
            v ^= col
    return v


def has_split(base, n, exponent):
    while exponent % 2 == 0:
        if 1 < gcd(pow(base, exponent, n) - 1, n) < n:
            return True
        exponent //= 2
    return 1 < gcd(pow(base, exponent, n) - 1, n) < n


def rank_fixture(n, primes):
    d = len(primes)-1
    count = 1 << (d+1)
    units = [u for u in range(n) if gcd(u, n) == 1]
    masks = {}
    for u in units:
        masks[u] = sum(1 << j for j, p in enumerate(primes) if u % p == 1)
    rank_cases = Counter()
    controls = Counter()
    for cols in product(range(1 << d), repeat=len(primes)):
        kernel = [k for k in range(count) if xor_subset(cols, k) == 0]
        for c in range(count):
            row_sum = F(0)
            for word in range(1 << d):
                row_sum += prod(1 + (1-F(1, p))*(-1)**((col & word).bit_count())
                                for j, (p,col) in enumerate(zip(primes,cols)) if c & (1 << j))
            walsh = sum(prod(1-F(1,p) for j,p in enumerate(primes) if t & (1 << j))
                        for t in kernel if sub(t,c))
            assert row_sum == (1 << d)*walsh
            controls["walsh_cells"] += 1
        if len(kernel) != 2:
            continue
        support = kernel[1]
        rank_cases[support] += 1
        b = len(units) // prod(p-1 for j,p in enumerate(primes) if support & (1 << j))
        assert b == sum(sub(support,c) for c in masks.values())
        controls["partial_totients"] += 1
        if support != count-1:
            assert 2*sum(has_split(u,n,b) for u in units) >= len(units)
            controls["ladder_bases"] += len(units)
    assert len(set(rank_cases.values())) == 1
    assert sum(rank_cases.values())*2 >= (1 << d)**len(primes)
    return {"n":n, **controls}


def full_ring(n, primes, cols, d):
    support, = (v for v in range(1,1 << len(primes)) if xor_subset(cols,v) == 0)
    squares = [{i*i % p for i in range(1,p)} for p in primes]
    chi = [{i: (0 if i == 0 else (1 if i in sq else -1)) for i in range(p)}
           for p,sq in zip(primes,squares)]
    signs = [[(-1)**((col & bit).bit_count()) for col in cols] for bit in range(1 << d)]
    states = 0
    parents = 0
    for u in range(1,n):
        if gcd(u,n)!=1 or any(u%p!=1 for j,p in enumerate(primes) if support & (1<<j)):
            continue
        parents += 1
        centered = [0]*n
        for s in range(n):
            chi_s = [tab[s%p] for p,tab in zip(primes,chi)]
            first = prod(1+ch for ch in chi_s)
            expected = first*(1 + prod(ch for j,ch in enumerate(chi_s) if support & (1<<j)))
            for a in range(n):
                b = (s-u*u-a*u) % n
                w = (u**4+a*u*u+b) % n
                chi_w = [tab[w%p] for p,tab in zip(primes,chi)]
                direct = first*sum(prod(1+t*v for t,v in zip(pattern,chi_w)) for pattern in signs)
                assert direct == expected*(1 << d)
                centered[(s-1-a-b)%n] += direct
                states += 1
        divisor = gcd(u-1,n)
        assert centered[0] > 0
        assert all(v == (centered[0] if k % divisor == 0 else 0) for k,v in enumerate(centered))
    return {"n":n,"collision_parents":parents,"coefficients_with_shared_mask_checked":states}


def envelope(primes):
    """A correlated prior on three target words with two rows each."""
    words = [(2,(0,7)), (5,(3,3)), (3,(1,4))]
    actual, accepted = {}, {}
    h = 2
    for c in range(1 << len(primes)):
        native = prod(F(1,p-1) if c & (1 << j) else F(p-2,p-1)
                      for j,p in enumerate(primes))
        equal = native*prod((2-F(1,p))**h for j,p in enumerate(primes) if c & (1 << j))
        for i,(raw_weight,word) in enumerate(words):
            joint = native*raw_weight
            proposal = equal*raw_weight
            for j,p in enumerate(primes):
                if c & (1<<j):
                    minus = sum(bool(v & (1<<j)) for v in word)
                    joint *= (2-F(1,p))**(h-minus) * F(1,p)**minus
                    proposal *= F(1,2*p-1)**minus
            actual[c,i] = joint
            accepted[c,i] = proposal
    assert actual == accepted
    return len(actual)


if __name__=="__main__":
    print(json.dumps({"rank": [rank_fixture(n,p) for n,p in
                        [(15,(3,5)),(45,(3,5)),(105,(3,5,7)),(315,(3,5,7)),(385,(5,7,11))]],
                      "rings":[full_ring(45,(3,5),(0,1),1),
                               full_ring(105,(3,5,7),(1,1,2),2)],
                      "envelope_joint_cells":envelope((3,5,7))},indent=2))
