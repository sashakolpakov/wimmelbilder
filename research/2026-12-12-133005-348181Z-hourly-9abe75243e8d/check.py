"""Run deterministic integer checks for the dense-divisor certificate."""
from fractions import Fraction
from itertools import product, combinations
import json
from math import gcd, isqrt, lcm, prod


def divisors(factors):
    values = [1]
    for p, a in factors:
        values = [v * p**j for v in values for j in range(a + 1)]
    return sorted(values)


def factor(x):
    res = []
    f = 2
    while f * f <= x:
        a = 0
        while x % f == 0:
            x //= f
            a += 1
        if a:
            res.append((f, a))
        f += 1
    if x > 1:
        res.append((x, 1))
    return res


def prefix_ok(factors):
    prefix = 1
    for p, a in factors:
        if p > 3 * prefix:
            return False
        prefix *= p**a
    return True


def odd_floor(x):
    return x if x % 2 else x - 1


def check_pair(n, w, d, e):
    t = n // 2
    assert 99 * t*t // 100 <= w <= 99*t*t//100 + t*t//200
    assert w == d*e and isqrt(w)**2 != w
    assert d+e <= 2*t and max(d,e) < n
    assert 1 < gcd(d,n) < n and 1 < gcd(e,n) < n


def density_control():
    count = 0
    for v in range(1, 5001, 2):
        fac = factor(v)
        divs = divisors(fac)
        ok = all(b <= 3*a for a,b in zip(divs, divs[1:]))
        assert ok == prefix_ok(fac)
        count += ok
    return {"odd_candidates": 2500, "three_dense": count}


def coarse_control():
    front = lcm(*range(23,74,2))
    count = 0
    for v,p in product([3**18, 3**20*5, 3**21*7, 3**24*25], [100003,100019,100043]):
        k = front * v
        q = odd_floor(403*k//(100*p))
        n = p*q
        assert p<=q and prefix_ok(factor(v))
        d = max(d for d in divisors(factor(v)) if (24*d)**2*n <= p*p*k)
        # The midpoint of adjacent odd choices is even.
        floor_target = isqrt(p*p*k//(n*d*d))
        u = floor_target if floor_target%2 else floor_target+1
        assert 23<=u<=73 and front%u==0
        b = u*d
        check_pair(n,n*k,q*b,p*(k//b))
        assert (23*p)**2*k <= (24*b)**2*n <= (25*p)**2*k
        count += 1
    return {"J": front, "verified": count}


def fine_control():
    worst = Fraction(0)
    count = 0
    for j,v,mult in product(range(4,8),[3**18,3**21*7,3**24*25],[4,6,8]):
        pairs = [(2**i+1,2**i+3) for i in range(1,j+1)]
        H = prod(a*b for a,b in pairs)
        M = H*H
        k = M*v
        p = mult*H + 1
        q = odd_floor(403*k//(100*p))
        n = p*q
        assert p<=q and prefix_ok(factor(v))
        grid = {prod(local) for local in product(*[(a*a,a*b,b*b) for a,b in pairs])}
        def excess(b):
            return Fraction((q*b-p*(k//b))**2,4*n*k)
        b = min((u*d for d in divisors(factor(v)) for u in grid), key=excess)
        check_pair(n,n*k,q*b,p*(k//b))
        actual = excess(b)
        assert actual <= Fraction(1,4**(j-1))
        worst = max(worst, actual)
        count += 1
    return {"verified": count, "largest_square_excess": str(worst)}


def corridor_control():
    stats = {"inputs": 0, "native_odd_nonsquares": 0, "positive": 0, "witnesses": 0}
    for p,q in combinations([43,47,53,59,61,67,71,73,79,83],2):
        n = p*q
        t = n//2
        G = 1
        while G**3 < n*n:
            G += 1
        W, B = t*t-G*G, G*G//2
        assert t+G<n
        orient = {}
        d_min = t-G
        # Choose the orientation that places the larger native prime q on d.
        for d in range((d_min+q-1)//q*q,t+G+1,q):
            lo, hi = (W+d-1)//d, min((W+B)//d,2*t-d)
            for e in range((lo+p-1)//p*p,hi+1,p):
                if d%2 and e%2 and isqrt(d*e)**2 != d*e:
                    orient.setdefault(d*e,set()).add(tuple(sorted((d,e))))
        row_bound = (1+2*G//q)*(1+B//(d_min*p))
        assert sum(map(len,orient.values())) <= row_bound
        for w in range(((W+n-1)//n)*n,W+B+1,n):
            if w%2==0 or isqrt(w)**2==w:
                continue
            stats["native_odd_nonsquares"] += 1
            all_pairs = {(d,w//d) for d in range(1,isqrt(w)+1) if w%d==0 and d+w//d<=2*t}
            assert all_pairs==orient.get(w,set())
            assert all(x<n and y<n for x,y in all_pairs)
            stats["positive"] += bool(all_pairs)
            stats["witnesses"] += len(all_pairs)
        stats["inputs"]+=1
    return stats


if __name__ == "__main__":
    print(json.dumps({"density":density_control(),"coarse":coarse_control(),
                      "fine":fine_control(),"corridor":corridor_control()},indent=2,sort_keys=True))
