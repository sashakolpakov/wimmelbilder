"""Exact finite reference. The published fast primitives are replaced by elementary ones."""
from math import gcd, isqrt


def ceildiv(a, b):
    return -(-a // b)


def ceil_root_ratio(n, d, power):
    if n <= d:
        return 1
    high = 1
    while d * high**power < n:
        high *= 2
    low = high//2
    while low+1 < high:
        mid = (low+high)//2
        if d*mid**power >= n:
            high = mid
        else:
            low = mid
    return high


def prime(n):
    return n >= 2 and all(n % k for k in range(2,isqrt(n)+1))


def strip_small(n, bound):
    result = []
    for k in range(2,bound+1):
        if n % k:
            continue
        a = 0
        while n % k == 0:
            n //= k
            a += 1
        result.append((k,a))
    known = [1]
    for k,a in result:
        known = [v*k**j for v in known for j in range(a+1)]
    return known,n


def dot(x,y):
    return x[0]*y[0] + x[1]*y[1]


def tangent(r, s, m):
    # Integer image of (a,b) -> (r a, m(s^2 b-r a)).
    x, y = (r,-m*r),(0,m*s*s)
    while True:
        if dot(y,y) < dot(x,x):
            x,y = y,x
        inner = dot(x,y)
        norm = dot(x,x)
        if 2*abs(inner) <= norm:
            break
        quotient = (2*inner+norm)//(2*norm)
        y = (y[0]-quotient*x[0],y[1]-quotient*x[1])
    a = x[0]//r
    b = (x[1]//m+x[0])//(s*s)
    assert (r*a,m*(s*s*b-r*a)) == x and (a or b)
    return a,b


def full_match(r,a,b,total):
    if b == 0:
        candidates = [a*r//total] if total and a*r % total == 0 else []
    else:
        disc = total*total - 4*a*b*r
        if disc < 0 or isqrt(disc)**2 != disc:
            return None
        candidates = [num//(2*b) for num in (total-isqrt(disc),total+isqrt(disc))
                      if num % (2*b) == 0]
    return next((x for x in candidates if 1<x<r and r%x==0),None)


def residual_product(r,baby,giants,stats):
    value = 1
    for v in giants:
        assert v != baby
        value = value*(baby-v)%r
    g = gcd(value,r)
    if g == 1:
        return None
    if g < r:
        stats['product_proper'] += 1
        return g
    stats['product_saturated'] += 1
    for v in giants:
        factor = gcd(baby-v,r)
        if 1 < factor < r:
            return factor
    raise AssertionError('saturation without a proper individual gcd')


def with_base(r,lo,hi,m,base,stats):
    """Return ('split',factor), ('empty',None) or ('short',None)."""
    radius = ceil_root_ratio(16*r,m**3,2)
    babies = {}
    z = 1
    for i in range(2*radius+2):
        if i:
            g = gcd(z-1,r)
            if 1<g<r:
                stats['local_order_split'] += 1
                return 'split',g
            if g == r:
                return 'short',None
        if i <= 2*radius:
            babies[z] = i
        z = z*base % r
    giants = []
    s = lo
    while s<=hi:
        a,b = tangent(r,s,m)
        origin = a*r//s+b*s-radius
        v = pow(base,a*r+b-origin,r)
        if v in babies:
            stats['full_matches'] += 1
            factor = full_match(r,a,b,origin+babies[v])
            if factor is not None:
                stats['full_extracted'] += 1
                return 'split',factor
            stats['full_discarded'] += 1
        else:
            giants.append(v)
        s = ceildiv((m+1)*s,m)
    for baby in babies:
        factor = residual_product(r,baby,giants,stats)
        if factor is not None:
            return 'split',factor
    stats['certified_empty'] += 1
    return 'empty',None


def split_or_certify(r,lo,hi,m,stats):
    # Finite slow base discovery in place of the cited high-order algorithm.
    for base in range(2,r):
        g = gcd(base,r)
        if g>1:
            stats['base_gcd'] += 1
            return g
        status,answer = with_base(r,lo,hi,m,base,stats)
        if status != 'short':
            return answer
    raise AssertionError('composite residual yielded no splitting or high-order base')


def prime_interval(r,lo,hi,stats):
    lo,hi = max(2,lo), min(hi,r)
    if lo>hi:
        return []
    if lo==hi:
        return [lo] if r%lo==0 and prime(lo) else []
    if prime(r):
        return [r] if lo<=r<=hi else []
    # For this node use its own nonempty relative width.
    m = min(r,ceil_root_ratio(r*lo*lo,(hi-lo)**2,5))
    g = split_or_certify(r,lo,hi,m,stats)
    if g is None:
        return []
    return sorted(set(prime_interval(g,lo,hi,stats)+prime_interval(r//g,lo,hi,stats)))


def interval_divisors(n,lo,hi,stats):
    if lo>hi:
        return []
    if not (1<=lo<=hi<=n):
        raise ValueError('endpoints out of range')
    if lo==hi:
        return [lo] if n%lo==0 else []
    gs,r = strip_small(n,isqrt(hi))
    result = []
    for g in gs:
        if lo<=g<=hi:
            result.append(g)
        result.extend(g*p for p in prime_interval(r,ceildiv(lo,g),hi//g,stats))
    assert len(set(result))==len(result)
    return sorted(result)
