"""Exact finite angular reports on one integer from the native divisor gap."""
from bisect import bisect_right
from fractions import Fraction
from math import ceil, gcd, isqrt
from random import SystemRandom

from flint import fmpz


def floor_sum(size, modulus, slope, offset):
    """Sum floor((slope*i+offset)/modulus), 0 <= i < size."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += size*(size-1)//2 * quotient
        quotient, offset = divmod(offset, modulus)
        total += size*quotient
        top = slope*size + offset
        if top < modulus:
            return total
        size, offset = divmod(top, modulus)
        modulus, slope = slope, modulus


def below(n, a, start, end, boundary):
    size = end-start
    b = a*start
    return floor_sum(size,n,a,b)-floor_sum(size,n,a,b-boundary)


def rectangle(n, a, start, end, low, high):
    return below(n,a,start,end,high)-below(n,a,start,end,low)


def guard(n, a):
    top = (n-1)//2
    unit = 1 << top.bit_length()
    score = 0
    k = 1
    while k <= top:
        end = min(2*k,top+1)
        r = 1
        while r <= top:
            stop = min(2*r,top+1)
            count = (rectangle(n,a,k,end,r,stop)
                     + rectangle(n,a,k,end,n-stop+1,n-r+1))
            score += count * (unit//k)*(unit//r)
            r *= 2
        k *= 2
    return Fraction(2*n*score,unit*unit)


def baseline(n, a, cuts):
    g = gcd(a,n)
    return [Fraction((c+g-1)//g,n//g) for c in cuts[1:-1]]


def sample_cell(n, a, t, cuts, rng):
    base = baseline(n,a,cuts)
    if not base:
        return 0
    bound = guard(n,a)
    bits, size = 0, 1
    while True:
        bits = 2*bits + rng.getrandbits(1)
        size *= 2
        lo,hi = Fraction(bits,size),Fraction(bits+1,size)
        distance = min(max(lo-c,c-hi,0) for c in base)
        if distance >= hi-lo:
            break
    if not bound:
        return bisect_right(base,lo)
    radius = min(n,ceil(2*bound/distance))
    left = next((x for x in range(t,max(1,t-radius)-1,-1) if n%x==0),None)
    right = next((x for x in range(t+1,min(n,t+radius)+1) if n%x==0),None)
    if left is None or right is None:
        return bisect_right(base,lo)
    true = [Fraction(below(n,a,left,right,c),right-left) for c in cuts[1:-1]]
    while bisect_right(true,lo) != bisect_right(true,hi):
        bits = 2*bits + rng.getrandbits(1)
        size *= 2
        lo,hi = Fraction(bits,size),Fraction(bits+1,size)
    return bisect_right(true,lo)


def make_partition(n, reports):
    edges = {e%n for _,start,length in reports if 0 < length < n
             for e in (start,start+length)}
    cuts = {0,n}
    for e in edges:
        cuts.update([e,(e+1)%n])
        step = 1
        while step < n:
            cuts.update([(e+step)%n,(e-step+1)%n])
            step *= 2
    return sorted(cuts), sorted(edges)


def cell_distance(n, low, high, edges):
    if not edges:
        return n
    def cyclic(x,y):
        return min((x-y)%n,(y-x)%n)
    return min(0 if low <= e < high else min(cyclic(low,e),cyclic(high-1,e))
               for e in edges)


def complete_through(n, bound):
    remainder = n
    factors = []
    for k in range(2,min(bound,isqrt(n))+1):
        if remainder%k == 0:
            factors.append(k)
            while remainder%k == 0:
                remainder //= k
        if remainder == 1:
            return factors
    if remainder==1:
        return factors
    if fmpz(remainder).is_prime():
        return factors+[remainder]
    return None


def reciprocal_bracket(n,t,bound,primes):
    divs = [d for d in range(1,min(n,bound)+1) if n%d==0]
    next_div = min((d*p for d in divs for p in primes
                    if d*p>bound and n%(d*p)==0),default=None)
    choices = divs+([next_div] if next_div is not None else [])
    above = [s for s in choices if s*t>=n]
    if not above:
        return None
    s = max(s for s in choices if s*t<n)
    return n//min(above), n//s


def resolve(n,t,h,distance):
    """Return exact gap, or certify shifts smaller than the cell margin."""
    if h==0:
        return None
    target = n if distance==0 else min(n,(2*h*n+distance-1)//distance)
    bound = 1
    while True:
        primes = complete_through(n,bound)
        if primes is not None:
            pair = reciprocal_bracket(n,t,bound,primes)
            if pair is not None:
                return pair
        if bound==target:
            return None
        bound=min(2*bound,target)


def in_arcs(n, y, reports, x=0):
    return tuple(int((y+shift*x-start)%n < width)
                 for shift,start,width in reports)


def rank_x(n,a,left,right,low,high,rank):
    lo,hi=left,right-1
    while lo<hi:
        mid=(lo+hi)//2
        if rectangle(n,a,left,mid+1,low,high)>rank:
            hi=mid
        else:
            lo=mid+1
    return lo


def reports_on_lower_gap(n,t,reports,rng=None):
    """Return uniform multiplier and all circular arc memberships on one gap site."""
    if n<3 or n%2==0 or not (1<=t<=isqrt(n)):
        raise ValueError('expected odd modulus at least 3 and a lower address')
    if any(not 0<=width<=n for _,_,width in reports):
        raise ValueError('circle widths must be between zero and the modulus')
    if rng is None:
        rng=SystemRandom()
    a=rng.randrange(n)
    cuts,edges=make_partition(n,reports)
    cell=sample_cell(n,a,t,cuts,rng)
    low,high=cuts[cell:cell+2]
    # Primes and prime squares have explicit native gaps at all addresses.
    s=isqrt(n)
    if fmpz(n).is_prime():
        pair=(1,n)
    elif s*s==n and fmpz(s).is_prime():
        pair=(1,s) if t<s else (s,n)
    else:
        pair=resolve(n,t,max((abs(v) for v,_,_ in reports),default=0),
                     cell_distance(n,low,high,edges))
    if pair is None:
        return a,in_arcs(n,low,reports)
    left,right=pair
    mass=rectangle(n,a,left,right,low,high)
    x=rank_x(n,a,left,right,low,high,rng.randrange(mass))
    return a,in_arcs(n,a*x,reports,x)


def sample_at_upper_address(n,t,rng=None):
    """Return the hidden integer itself, using O((1+n/t) polylog(n)) expected work."""
    if not 1<=t<n:
        raise ValueError('address out of range')
    if rng is None:
        rng=SystemRandom()
    cap=(n+t-1)//t
    small=[u for u in range(1,min(n,2*cap)+1) if n%u==0]
    e=n//max(u for u in small if u*t<n)
    above=[u for u in small if u*t>=n]
    if above:
        return rng.randrange(n//min(above),e)
    while True:
        x=rng.randrange(e)
        if x and (x>=t or not any(n%u==0 for u in range(cap,(n-1)//x+1))):
            return x
