"""Exact signed sampling on a Cartesian box with simultaneous base-prime row margins."""
from fractions import Fraction as Q
from functools import lru_cache
from math import lcm, prod


def weighted(weights, rng):
    den = lcm(*(w.denominator for w in weights))
    counts = [int(den*w) for w in weights]
    target = rng.randrange(sum(counts))
    for index, count in enumerate(counts):
        if target < count:
            return index
        target -= count
    raise AssertionError("positive total required")


def prime(n):
    """Deterministic primality test for the finite program's n < 2^64 range."""
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    power, odd = 0, n-1
    while not odd & 1:
        power += 1
        odd //= 2
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, odd, n)
        if x in (1, n-1):
            continue
        for _ in range(power-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True


@lru_cache(maxsize=None)
def prime_power(n):
    if prime(n):
        return n
    for k in range(2, n.bit_length()):
        low, high = 2, 1 << ((n.bit_length()+k-1)//k)
        while low <= high:
            t = (low+high)//2
            value = t**k
            if value == n:
                if prime(t):
                    return t
                break
            if value < n:
                low = t+1
            else:
                high = t-1
    return None


class Ticket:
    def __init__(self, rng):
        self.rng = rng
        self.lo, self.scale = 0, 1

    def below(self, target):
        a,b = target.numerator, target.denominator
        while True:
            if (self.lo+1)*b <= self.scale*a:
                return True
            if self.lo*b >= self.scale*a:
                return False
            self.lo = 2*self.lo+self.rng.randrange(2)
            self.scale *= 2


def uniform_box(n, lengths, inside, rng):
    if inside:
        return tuple(rng.randrange(h) for h in lengths)
    survival = Q(1)
    weights = []
    for h in lengths:
        weights.append(survival*(1-Q(h,n)))
        survival *= Q(h,n)
    failed = weighted(weights, rng)
    return tuple(rng.randrange(h) if i < failed else
                 rng.randrange(h,n) if i == failed else rng.randrange(n)
                 for i,h in enumerate(lengths))


def row_levels(n, r, lengths):
    output = []
    for h in lengths:
        count, top = divmod(h,r)
        output.append([(Q(count+1,n//r), 0, top), (Q(count,n//r), top, r)])
    return output


def factor_value(value, which, i):
    if which is None or i<which:
        return value
    return 1-value if i==which else Q(1)


def row_terms(n, r, lengths, complement):
    """Positive product measures for row average squared; masses use normalized Haar."""
    levels = row_levels(n,r,lengths)
    indices = range(len(lengths)) if complement else (None,)
    terms = []
    for a in indices:
        for b in indices:
            marginals = []
            for i, levels_i in enumerate(levels):
                weights = [Q(stop-start,r)*factor_value(v,a,i)*factor_value(v,b,i)
                           for v,start,stop in levels_i]
                marginals.append(weights)
            mass = prod(sum(w) for w in marginals)
            if mass:
                terms.append((mass,marginals))
    return levels, terms


def row_value(n, r, lengths, x):
    return prod(Q(h//r + (t%r<h%r), n//r) for h,t in zip(lengths,x))


def geometry(n, primes, lengths, x):
    alpha = Q(prod(lengths), n**len(lengths))
    inside = all(t<h for t,h in zip(x,lengths))
    rows = [row_value(n,r,lengths,x) for r in primes]
    correction = int(inside)-sum(rows)+(len(primes)-1)*alpha
    return alpha, inside, rows, correction


def known(n, primes, lengths, last, rng):
    d,s = len(lengths),len(primes)
    alpha = Q(prod(lengths), n**d)
    variance = alpha*(1-alpha)
    dense = alpha>Q(1,2)
    beta = 1-alpha if dense else alpha
    layouts = [row_terms(n,r,lengths,dense) for r in primes]
    row_masses = [sum(t[0] for t in terms) for _,terms in layouts]
    energy = beta-sum(row_masses)+(s-1)*beta**2
    assert energy > 0
    masses = [beta]+row_masses+[(s-1)**2*beta**2]
    tries = 0
    while True:
        tries += 1
        component = weighted(masses, rng)
        if component == 0:
            x = uniform_box(n,lengths,not dense,rng)
        elif component==s+1:
            x = tuple(rng.randrange(n) for _ in lengths)
        else:
            r = primes[component-1]
            levels, terms = layouts[component-1]
            _,marginals = terms[weighted([z[0] for z in terms],rng)]
            coordinates = []
            for segments, weights in zip(levels,marginals):
                _,start,stop = segments[weighted(weights,rng)]
                coordinates.append(rng.randrange(start,stop)+r*rng.randrange(n//r))
            x = tuple(coordinates)
        _,inside,rows,amplitude = geometry(n,primes,lengths,x)
        baseline = int(inside)-alpha
        lower = max(Q(0),abs(baseline)-Q(2*d,last)) if last else Q(0)
        terms2 = [(1-y if dense else y)**2 for y in rows]
        envelope = (s+2)*(int(inside != dense)+sum(terms2)+(s-1)**2*beta**2)
        target = (amplitude**2-energy*lower**2/variance)/envelope
        assert 0 <= target <= 1
        if rng.randrange(target.denominator)<target.numerator:
            return x, int(amplitude>0)-int(amplitude<0), tries


def draw(n, lengths, rng):
    """Integer box in public coordinates, odd composite n < 2^64."""
    assert n%2==1 and 1<n<2**64 and not prime(n) and lengths
    assert all(1<=h<=n for h in lengths) and any(h<n for h in lengths)
    alpha = Q(prod(lengths), n**len(lengths))
    inside = rng.randrange(alpha.denominator)>=alpha.numerator
    x = uniform_box(n,lengths,inside,rng)
    baseline = int(inside)-alpha
    ticket = Ticket(rng)
    known_primes = []
    cofactor, last, radius = n, 0, 2
    while True:
        for r in range(max(2,last+1),radius+1):
            if cofactor%r==0:
                known_primes.append(r)
                while cofactor%r==0:
                    cofactor//=r
        final_prime = prime_power(cofactor) if cofactor>1 else None
        if cofactor==1 or final_prime is not None:
            if final_prime is not None:
                known_primes.append(final_prime)
            y, sign, tries = known(n,known_primes,lengths,last,rng)
            return y, sign, ("residual",len(known_primes),tries,last)
        lower = max(Q(0),abs(baseline)-Q(2*len(lengths),radius))
        if ticket.below((lower/baseline)**2):
            return x, int(baseline>0)-int(baseline<0), ("clear",len(known_primes),0,radius)
        last,radius=radius,2*radius
