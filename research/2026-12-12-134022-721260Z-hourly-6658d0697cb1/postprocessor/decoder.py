"""Reference native noisy-cutoff decoder. The finite backend scans integer candidates."""
from dataclasses import dataclass, field
from fractions import Fraction
from math import ceil, floor, gcd, isqrt, prod


def ceildiv(a, b):
    return -(-a // b)


def ceilroot(a):
    return 1 + isqrt(a-1) if a else 0


def multiplier_divisors(factors):
    divisors = [1]
    for prime, exponent in factors:
        divisors = [d * prime**v for d in divisors for v in range(exponent + 1)]
    return sorted(divisors)


@dataclass
class Decoding:
    # A witness is (smaller operand, larger operand, verified proper gcd).
    witnesses: set = field(default_factory=set)
    cutoff_interval: tuple = ()
    operand_interval: tuple = ()
    multiplier_intervals: int = 0
    lower_intervals: int = 0
    reflected_intervals: int = 0
    positions_scanned: int = 0


def decode(n, k_factorization, y, E, t):
    """Return every verified splitting pair compatible with the supplied noisy reading.

    The factorization argument is the supplied complete prime-power list of k.
    This reference implementation uses rational estimates and tolerances, and
    scans the reflected native intervals. It makes no primality or factoring call.
    """
    y, E = Fraction(y), Fraction(E)
    if n < 3 or n % 2 == 0 or E < 0 or t < 0:
        raise ValueError("require odd n >= 3 and nonnegative tolerance and cutoff")
    k = prod(p**a for p,a in k_factorization)
    w = n*k
    if w % 2 == 0 or isqrt(w)**2 == w:
        raise ValueError("require odd nonsquare native multiple")
    result = Decoding()
    low = max(ceil(y-E), ceilroot(w))
    high = min(floor(y+E), t)
    if low > high:
        return result
    result.cutoff_interval = (low,high)
    # j-sqrt(j²-w) decreases. The endpoints are exactly its ceil and floor.
    d_lo = high - isqrt(high*high-w)
    d_hi = low - ceilroot(low*low-w)
    result.operand_interval = (d_lo,d_hi)
    native_mid = isqrt(n)

    def scan(b, lower, upper, reflect):
        if lower > upper:
            return
        if reflect:
            result.reflected_intervals += 1
        else:
            result.lower_intervals += 1
        result.positions_scanned += upper-lower+1
        for r in range(lower, upper+1):
            if n % r:
                continue
            v = n//r if reflect else r
            d = b*v
            if not d_lo <= d <= d_hi or w%d:
                continue
            e = w//d
            j, parity = divmod(d+e,2)
            g = gcd(d,n)
            if (not parity and low <= j <= high and d < e
                    and 1 < g < n and n%g == 0):
                result.witnesses.add((d,e,g))

    for b in multiplier_divisors(k_factorization):
        v_lo = max(2,ceildiv(d_lo,b))
        v_hi = min(n-1,d_hi//b)
        if v_lo>v_hi:
            continue
        result.multiplier_intervals += 1
        scan(b,v_lo,min(v_hi,native_mid),False)
        upper_lo = max(v_lo,native_mid+1)
        if upper_lo<=v_hi:
            scan(b,ceildiv(n,v_hi),n//upper_lo,True)
    return result
