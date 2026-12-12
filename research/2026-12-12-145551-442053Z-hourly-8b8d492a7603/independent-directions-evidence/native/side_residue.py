"""Return X mod m and half-bin reports for the same hidden divisor-gap site."""
from fractions import Fraction
from math import isqrt
from shared_gap import UniformTicket, majorant, orbit_count


def all_roots(n, lo, hi, stats):
    from lattice import block_roots
    while lo <= hi:
        j = lo.bit_length() - 1
        end = min(hi, 2**(j+1)-1, lo + (1 << max(0, j*j//n.bit_length()-3)) - 1)
        stats["blocks"] += 1
        yield from block_roots(n, lo, end, j)
        lo = end + 1


def endpoints(n, t, radius, stats):
    if radius <= t//2:
        roots = all_roots(n, max(1,t-radius), min(n,t+radius), stats)
    else:
        stats["full"] += 1
        small = list(all_roots(n, 1, isqrt(n), stats))
        roots = small + [n//r for r in small]
    left, right = None, None
    for r in roots:
        if r <= t and (left is None or r > left):
            left = r
        if r > t and (right is None or r < right):
            right = r
    return (left, right) if left is not None and right is not None else None


def matching_sites(counter, p, a, m, c, bits, start, stop):
    # Compute over z in [start, stop), corresponding to x = c + m z.
    if stop <= start or not a:
        return max(0, stop-start)
    cut = (p+1)//2
    box = [(cut,p-1) if bit else (0,cut-1) for bit in bits]
    return orbit_count(counter, p, [m*i for i in a], (start,stop-1), box,
                       offsets=[(i*c)%p for i in a])


def exact_coin_count(counter, p, a, m, c, bits, d, e):
    return matching_sites(counter,p,a,m,c,bits,-((c-d)//m),-((c-e)//m))


def bits_at(p, a, x):
    return tuple(int(i*x%p >= (p+1)//2) for i in a)


def sample(counter, n, p, t, m, a, rng, stats=None):
    """a is the exposed vector (draw independently for the uniform cost bound)."""
    if not 1 <= t < n or p < 2 or m < 1:
        raise ValueError("Invalid modulus, address or output modulus")
    if stats is None:
        stats = dict(blocks=0, full=0, proposals=0, baseline=0, exact=0, initial=0)
    pair = endpoints(n,t,m,stats)
    if pair is not None:
        stats["initial"] += 1
        x = rng.randrange(*pair)
        return x%m, bits_at(p,a,x)
    k = len(a)
    guard = m*(1+majorant(counter,p,tuple(m*i for i in a))) if k else m
    while True:
        stats["proposals"] += 1
        c = rng.randrange(m)
        bits = tuple(rng.randrange(2) for _ in a)
        ticket = UniformTicket(rng,3*n.bit_length()+k+8)
        base = Fraction(matching_sites(counter,p,a,m,c,bits,0,p),2*p)
        lo, hi = ticket.enclosure()
        clear = max(lo-base,base-hi,0)
        radius = n if not clear else min(n,1+int(guard//clear))
        found = endpoints(n,t,radius,stats)
        if found is None:
            stats["baseline"] += 1
            prob = base
        else:
            stats["exact"] += 1
            d,e = found
            count = exact_coin_count(counter,p,a,m,c,bits,d,e)
            prob = Fraction(m*count,2*(e-d))
        if ticket.select([(True,prob),(False,Fraction(1))]):
            return c,bits
