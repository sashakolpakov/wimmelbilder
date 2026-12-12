"""Standard-library exact checks for same-rank unit rows."""
from fractions import Fraction as F
from math import gcd, isqrt
from random import Random
import json


def bin8(num, den):
    return 8 * (num % den) // den


def centered(z):
    return (z + F(1, 2)) % 1 - F(1, 2)


def nearest(x):
    return (x + F(1, 2)) // 1


def pair_bins(n, c, v, p, w, j):
    m = n * c
    a = (p * (v + c*j) + 2*w) % m
    return bin8(a, m), bin8((n+1)*a, m)


def next_bit(lo, hi, j, answer):
    phase = F(hi - lo, 8)
    alternatives = (answer, answer + (1 << (j-1)))
    return min(alternatives, key=lambda x: abs(centered(phase - F(x, 1 << j))))


def least_factor(n):
    return next(d for d in range(2, isqrt(n)+1) if n % d == 0)


def phase_bins_at_ticket(n, c, v, p, w, ticket):
    q = n // p
    base = F(int(q*ticket), q) + F((p*v+2*w) % (p*c), n*c)
    extra = F(p*v + 2*w, c)
    return int(8*(base % 1)), int(8*((base+extra) % 1))


def conditional_half_sample(n, v, bits, prefix, seed):
    """Ticket prefix of a uniform binary angle. Consume more bits only when needed."""
    c = n*n
    lo = F(prefix, 1 << bits)
    hi = F(prefix+1, 1 << bits)
    width = F(1, isqrt(n)) + (abs(F(v)-F(c, 2))+1)*(isqrt(n)+1)/c
    if min(abs(lo-F(i,8)) for i in range(9)) > width + hi-lo:
        first = int(8*lo)
        return (first, (first+4)%8), False, None, None
    p = least_factor(n)
    s = (p-1)//2
    rng = Random(seed)
    w = rng.randrange(s-1)-rng.randrange(s)
    q = n//p
    while (lo*q)//1 != (hi*q).__ceil__()-1:
        mid = (lo+hi)/2
        if rng.getrandbits(1):
            lo = mid
        else:
            hi = mid
    return phase_bins_at_ticket(n,c,v,p,w,lo), True, w, lo


def floors(length, modulus, slope, shift):
    """Sum floor((slope*i+shift)/modulus) for 0 <= i < length."""
    ans = 0
    while True:
        a, slope = divmod(slope, modulus)
        b, shift = divmod(shift, modulus)
        ans += a*length*(length-1)//2 + b*length
        ymax = slope*length+shift
        if ymax < modulus:
            return ans
        length, shift = divmod(ymax, modulus)
        slope, modulus = modulus, slope


def candidates(n, c, v, r):
    cap = isqrt(n)
    # [x*v-r+cap]_c < 2cap+1
    def prefix(h):
        return floors(h,c,v,cap-r)-floors(h,c,v,-r-cap-1)
    found = []
    def visit(lo, hi, a, b):
        if a == b:
            return
        if hi-lo == 1:
            found.append(lo)
            return
        mid = (lo+hi)//2
        h = prefix(mid)
        visit(lo,mid,a,h)
        visit(mid,hi,h,b)
    visit(2, cap+1, prefix(2), prefix(cap+1))
    return found


def recover_phase(bins, c):
    base, *others = bins
    approx = [F(x-base, 8) % 1 for x in others]
    current = approx[-1]
    for val in reversed(approx[:-1]):
        a = current/2
        current = min((a,a+F(1,2)), key=lambda z: abs(centered(z-val)))
    return nearest(c*current)%c


def test():
    rng = Random(20261212)
    records = []
    small = [(n,least_factor(n)) for n in (25,35,49,77,125)]
    small.append((101*103,101))
    p0 = 664613997892457936451903530140184963
    q0 = 996920996838686904677855295210326351
    big = (p0*q0,p0)
    for n,p in small+[big]:
        q = n//p
        s = (p-1)//2
        c = n*n
        t = isqrt(n).bit_length()
        good = 0
        for j in range(1,t+1):
            v = nearest(F(c,1<<j))
            if n <= 125:
                fibers = ((w,idx) for w in range(1-s,s-1) for idx in range(q))
            else:
                fibers = ((rng.randrange(s-1)-rng.randrange(s),rng.randrange(q)) for _ in range(17))
            for w,idx in fibers:
                l,h = pair_bins(n,c,v,p,w,idx)
                previously = p% (1<<(j-1))
                assert next_bit(l,h,j,previously) == p % (1<<j)
                good += 1
        b = 2*n.bit_length()+16
        trials, repaired = (96 if n.bit_length()<200 else 32),0
        v = c//2
        for i in range(trials):
            u = rng.getrandbits(b)
            seed = rng.getrandbits(64)
            bins,fix,w,ticket = conditional_half_sample(n,v,b,u,seed)
            repaired += int(fix)
            if not fix:
                grade = Random(seed)
                w = grade.randrange(s-1)-grade.randrange(s)
                ticket = F(u,1<<b)
            assert bins == phase_bins_at_ticket(n,c,v,p,w,ticket)
        c = n
        m = n*c
        max_count, total, traces = 0,0,64
        for _ in range(traces):
            v = rng.randrange(c)
            w = rng.randrange(s-1)-rng.randrange(s)
            a = p*(v+c*rng.randrange(q))+2*w
            vrows = [bin8(a,m)] + [bin8((1+n*(1<<h))*a,m) for h in range(c.bit_length()+1)]
            r = recover_phase(vrows,c)
            assert r == a%c
            hits = candidates(n,c,v,r)
            assert p in hits and any(n%x==0 for x in hits)
            if n<=10403:
                direct = [x for x in range(2,isqrt(n)+1) if (x*v-r+isqrt(n))%c<=2*isqrt(n)]
                assert hits == direct
            max_count=max(max_count,len(hits))
            total+=len(hits)
        records.append(dict(native=str(n),bits=n.bit_length(),conditional_fibers=good,
                            half_draws=trials,half_repairs=repaired,unconditional_traces=traces,
                            total_candidates=total,max_candidates=max_count))
    return records


if __name__ == '__main__':
    print(json.dumps(test(),indent=2))
