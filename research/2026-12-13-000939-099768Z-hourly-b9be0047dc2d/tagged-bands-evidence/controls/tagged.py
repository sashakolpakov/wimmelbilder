"""Public operations for two-component tagged spectral bands."""
from functools import lru_cache
from math import comb, gcd
from flint import fmpq as Q, fmpq_poly, fmpz


@lru_cache(maxsize=None)
def degree(bits):
    m = 0
    tail = Q(4)
    while tail > Q(1, 2**(bits+4)):
        m += 1
        tail = Q(9,2*(m+1))*Q(8,9)**(m+1)
    return m, tail


@lru_cache(maxsize=None)
def power_coefficients(bits):
    m, _ = degree(bits)
    # The logarithmic constant only affects the DC coefficient.
    z = fmpq_poly([Q(-8,9), Q(16,9)])
    expansion = fmpq_poly([])
    for ell in range(m,0,-1):
        expansion = (expansion + Q((-1)**(ell+1),2*ell))*z
    return expansion


@lru_cache(maxsize=None)
def axis_energy(bits):
    m, remainder = degree(bits)
    expansion = power_coefficients(bits)
    amplitudes = [Q(0)]*(m+1)
    for ell in range(1,m+1):
        v = expansion[ell]*comb(2*ell,ell)/16**ell
        for j in range(1,ell+1):
            amplitudes[j] += v*comb(2*ell,ell+j)
    weights = [z*z for z in amplitudes]
    return weights, 2*sum(weights,Q(0)), 4*remainder


def public_split(n, delta, m):
    if n<=1 or n%2==0 or fmpz(delta).jacobi(n)!=-1:
        raise ValueError("An odd input and a unit of Jacobi symbol -1 are required")
    for t in range(2,4*m+1):
        if t<n and n%t==0:
            return t
    return None


def tagged_band(n, delta, bits, intervals):
    """Return a verified split or the complementary tagged estimate and its error."""
    m,_ = degree(bits)
    factor = public_split(n,delta,m)
    if factor:
        return {"factor":factor,"stage":"trial"}
    endpoints=set()
    last=-1
    for a,b in intervals:
        assert last<=a and 0<=a<b<=n
        last=b
        for point in (a%n,b%n):
            if point in endpoints: endpoints.remove(point)
            else: endpoints.add(point)
    for edge in sorted(endpoints):
        for s in range(-2*m,2*m+1):
            d=gcd(n,edge+s)
            if 1<d<n:
                return {"factor":d,"stage":"boundary"}
    _,c,err = axis_energy(bits)
    return {"contrast":Q(0),"mass":c,"error":err}


def directed_global(n, delta, bits):
    """Mass of the directed singleton, including aliases after a small-prime split."""
    m,_ = degree(bits)
    factor = public_split(n,delta,m)
    if factor:
        d,e = 1,n
        while e % factor == 0:
            d *= factor
            e //= factor
        if e == 1:
            raise ValueError("Two distinct prime-power components are required")
        if fmpz(delta).jacobi(e) != 1:
            d,e = e,d
        amplitude = Q(0)
        coefficients = power_coefficients(bits)
        for ell in range(1,m+1):
            ud = sum(comb(2*ell,ell+j) for j in range(-ell+(ell+1)%d,ell+1,d))
            ve = sum(comb(2*ell,ell+j) for j in range(-ell+ell%e,ell+1,e))
            amplitude += coefficients[ell]*ud*ve/16**ell
        return {"factor":factor, "mass":amplitude**2, "error":4*degree(bits)[1]}
    weights,_,err = axis_energy(bits)
    return {"mass":weights[1],"error":err}


def recover_prefix(n, prefix):
    """Hypothetical constant-absolute-accuracy prefix oracle supplied by the caller."""
    threshold=Q(1,2000000)
    lo,hi=0,n-1
    while lo<hi:
        mid=(lo+hi)//2
        if prefix(mid+1)>threshold:hi=mid
        else:lo=mid+1
    factor=gcd(lo,n)
    assert 1<factor<n and n%factor==0 and lo*(lo-2)%n==0
    return lo,factor
