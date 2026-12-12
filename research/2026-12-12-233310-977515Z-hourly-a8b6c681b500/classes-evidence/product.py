"""Geometric interval products over Z/n[w]/(w²−a), including nonunits.

Monic Newton reduction and the multipoint tree are reused from the
round63_interval_pool.py backend. The scalar product law here is w²=a.
"""
from dataclasses import dataclass, asdict
from math import gcd, isqrt
from flint import fmpz_mod_poly_ctx

@dataclass
class Work:
    quadratic_polynomial_products: int = 0
    base_polynomial_products: int = 0
    truncated_products: int = 0
    monic_remainders: int = 0
    maximum_polynomial_degree: int = 0
    evaluation_points: int = 0
    dyadic_polynomial_coefficient_count: int = 0


class QuadraticPolynomials:
    """Three scalar polynomial products per quadratic product; no field division."""
    def __init__(self, N, radicand, work):
        self.radicand=radicand % N
        self.N, self.context, self.work = N, fmpz_mod_poly_ctx(N), work
    def make(self, coeffs):
        return (self.context([v[0] for v in coeffs]), self.context([v[1] for v in coeffs]))
    def degree(self, p): return max(p[0].degree(), p[1].degree())
    def add(self, a, b): return (a[0]+b[0], a[1]+b[1])
    def sub(self, a, b): return (a[0]-b[0], a[1]-b[1])
    def truncate(self, a, k): return (a[0].truncate(k), a[1].truncate(k))
    def reverse(self, a, degree): return (a[0].reverse(degree=degree), a[1].reverse(degree=degree))
    def coefficient(self, a, i): return (int(a[0][i]), int(a[1][i]))
    def coefficients(self, a): return [self.coefficient(a,i) for i in range(self.degree(a)+1)]
    def mul(self, a, b, length=None):
        def product(x,y): return x*y if length is None else x.mul_low(y,length)
        p = product(a[0],b[0]); q = product(a[1],b[1])
        s = product(a[0]+a[1],b[0]+b[1])
        out = (p+self.radicand*q,s-p-q)
        self.work.quadratic_polynomial_products += 1
        self.work.base_polynomial_products += 3
        self.work.truncated_products += int(length is not None)
        self.work.maximum_polynomial_degree = max(self.work.maximum_polynomial_degree,self.degree(out))
        return out
    def remainder(self, a, b):
        n,d = self.degree(a),self.degree(b)
        assert self.coefficient(b,d) == (1,0)
        self.work.monic_remainders += 1
        if n < d: return a
        if d == 0: return self.make([])
        length = n-d+1
        rb = self.truncate(self.reverse(b,d),length)
        assert self.coefficient(rb,0) == (1,0)
        inv,size = self.make([(1,0)]),1
        while size < length:
            size = min(2*size,length)
            err = self.sub(self.make([(2,0)]),self.mul(self.truncate(rb,size),inv,size))
            inv = self.mul(inv,err,size)
        ra = self.truncate(self.reverse(a,n),length)
        rq = self.mul(ra,inv,length)
        quotient = self.reverse(rq,length-1)
        out = self.sub(a,self.mul(quotient,b))
        assert self.degree(out) < d
        return out
    def multipoint(self, f, points):
        if not points: return []
        self.work.evaluation_points += len(points)
        level = [self.make([((-p[0])%self.N,(-p[1])%self.N),(1,0)]) for p in points]
        levels = [level]
        while len(level) > 1:
            level = [self.mul(level[i],level[i+1]) if i+1 < len(level) else level[i]
                     for i in range(0,len(level),2)]
            levels.append(level)
        remains = [self.remainder(f,level[0])]
        for level in reversed(levels[:-1]):
            remains = [self.remainder(remains[i//2],v) for i,v in enumerate(level)]
        return [self.coefficient(v,0) for v in remains]

ONE = (1, 0)

def mul(u, v, n, a):
    u0,u1=u
    v0,v1=v
    return (u0*v0+a*u1*v1)%n,(u0*v1+u1*v0)%n

def power(u, e, n, a):
    result=ONE
    while e:
        if e & 1:
            result=mul(result,u,n,a)
        u=mul(u,u,n,a)
        e//=2
    return result

def geometric_product(n, a, q, x, y, start, length, work=None, degree_cap=16384):
    """Return ∏(x q^i−y) for i=start ... start+length−1."""
    if n<2 or start<0 or length<0:
        raise ValueError('invalid modulus, start or length')
    if length==0:
        return ONE
    b=isqrt(length-1)+1
    if b>degree_cap:
        raise ValueError(f'requested baby degree {b} exceeds cap {degree_cap}')
    ring=QuadraticPolynomials(n,a,work if work is not None else Work())
    constant=(-y[0]%n,-y[1]%n)
    level=[]
    slope=ONE
    for _ in range(b):
        level.append(ring.make([constant,slope]))
        slope=mul(slope,q,n,a)
    while len(level)>1:
        level=[ring.mul(level[i],level[i+1]) if i+1<len(level) else level[i]
               for i in range(0,len(level),2)]
    node=mul(x,power(q,start,n,a),n,a)
    count,tail=divmod(length,b)
    points=[]
    for _ in range(count):
        points.append(node)
        node=mul(node,slope,n,a)
    result=ONE
    for value in ring.multipoint(level[0],points):
        result=mul(result,value,n,a)
    for _ in range(tail):
        result=mul(result,((node[0]-y[0])%n,(node[1]-y[1])%n),n,a)
        node=mul(node,q,n,a)
    return result

def prefix_bit(n,a,seeds,shifts,t):
    if t<0: raise ValueError('negative cutoff')
    common=n
    for u,v in seeds:
        for c in shifts:
            z=((u+c)%n,v%n)
            zbar=(z[0],-z[1]%n)
            x,y=geometric_product(n,a,mul(z,z,n,a),z,zbar,0,(t+1)//2)
            common=gcd(common,(x*x-a*y*y)%n)
            if common==1: return False
    return common>1

def first_odd_divisor(n,cap,oracle):
    if cap<1 or not oracle(cap):return None
    low,high=0,(cap+1)//2
    while high-low>1:
        mid=(high+low)//2
        if oracle(2*mid-1):high=mid
        else:low=mid
    d=2*high-1
    return d if 1<d<n and n%d==0 else None
