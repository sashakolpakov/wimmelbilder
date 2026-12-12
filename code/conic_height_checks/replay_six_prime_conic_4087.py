"""Recompute every positive absolute triple on the 4087 conic through height H.

Standard library. Independently obtained seed and helper labels can be reproduced by
PARI/GP with qfsolve(matdiagonal([A,-B,-1])), factor(A), and factor(B).
No native prime divisor or catalogue data enter the enumeration.
"""
import json
from itertools import combinations
from math import gcd, isqrt, prod

A, B = 82568562535001, 82568901527129
N, H = 4087, 29797885831992
SEED = (11158555, 10665797, 29797885831992)
HELPERS = (8956243, 9219107, 8957539, 9217811)


def bezout(a, b):
    r, s, t, R, S, T = a, 1, 0, b, 0, 1
    while R:
        q = r // R
        r, s, t, R, S, T = R, S, T, r-q*R, s-q*S, t-q*T
    return (r, s, t) if r >= 0 else (-r, -s, -t)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def secant():
    x, y, z = SEED
    g, s, t = bezout(x, y)
    h, m, n = bezout(g, z)
    assert h == 1 and A*x*x-B*y*y-z*z == 0
    i, j = (-t,s,0), (-n*(x//g),-n*(y//g),m)
    def polar(v, w):
        return A*v[0]*w[0]-B*v[1]*w[1]-v[2]*w[2]
    a, b, c = polar(i,i), 2*polar(i,j), polar(j,j)
    d, e = 2*polar(i,SEED), 2*polar(j,SEED)
    G = ((d,e,0),(0,d,e),(-a,-b,-c))
    F = [tuple(dot(row, col) for col in zip(*G)) for row in zip(i,j,SEED)]
    if F[0][0] < 0:
        F = [tuple(-v for v in row) for row in F]
    assert 4*F[0][0]*F[0][2]-F[0][1]**2 == 4*B
    return F, d + A*B*((a-d)%2), e + A*B*((c-e)%2)


def value(f, u):
    a, b, c = f
    x, y = u
    return (a*x+b*y)*x+c*y*y


def add(u, v, m):
    return (u[0]+m*v[0],u[1]+m*v[1])


def coefficients(f, u, v):
    a, c = value(f,u), value(f,v)
    return a, value(f,add(u,v,1))-a-c, c


def reduce_basis(f, u, v):
    while True:
        a,b,c = coefficients(f,u,v)
        if c < a:
            u,v = v,u
        elif abs(b)>a:
            v = add(v,u,-((b+a)//(2*a)))
        else:
            return u,v


def ceildiv(x,y):
    return -( (-x)//y )


def exact_intervals(f, y, bound):
    # Intervals of integers x with |f(x,y)|<=bound. Our two forms have
    # nonzero quadratic coefficient in every rational direction.
    a, b, c = f
    assert a != 0
    if a < 0:
        a,b,c = -a,-b,-c
    b, c = b*y,c*y*y
    disc = b*b-4*a*c
    upper = disc + 4*a*bound
    if upper < 0:
        return []
    root = isqrt(upper)
    lower = disc - 4*a*bound
    if lower <= 0:
        bands = [(-root,root)]
    else:
        inner = 1+isqrt(lower-1)
        bands = [(-root,-inner),(inner,root)]
    return [(ceildiv(x-b,2*a),(z-b)//(2*a)) for x,z in bands if x<=z]


def enumerate_points():
    F, sigma, tau = secant()
    h,i,j = bezout(sigma,tau)
    S, T = sigma//h,tau//h
    assert gcd(h,2*A*B)==1 and S*i+T*j==1 and prod(HELPERS)==A*B
    primes = (2,*HELPERS)
    catalogue = set()
    checked = slices = 0
    for k in range(len(primes)+1):
        for part in combinations(primes,k):
            d = prod(part)
            u, v = reduce_basis(F[0],(-T,S),(d*i,d*j))
            forms = []
            for f in F:
                a,b,c = coefficients(f,u,v)
                assert a%d==b%d==c%d==0
                forms.append((a//d,b//d,c//d))
            a,b,c = forms[0]
            disc = 4*a*c-b*b
            assert a>0 and disc==4*B and abs(b)<=a<=c
            ymax = isqrt((4*a*H)//disc)
            for y in range(-ymax,ymax+1):
                slices += 1
                xb = exact_intervals(forms[0],y,H)
                zb = exact_intervals(forms[2],y,H)
                for low1,high1 in xb:
                    for low2,high2 in zb:
                        for x in range(max(low1,low2),min(high1,high2)+1):
                            checked += 1
                            m,n = x*u[0]+y*v[0],x*u[1]+y*v[1]
                            if gcd(m,n)!=1 or gcd(2*A*B,S*m+T*n)!=d:
                                continue
                            point = tuple(abs(value(f,(x,y))) for f in forms)
                            if max(point)>H:
                                continue
                            X,Y,Z = point
                            assert min(point)>0 and gcd(*point)==1 and A*X*X-B*Y*Y==Z*Z
                            catalogue.add(point)
    return sorted(catalogue,key=lambda t:(max(t),t)),slices,checked


def main():
    points,slices,checked = enumerate_points()
    hits = [i for i,t in enumerate(points,1) if any(1<gcd(x,N)<N for x in t)]
    return {'N':N,'A':A,'B':B,'height_bound':H,'seed':SEED,
            'positive_absolute_triples_by_height':points,'hit_ranks_one_based':hits,
            'rank_ties':len(points)-len({max(t) for t in points}),
            'divisor_strata':32,'fixed_second_coordinate_slices':slices,
            'integer_pairs_in_intersected_intervals':checked,
            'factor_test':'proper gcd of any coordinate with the supplied N'}


if __name__ == '__main__':
    print(json.dumps(main(),indent=2))
