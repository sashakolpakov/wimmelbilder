"""Exact positive uv=n on b*u+a*v<=F in an affine full-rank integer lattice."""
from fractions import Fraction
from math import ceil, floor, gcd, isqrt


def bezout(x, y):
    previous, current = abs(x), abs(y)
    s, s_next, t, t_next = 1, 0, 0, 1
    while current:
        q, rem = divmod(previous, current)
        previous, current = current, rem
        s, s_next = s_next, s - q * s_next
        t, t_next = t_next, t - q * t_next
    return previous, s if x >= 0 else -s, t if y >= 0 else -t


def shortest_direction(first, second):
    """Gauss-reduce a common-denominator dual basis, tracking integer labels."""
    u, v = (*first, 1, 0), (*second, 0, 1)
    while True:
        uu = u[0]*u[0]+u[1]*u[1]
        vv = v[0]*v[0]+v[1]*v[1]
        if uu > vv:
            u, v = v, u
            continue
        dot = u[0]*v[0]+u[1]*v[1]
        if 2*abs(dot) <= uu:
            return u[2], u[3]
        step = (2*dot+uu)//(2*uu)
        v = tuple(y-step*x for x,y in zip(u,v))


def integer_roots(A,B,C):
    if not A:
        if B and (-C)%B == 0:
            yield (-C)//B
        return
    disc = B*B-4*A*C
    if disc < 0:
        return
    root = isqrt(disc)
    if root*root != disc:
        return
    for value in ((-B+root,) if not root else (-B-root,-B+root)):
        if value%(2*A) == 0:
            yield value//(2*A)


def solve(n,a,b,F,offset=(0,0),matrix=((1,0),(0,1))):
    """Return the fiber and the number of dual lines examined, with exact endpoints."""
    if min(n,a,b) <= 0:
        raise ValueError("n, a and b must be positive")
    u0,v0 = offset
    (ux,uy),(vx,vy) = matrix
    chart_det = ux*vy-uy*vx
    if not chart_det:
        raise ValueError("full-rank matrix required")
    E = F*F-4*a*b*n
    if F <= 0 or E < 0:
        return [],0
    if not E:
        if F%(2*b) or F%(2*a):
            return [],0
        u,v=F//(2*b),F//(2*a)
        x_num=(u-u0)*vy-(v-v0)*uy
        y_num=ux*(v-v0)-vx*(u-u0)
        return ([(u,v)] if x_num%chart_det==y_num%chart_det==0 else []),0

    radius = isqrt(E-1)+1
    h00,h01 = -b*ux-a*vx,-b*uy-a*vy
    h10,h11 = b*ux-a*vx,b*uy-a*vy
    det = h00*h11-h01*h10
    p,q = shortest_direction((E*h11,-F*radius*h01),(-E*h10,F*radius*h00))
    g,xbez,ybez = bezout(p,q)
    assert g == 1
    w_s = Fraction(h11*p-h10*q,det)
    w_d = Fraction(-h01*p+h00*q,det)
    offset_dot = w_s*(F-b*u0-a*v0) + w_d*(b*u0-a*v0)
    span_s = w_s*Fraction(E,F)
    span_d = abs(w_d)*radius
    low = ceil(min(0,span_s)-span_d-offset_dot)
    high = floor(max(0,span_s)+span_d-offset_dot)
    du,dv = ux*q-uy*p,vx*q-vy*p
    fiber = []
    for level in range(low,high+1):
        U = u0+level*(ux*xbez+uy*ybez)
        V = v0+level*(vx*xbez+vy*ybez)
        for j in integer_roots(du*dv, U*dv+V*du, U*V-n):
            u,v = U+du*j,V+dv*j
            if min(u,v)>0 and b*u+a*v <= F:
                fiber.append((u,v))
    return sorted(fiber), max(0,high-low+1)


if __name__ == '__main__':
    import json, sys
    data = json.load(sys.stdin)
    pairs, lines = solve(**data)
    print(json.dumps(dict(pairs=pairs,lines=lines)))
