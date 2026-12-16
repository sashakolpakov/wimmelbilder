"""Arithmetic functions copied verbatim from the registered Kummer implementation."""
from flint import fmpz

def double(point, a, b, n):
    x, z = point
    x2, z2 = x*x % n, z*z % n
    az2, bz3 = a*z2 % n, (b*z2 % n)*z % n
    return ((x2-az2)**2 - 8*x*bz3) % n, (4*z*((x*(x2+az2)+bz3) % n)) % n


def adjacent_sum(left, right, origin, a, b, n):
    x, z = left
    y, w = right
    zw, xw, yz = z*w % n, x*w % n, y*z % n
    center = (x*y - a*zw) % n
    return (center**2 - 4*((b*zw) % n)*(xw+yz)) % n, (origin*((xw-yz)**2 % n)) % n


def ladder(n, start, a, b, scalar, audit=False):
    if not scalar:
        return (fmpz(1), fmpz(0)), []
    left = (start, fmpz(1))
    bits = bin(scalar)[3:]
    if not bits:
        return left, []
    right = double(left, a, b, n)
    events, pending = [], []
    product = fmpz(1)
    for level, bit in enumerate(bits, 1):
        # The last primary point does not depend on the new companion.
        last = level == len(bits)
        if bit == '0':
            new_right = None if last else adjacent_sum(left, right, start, a, b, n)
            left = double(left, a, b, n)
            right = new_right
        else:
            new_right = None if last else double(right, a, b, n)
            left = adjacent_sum(left, right, start, a, b, n)
            right = new_right
        if audit:
            pending.append((level, left[1]))
            product = product*left[1] % n
            if len(pending) == 64 or last:
                if product.gcd(n) != 1:
                    for k, z in pending:
                        g = int(z.gcd(n))
                        if g != 1:
                            events.append((k, g))
                product = fmpz(1)
                pending.clear()
    return left, events


def affine_add(P, Q, a, p):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u and (y+v) % p == 0:
        return None
    slope = ((3*x*x+a)*pow(2*y, -1, p) if x == u
             else (v-y)*pow(u-x, -1, p)) % p
    x3 = (slope*slope-x-u) % p
    return x3, (slope*(x-x3)-y) % p
