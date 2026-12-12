"""Known-field ordinary fibres, using python-flint only for exact field arithmetic."""
from collections import Counter
from itertools import product
import json
from flint import fq_default_ctx


def first_curve(p):
    squares = Counter(y*y % p for y in range(p))
    for a, b in product(range(p), repeat=2):
        if (4*a**3+27*b*b) % p and 1+sum(squares[(x**3+a*x+b) % p] for x in range(p)) == p:
            point = next((x, y) for x, y in product(range(p), repeat=2) if (y*y-x**3-a*x-b) % p == 0)
            return a, b, point
    raise AssertionError(p)


def add(P, Q, a):
    if P is None or Q is None:
        return (Q if P is None else P), None
    x, y = P
    u, v = Q
    if x == u and y == -v:
        return None, None
    m = (3*x*x+a)/(2*y) if x == u else (v-y)/(u-x)
    w = m*m-x-u
    return (w,m*(x-w)-y), m


def binary_report(P, p, a, zero):
    Q, z = P, zero
    for bit in bin(p)[3:]:
        Q, slope = add(Q, Q, a)
        if slope is None:
            return None
        z = 2*z+slope
        if bit == "1":
            Q, slope = add(Q, P, a)
            if slope is None:
                return None
            z += slope
    return Q, z


def nullspace(rows, zero, one):
    r = 0
    width = len(rows[0])
    pivots = []
    for j in range(width):
        i = next((i for i in range(r,len(rows)) if rows[i][j] != 0), None)
        if i is None:
            continue
        rows[r], rows[i] = rows[i], rows[r]
        inv = one/rows[r][j]
        rows[r] = [v*inv for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][j] != 0:
                v = rows[i][j]
                rows[i] = [x-v*y for x, y in zip(rows[i], rows[r])]
        pivots.append(j)
        r += 1
        if r == len(rows):
            break
    basis = []
    for j in range(width):
        if j in pivots:
            continue
        v = [zero]*width
        v[j] = one
        for i, k in enumerate(pivots):
            v[k] = -rows[i][j]
        basis.append(v)
    return basis


def evaluate(coeff, x, zero):
    value = zero
    for c in reversed(coeff):
        value = value*x+c
    return value


def least_degree(sites, values, elements, p, zero, one):
    powers = [[one] for x in sites]
    for d in range(p):
        if d:
            for x, row in zip(sites, powers):
                row.append(row[-1]*x)
        system = [v+[-value*y for y in v] for v, value in zip(powers, values)]
        basis = nullspace(system, zero, one)
        if not basis:
            continue
        # A common zero denominator makes a nullspace unusable at that site.
        den_values = [[evaluate(b[d+1:], x, zero) for b in basis] for x in sites]
        if any(all(y == 0 for y in row) for row in den_values):
            continue
        # Construct a vector outside the p forbidden denominator hyperplanes.
        v = [zero]*len(basis[0])
        for i, x in enumerate(sites):
            if evaluate(v[d+1:], x, zero) != 0:
                continue
            w = basis[next(j for j, y in enumerate(den_values[i]) if y != 0)]
            for t in elements:
                candidate = [a+t*b for a, b in zip(v,w)]
                if all(evaluate(candidate[d+1:], s, zero) != 0 for s in sites[:i+1]):
                    v = candidate
                    break
            else:
                raise AssertionError("the field has more elements than forbidden hyperplanes")
        assert all(evaluate(v[:d+1], x, zero)/evaluate(v[d+1:], x, zero) == y for x, y in zip(sites,values))
        return d
    raise AssertionError("Lagrange interpolation failed")


def census(p):
    ai, bi, point = first_curve(p)
    F = fq_default_ctx(p, 2, "t")
    theta = F.gen()
    elements = [F(x)+y*theta for x,y in product(range(p), repeat=2)]
    a, b, T = F(ai), F(bi), tuple(F(v) for v in point)
    offsets = []
    for x in elements:
        if x**p == x:
            continue
        rhs = x**3+a*x+b
        if not rhs.is_square():
            continue
        y = rhs.sqrt()
        ys = sorted({y,-y}, key=lambda z: z.to_list())
        offsets.extend((x,y) for y in ys)
        if len(offsets) >= 4:
            break
    rows = []
    for P in offsets[:4]:
        sites, cur = [], P
        for _ in range(p):
            sites.append(cur)
            cur, _ = add(cur,T,a)
        assert cur == P and None not in sites
        reports = [binary_report(Q,p,a,F(0)) for Q in sites]
        record = {"offset":[list(map(int,v.to_list())) for v in P], "undefined_chain_sites":sum(v is None for v in reports)}
        if all(v is not None for v in reports):
            assert len({v[0] for v in reports}) == 1
            z = [v[1] for v in reports]
            diff = z[1]-z[0]
            assert diff != 0 and all(z[(i+1)%p]-z[i] == diff for i in range(p))
            d = least_degree(z, [Q[0]**p for Q in sites], elements,p,F(0),F(1))
            record.update(minimum_degree=d, within_global_range=(p+3)//4 <= d <= (p-1)//2)
        rows.append(record)
    return {"p":p,"curve":[ai,bi],"T":point,"range":[(p+3)//4,(p-1)//2],"fibres":rows}


print(json.dumps([census(p) for p in (5,7,11,13,17,19,23,29,31)], sort_keys=True, indent=2))
