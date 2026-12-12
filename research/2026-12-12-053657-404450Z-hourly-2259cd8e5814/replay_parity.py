"""Test every square-product dependency on the frozen panel without factoring its norms."""
import argparse
import itertools
import json
import math
import sys
from pathlib import Path


def norm(v, d, c):
    x, y = v
    return x*x + d*x*y - c*y*y


def form_basis(f, d):
    return [(f[0], 0), (-(f[1]+d)//2, 1)]


def mul(v, w, d, c):
    x, y = v
    a, b = w
    return x*a + c*y*b, x*b + y*a + d*y*b


def tag(half, target, D, N, bezout):
    d, c = D % 2, (D-D%2)//4
    A, b, cc = half
    if math.gcd(A, N) != 1:
        for j in range(1, 4):
            trial = A+b*j+cc*j*j
            if math.gcd(trial, N) == 1:
                half = trial, b+2*cc*j, cc
                A = trial
                break
    assert math.gcd(A, N) == 1
    basis = form_basis(half, d)
    conjugate = form_basis((target[0], -target[1], target[2]), d)
    cols = [mul(mul(u,v,d,c),w,d,c) for u,v,w in itertools.product(basis,basis,conjugate)]
    height = x0 = 0
    for x, y in cols:
        height, i, j = bezout(height, y)
        x0 = i*x0 + j*x
    det = A*A*target[0]
    horizontal, rem = divmod(det, height)
    assert rem == 0
    u, v = (horizontal, 0), (x0%horizontal, height)
    assert all(y%height==0 and (x-(y//height)*v[0])%horizontal==0 for x,y in cols)
    while True:
        if norm(u,d,c) > norm(v,d,c):
            u, v = v, u
        den = 2*norm(u,d,c)
        dot = 2*u[0]*v[0] + d*(u[0]*v[1]+u[1]*v[0])-2*c*u[1]*v[1]
        if 2*abs(dot) <= den:
            break
        q = (2*dot+den)//(2*den)
        v = v[0]-q*u[0],v[1]-q*u[1]
    assert norm(u,d,c) == det
    root = (2*u[0]+d*u[1])*pow(2*A,-1,N)%N
    assert (root*root-target[0])%N == 0
    return root


def coprime_basis(values):
    bases = {n for n in values if n > 1}
    while True:
        for x, y in itertools.combinations(sorted(bases), 2):
            g = math.gcd(x, y)
            if g > 1:
                bases.difference_update((x, y))
                bases.update(a for a in (g, x//g, y//g) if a > 1)
                break
        else:
            return sorted(bases)


def dependencies(values):
    bases = coprime_basis(values)
    square = [math.isqrt(b)**2 == b for b in bases]
    pivots = {}
    for i, n in enumerate(values):
        row, sources = 0, 1 << i
        for j,b in enumerate(bases):
            while n%b == 0:
                n //= b
                if not square[j]:
                    row ^= 1 << j
        assert n == 1
        while row and row.bit_length() in pivots:
            old, mask = pivots[row.bit_length()]
            row ^= old
            sources ^= mask
        if row:
            pivots[row.bit_length()] = row, sources
        else:
            yield sources


def analyze(forms, halves, D, N, bezout):
    gcds = set()
    values, roots = [], []
    for f, h in zip(forms, halves, strict=True):
        g = math.gcd(f[0],N)
        if 1 < g < N:
            gcds.add(g)
        if g == 1:
            values.append(f[0])
            roots.append(tag(h, f, D, N, bezout))
    found = set()
    dimension = 0
    first = None
    for mask in dependencies(values):
        dimension += 1
        indices = [i for i in range(len(values)) if mask >> i & 1]
        a = math.prod(values[i] for i in indices)
        t = math.isqrt(a)
        assert t*t == a
        z = math.prod(roots[i] for i in indices)*pow(t,-1,N)%N
        assert z*z % N == 1
        for sign in (-1,1):
            g = math.gcd(z+sign,N)
            if 1 < g < N:
                found.add(g)
                if first is None:
                    first = dict(unit_positions=indices, norms=[values[i] for i in indices], z=z)
    return dict(direct_gcd=sorted(gcds), dimension=dimension, parity_gcd=sorted(found), first=first)


def run(base):
    sys.path.insert(0, str(base))
    from original_verifier import bezout, compose, square_times
    demo = (49, -25, 213)
    half = compose(demo, demo, -41123)
    demo_result = analyze([demo], [half], -41123, 2419, bezout)
    assert demo_result['parity_gcd'] == [41,59]
    primary = base/'primary'
    rows = []
    for lock in json.loads((primary/'lock.json').read_bytes()):
        r = json.loads((primary/lock['name']).read_bytes())
        for f in r['fields']:
            draw, D = f['draw'], f['D']
            first = square_times(tuple(draw['form']),2*abs(D).bit_length()+7,D)
            forms = [tuple(draw['key'])]
            assert compose(first,first,D) == forms[0]
            for _ in range(63):
                forms.append(compose(forms[-1],forms[-1],D))
            ans = analyze(forms, [first]+forms[:-1],D,r['N'],bezout)
            rows.append(dict(N=r['N'], ell=f['ell'], D=D, **ans))
    return dict(demonstration=demo_result, fields=rows)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('spread_package',type=Path)
    print(json.dumps(run(p.parse_args().spread_package.resolve()),indent=2))
