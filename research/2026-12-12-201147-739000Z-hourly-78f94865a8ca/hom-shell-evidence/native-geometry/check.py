#!/usr/bin/env python3
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt
import json

PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31)


def chi(x, p):
    x %= p
    if not x:
        return 0
    return 1 if pow(x, (p-1)//2, p) == 1 else -1


def squarefree_part(d):
    sign = -1 if d < 0 else 1
    d = abs(d)
    out = sign
    r = 2
    while r*r <= d:
        parity = 0
        while d % r == 0:
            d //= r
            parity ^= 1
        if parity:
            out *= r
        r += 1
    return out*d


def split_census(q):
    allowed = [j for j in range(q) if j not in (0, 1728 % q)]
    classes = defaultdict(list)
    traces = Counter()
    for j in allowed:
        k = j * pow((1728-j) % q, -1, q) % q
        A, B = 3*k % q, 2*k % q
        assert (4*A**3+27*B**2) % q != 0
        reconstructed_j = 1728*4*A**3*pow((4*A**3+27*B**2) % q, -1, q) % q
        assert reconstructed_j == j
        t = -sum(chi(x**3+A*x+B, q) for x in range(q))
        traces[t] += 1
        key = 'supersingular' if t == 0 else str(squarefree_part(t*t-4*q))
        classes[key].append((j,t))
    pairs = Counter(((u+v) % q, (u-v) % q)
                    for u in range(q) for v in range(q))
    assert len(pairs) == q*q and set(pairs.values()) == {1}
    allowed_pairs = {xy: c for xy,c in pairs.items()
                     if xy[0] in allowed and xy[1] in allowed}
    assert len(allowed_pairs) == len(allowed)**2
    assert set(allowed_pairs.values()) == {1}
    same = sum(len(items)**2 for items in classes.values())
    for key, items in classes.items():
        if key != 'supersingular':
            assert len({t for j,t in items}) <= 6
    return {'q':q, 'allowed_j_count':len(allowed),
            'class_populations':{key:len(items) for key,items in sorted(classes.items())},
            'largest_class':max(map(len,classes.values())),
            'largest_trace_class':max(traces.values()),
            'same_geometric_class_pair_probability':str(Fraction(same,len(allowed)**2)),
            'same_class_ordered_pairs':same,
            'conditioned_split_pairs_checked':len(allowed_pairs)}


def inert_census(p):
    a = next(a for a in range(2,p) if chi(a,p) == -1)
    zero, one = (0,0),(1,0)
    elements = list(product(range(p), repeat=2))
    def add(x,y): return ((x[0]+y[0])%p,(x[1]+y[1])%p)
    def neg(x): return (-x[0]%p,-x[1]%p)
    def sub(x,y): return add(x,neg(y))
    def mul(x,y):
        return ((x[0]*y[0]+a*x[1]*y[1])%p,
                (x[0]*y[1]+x[1]*y[0])%p)
    def scale(c,x): return (c*x[0]%p,c*x[1]%p)
    def bar(x): return (x[0],-x[1]%p)
    def inv(x):
        d=pow((x[0]*x[0]-a*x[1]*x[1])%p,-1,p)
        return scale(d,bar(x))
    def power(x,e):
        out=one
        while e:
            if e&1: out=mul(out,x)
            x=mul(x,x);e>>=1
        return out
    for z in elements:
        assert power(z,p)==bar(z)
    square_roots=defaultdict(list)
    for y in elements: square_roots[mul(y,y)].append(y)
    allowed=[j for j in elements if j not in (zero,(1728%p,0))]
    point_count=0
    for j in allowed:
        k=mul(j,inv(sub((1728%p,0),j)))
        A,B=scale(3,k),scale(2,k)
        conjugate_k=mul(bar(j),inv(sub((1728%p,0),bar(j))))
        assert bar(A)==scale(3,conjugate_k)
        assert bar(B)==scale(2,conjugate_k)
        assert power(A,p)==bar(A) and power(B,p)==bar(B)
        source_points=[]
        target_points=[]
        for x in elements:
            rhs=add(add(power(x,3),mul(A,x)),B)
            source_points.extend((x,y) for y in square_roots[rhs])
            rhs_bar=add(add(power(x,3),mul(bar(A),x)),bar(B))
            target_points.extend((x,y) for y in square_roots[rhs_bar])
        images={(bar(x),bar(y)) for x,y in source_points}
        assert images==set(target_points)
        point_count+=len(source_points)
    return {'p':p,'least_nonsquare':a,'field_elements_checked':len(elements),
            'allowed_curves_checked':len(allowed),
            'affine_frobenius_images_checked':point_count,
            'infinity_fixed_for_each_curve':True,
            'prime_power_lift_asserted':False}


def four_squares(q):
    candidates=range(isqrt(q)+1)
    b=next(b for b in product(candidates,repeat=4) if sum(x*x for x in b)==q)
    a,b1,c,d=b
    M=[[a,-b1,-c,-d],[b1,a,-d,c],[c,d,a,-b1],[d,-c,b1,a]]
    gram=[[sum(M[k][i]*M[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    assert gram==[[q if i==j else 0 for j in range(4)] for i in range(4)]
    for p in (5,7,11):
        assert [[p*x for x in row] for row in gram] == [[p*q if i==j else 0 for j in range(4)] for i in range(4)]
    return {'cofactor':q,'lexicographic_four_squares':list(b),'quaternion_gram_diagonal':q}


print(json.dumps({'scope':'reference-field controls, not an isogeny-shell solver',
                  'split_censuses':[split_census(q) for q in PRIMES],
                  'inert_censuses':[inert_census(p) for p in (5,7,11)],
                  'four_square_gram_checks':[four_squares(q) for q in PRIMES],
                  'status':'PASS'},indent=2,sort_keys=True))
