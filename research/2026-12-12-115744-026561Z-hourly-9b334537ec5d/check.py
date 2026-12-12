"""Finite controls. Use python-flint 0.9.0. All solver inputs are explicit integers."""
from itertools import combinations
import json
from math import ceil, gcd, isqrt, lcm, log2
from flint import fmpz_mat, fmpz_poly

X = fmpz_poly([0, 1])
J = {3: 1, 4: 0, 6: -1}


def integer_roots(poly):
    return [] if not poly else sorted(int(x) for x, _ in poly.roots())


def direct(n, row, target, bound):
    a, b, c = row
    j = J[target]
    # For a monic quadratic G, G(p) >= (3/4)p^2 for p >= 3.
    height = 8 * (abs(a) + abs(b) + abs(c))
    factor = X**2 + j * X + 1
    scaled = a * n**2 - b*n*X*(X+j) + c*X**2*(j*X+j*j-1)
    hits = []
    for u in range(1, bound+1):
        for v in range(-height*u, height*u+1):
            if gcd(u, abs(v)) != 1:
                continue
            for root in integer_roots(u*scaled-v*X**2*factor):
                if 1 < root < n and n%root == 0:
                    hits.append((root, u, v))
    return sorted(hits)


def adic_basis(nrows, modulus, generator, multiplicity):
    degree = generator.degree()
    values = []
    for j in range(nrows):
        block, remainder = divmod(j, degree)
        poly = modulus**max(0, multiplicity-block) * generator**block * X**remainder
        values.append([poly[k] for k in range(nrows)])
    return fmpz_mat(values)


def integral(mat):
    entries = []
    for i in range(mat.nrows()):
        row = []
        for j in range(mat.ncols()):
            v = mat[i,j]
            assert v.q == 1
            row.append(v.p)
        entries.append(row)
    return fmpz_mat(entries)


def intersect(lattices, dimension):
    # (intersection L_i)^* = sum L_i^* for full-rank rational lattices.
    duals = [v.inv().transpose() for v in lattices]
    den = lcm(*(int(v[i,j].q) for v in duals for i in range(dimension) for j in range(dimension)))
    rows = []
    for v in duals:
        rows.extend(integral(den*v).tolist())
    dual = fmpz_mat(rows).hnf()
    independent = fmpz_mat([r for r in dual.tolist() if any(r)])
    return integral(den*independent.inv().transpose())


def block(n, x0, width, constraints, dimension, m0):
    # A supplied row is (modulus, polynomial in the uncentered operand, multiplicity).
    rows = [(n, X, m0)] + list(constraints)
    centered = [(M,G(X+x0),v) for M,G,v in rows]
    locals_ = [adic_basis(dimension, M,G,v) for M,G,v in centered]
    basis = intersect(locals_, dimension)
    index_bound = 1
    for local in locals_:
        assert integral(basis*local.inv()).nrows() == dimension
        index_bound *= int(local.det())
    assert index_bound % abs(int(basis.det())) == 0
    # Directly inspect F-adic digits in every row of the intersection.
    for row in basis.tolist():
        for M,G,v in centered:
            cur = fmpz_poly(row)
            for s in range(v):
                cur,digit = divmod(cur,G)
                assert all(int(c) % M**(v-s) == 0 for c in digit)
    weights = [width**j for j in range(dimension)]
    scaled = fmpz_mat([[v*w for v,w in zip(row,weights)] for row in basis.tolist()])
    first = scaled.lll().tolist()[0]
    assert all(int(v)%w == 0 for v,w in zip(first,weights))
    polynomial = fmpz_poly([int(v)//w for v,w in zip(first,weights)])
    return sorted({x0+r for r in integer_roots(polynomial)
                   if 0<=r<width and 1<x0+r<n and n%(x0+r)==0})


def find_with_public_blocks(n, rows):
    dimension = 8
    width = 8
    factors = set()
    calls = 0
    # This covers all promised balanced primes p<q<=2p using only n.
    lo = max(2, isqrt(n//2))
    hi = isqrt(2*n)+1
    for start in range(lo, hi+1, width):
        for v1 in range(1,4):
            for v2 in range(1,4):
                constraints = [(rows[0][0],rows[0][1],v1),(rows[1][0],rows[1][1],v2)]
                factors.update(block(n,start,width,constraints,dimension,4))
                calls += 1
    return sorted(factors),calls


def main():
    fixtures = [(191,373,3,13),(2861,3461,4,41),(1297,1613,6,43)]
    direct_rows = []
    for p,q,j,cap in fixtures:
        outputs = direct(p*q,(1,J[j],1),j,cap)
        assert any(r==p for r,u,v in outputs)
        start = p//8*8
        result = block(p*q,start,8,[(p*p*q*q+J[j]*p*q+1,X**2+J[j]*X+1,2)],8,4)
        direct_rows.append(dict(n=p*q, index=j, bound=cap, enumeration=outputs,
                                named_block_start=start, lattice=result))
    primes = [v for v in range(3,128,2) if all(v%w for w in range(2,isqrt(v)+1))]
    comparisons = 0
    for p in primes:
        for q in primes:
            if p==q or max(p,q)>43:
                continue
            n=p*q
            for j in J.values():
                g=p*p+j*p+1
                for b in J.values():
                    R=q*q-b*(p+j)*q+j*p+j*j-1
                    assert (R*p*p-(n*n+b*n+1))%g==0
                    comparisons+=1
    best=None
    candidates=0
    for p,q in combinations(primes,2):
        if q>2*p:
            continue
        n=p*q
        target=log2(n)/4
        rows=[]
        for j in sorted(J.values()):
            for shift in range(-8,9):
                M=n+shift
                if not shift or M<2 or gcd(M,n)>1:
                    continue
                d=gcd(p*p+j*p+1,M)
                gain=log2(d)**2/(2*log2(M))
                if 0<gain<target:
                    rows.append((j,shift,M,d,gain))
        for x,y in combinations(rows,2):
            if x[0]==y[0] or gcd(x[2],y[2])>1:
                continue
            candidates+=1
            # The protocol selects the largest additive gain across all eligible pairs.
            score=x[4]+y[4]
            key=(-score,p,q,x[:2],y[:2])
            if best is None or key<best[0]:
                best=(key,n,target,x,y)
    _,n,target,x,y=best
    found,calls=find_with_public_blocks(n,[(r[2],X**2+r[0]*X+1) for r in (x,y)])
    positive=x[4]+y[4]>=target
    if positive:
        assert found
    overlapping=block(35,3,8,[(42,X**2+X+1,2),(105,X**2+1,2)],8,3)
    return dict(direct=direct_rows, ordered_congruences=comparisons,
                pairs_scored=candidates,census=dict(n=n,threshold=target,rows=[x,y],
                combined=x[4]+y[4],above_threshold=positive,verified=found,
                public_lattice_calls=calls),overlapping_block=overlapping)


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
