"""Public split-algebra branch and a separate known-factor reference census."""
from collections import Counter
from itertools import product
from math import gcd
import json
import random


def identity(r):
    return [[int(i == j) for j in range(r)] for i in range(r)]


def columns(a):
    return [list(x) for x in zip(*a)]


def mul(a, b, n):
    return [[sum(x * y for x, y in zip(row, col)) % n for col in zip(*b)] for row in a]


def vec(a, x, n):
    return [sum(i * j for i, j in zip(row, x)) % n for row in a]


class Factor(Exception):
    pass


def reduce_matrix(matrix, n):
    """Compute L M V = diag(I,0), stopping on every proper pivot gcd."""
    m = [row[:] for row in matrix]
    r = len(m)
    left = identity(r)
    v = identity(r)
    for k in range(r):
        loc = next(((i, j) for i in range(k, r) for j in range(k, r) if m[i][j]), None)
        if loc is None:
            return k, left, v
        i, j = loc
        g = gcd(m[i][j], n)
        if g != 1:
            raise Factor(g)
        for a in (m, left):
            a[k], a[i] = a[i], a[k]
        for a in (m, v):
            for row in a:
                row[k], row[j] = row[j], row[k]
        inv = pow(m[k][k], -1, n)
        for a in (m, left):
            a[k] = [inv * t % n for t in a[k]]
        for i in range(r):
            if i == k:
                continue
            t = m[i][k]
            for a in (m, left):
                a[i] = [(x-t*y) % n for x,y in zip(a[i], a[k])]
        for j in range(r):
            if j == k:
                continue
            t = m[k][j]
            for a in (m,v):
                for row in a:
                    row[j] = (row[j] - t*row[k]) % n
    return r, left, v


def inverse(a,n):
    r,l,v = reduce_matrix(a,n)
    assert r == len(a)
    return mul(v,l,n)


class Algebra:
    def __init__(self,n,table,one):
        self.n, self.table, self.one = n,table,one
        self.rank = len(one)

    def product(self,x,y):
        return [sum(xi*yj*term[k] for xi,row in zip(x,self.table)
                    for yj,term in zip(y,row)) % self.n for k in range(self.rank)]

    def branch(self, h):
        n, r = self.n, self.rank
        m = columns([self.product(h,ei) for ei in identity(r)])
        s,l,v = reduce_matrix(m,n)
        if s == 0:
            return 'zero', None
        if s == r:
            return 'unit', vec(v,vec(l,self.one,n),n)
        basis = columns(v)
        ker = basis[s:]
        image = [vec(m,b,n) for b in basis[:s]]
        all_basis = columns(ker+image)
        inv = inverse(all_basis,n)
        if len(ker) <= len(image):
            keep,proj,kind = ker,inv[:len(ker)],'zero-part'
        else:
            keep,proj,kind = image,inv[len(ker):],'unit-part'
        table = [[vec(proj,self.product(a,b),n) for b in keep] for a in keep]
        restricted = Algebra(n,table,vec(proj,self.one,n))
        return kind,(restricted,columns(keep),proj)


def basis(r,n):
    # Uniformly invertible transformations with a known inverse, so constructing
    # the fixture never relies on selecting a favorable modular elimination.
    rng = random.Random(52307+r)
    b,inv = identity(r),identity(r)
    for _ in range(5*r):
        i,j = rng.sample(range(r),2)
        t = rng.choice([-3,-2,-1,1,2,3])
        b[i] = [(x+t*y)%n for x,y in zip(b[i],b[j])]
        for row in inv:
            row[j]=(row[j]-t*row[i])%n
    assert mul(inv,b,n) == identity(r)
    return b,inv


def fixture(p,q,r):
    n=p*q
    b,inv=basis(r,n)
    e=columns(b)
    table=[[vec(inv,[(x*y)%n for x,y in zip(a,bcol)],n) for bcol in e] for a in e]
    return Algebra(n,table,vec(inv,[1]*r,n)),b,inv


def crt(a,b,p,q):
    return a+p*((b-a)*pow(p,-1,q)%q)


def exhaustive():
    counts=Counter()
    for p,q in ((97,101),(1009,1013)):
        n=p*q
        for r in (2,3):
            alg,b,inv=fixture(p,q,r)
            for xmask,ymask in product(range(1<<r),repeat=2):
                x=[(2+i)*((xmask>>i)&1) for i in range(r)]
                y=[(2+i)*((ymask>>i)&1) for i in range(r)]
                h=vec(inv,[crt(a,c,p,q) for a,c in zip(x,y)],n)
                try:
                    what,result=alg.branch(h)
                except Factor as f:
                    factor=f.args[0]
                    assert 1<factor<n and n%factor==0
                    counts['proper factor']+=1
                    if xmask.bit_count()!=ymask.bit_count():
                        counts['unequal rank factors']+=1
                    continue
                assert xmask.bit_count()==ymask.bit_count()
                if what=='zero':
                    assert not any(x+y)
                elif what=='unit':
                    assert alg.product(h,result)==alg.one and all(x+y)
                else:
                    sub,embed,proj=result
                    unit=vec(b,vec(embed,sub.one,n),n)
                    choosezero=what=='zero-part'
                    assert [z%p for z in unit]==[int((a==0)==choosezero) for a in x]
                    assert [z%q for z in unit]==[int((a==0)==choosezero) for a in y]
                    assert sub.rank==min(xmask.bit_count(),r-xmask.bit_count())
                    for a in identity(sub.rank):
                        assert sub.product(sub.one,a)==a
                        for c in identity(sub.rank):
                            assert vec(embed,sub.product(a,c),n)==alg.product(vec(embed,a,n),vec(embed,c,n))
                    hh=vec(proj,h,n)
                    if choosezero:
                        assert not any(hh)
                    else:
                        assert sub.branch(hh)[0]=='unit'
                    if xmask!=ymask:
                        counts['equal rank different supports restricted']+=1
                counts[what]+=1
    assert counts['equal rank different supports restricted'] and counts['unequal rank factors']
    return dict(counts)


def halving():
    p,q=1009,1013
    n=p*q
    alg,b,inv=fixture(p,q,8)
    project=inv
    expand=b
    ranks=[8]
    while alg.rank>1:
        relevant=[i for i,val in enumerate(vec(expand,alg.one,n)) if val]
        half=len(relevant)//2
        values=[int(i in relevant[half:]) for i in range(8)]
        h=vec(project,values,n)
        kind,(alg,keep,proj)=alg.branch(h)
        assert kind=='zero-part'
        project=mul(proj,project,n)
        expand=mul(expand,keep,n)
        ranks.append(alg.rank)
    try:
        alg.branch(vec(project,[crt(0,1,p,q)]*8,n))
    except Factor as f:
        assert f.args==(p,)
        return dict(ranks=ranks,verified_final_factor=p,n=n)
    raise AssertionError('expected proper gcd')


if __name__=='__main__':
    print(json.dumps(dict(exhaustive=exhaustive(),halving=halving()),indent=2,sort_keys=True))
