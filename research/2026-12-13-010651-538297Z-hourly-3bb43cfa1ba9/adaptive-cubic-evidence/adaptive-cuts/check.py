from collections import Counter
from itertools import product
from math import gcd
import json
import numpy as np
from flint import fmpz_mod_poly_ctx


def product_polynomial(ctx, keys):
    x = ctx.gen()
    layer = [x-key for key in keys]
    while len(layer) > 1:
        layer = [layer[i]*layer[i+1] for i in range(0,len(layer)-1,2)] + (layer[-1:] if len(layer)%2 else [])
    return layer[0]


def screen(n, r, u, v, A, B, stats):
    assert gcd(n, u*v*r*2) == 1 and A > 0 and B > 0
    xs = sorted({u*i % n for i in range(1-A,A)})
    keys = set(xs)
    P = product_polynomial(fmpz_mod_poly_ctx(n), xs)
    for c in (0,2*r,-2*r):
        ys = sorted({(c-v*j) % n for j in range(1-B,B)})
        vals, ders = P.multipoint_evaluate(ys), P.derivative().multipoint_evaluate(ys)
        stats['evaluated_keys'] += len(ys)
        for y,val,der in zip(ys,vals,ders):
            if y in keys:
                val = der
                stats['identical_keys'] += 1
            g = gcd(n,int(val))
            if g == 1:
                continue
            if g < n:
                return g
            stats['whole_product_scans'] += 1
            for x in xs:
                if x != y:
                    g = gcd(n,x-y)
                    if 1 < g < n:
                        return g
            raise AssertionError('nonunit product without a remaining nonunit')
    return None


def cube(n,u,v,A,B):
    return {(u*i+v*j)%n for i,j in product(range(1-A,A),range(1-B,B))}


def roots(n,r):
    return [x for x in range(n) if (x*x-r*r)%n==0]


def small():
    stats = Counter()
    for n in (35,77,143):
        for r in range(1,n):
            if gcd(n,r)>1: continue
            rs=roots(n,r)
            other={(x-y)%n for x,y in product(rs,repeat=2)}-{0,2*r%n,(-2*r)%n}
            for u,v in ((1,2),(2,3),(1,1)):
                for A,B in ((1,1),(2,2),(4,3),(8,4)):
                    spectrum=cube(n,u,v,A,B)
                    exact=any(1<gcd(n,h-c)<n for h in spectrum for c in (0,2*r,-2*r))
                    got=screen(n,r,u,v,A,B,stats)
                    assert (got is not None)==exact
                    if got: assert 1<got<n and n%got==0
                    else: assert not (spectrum & other)
                    stats['factor' if got else 'clear']+=1
    return dict(stats)


def density(n):
    j=np.arange(n)
    rs=roots(n,1)
    assert len(rs)==4
    M=n*n
    alpha={s:np.exp(2j*np.pi*((3*s-s**3)*pow(2,-1,M)%M)/M) for s in rs}
    f=np.abs(sum(alpha[s]*np.exp(2j*np.pi*((s*j)%n)/n) for s in rs))**2/(4*n)
    nu=(1+0.5*np.real(alpha[1]*np.conj(alpha[n-1])*np.exp(2j*np.pi*((2*j)%n)/n)))/n
    assert max(abs(f.sum()-1),abs(nu.sum()-1))<1e-8
    return f,nu


def collision_probability(n,H,K):
    s=np.arange(n)
    prob=np.empty(n)
    prob[0]=H/n
    prob[1:]=np.sin(np.pi*H*s[1:]/n)**2/(n*H*np.sin(np.pi*s[1:]/n)**2)
    distance=np.minimum(s,n-s)
    # Integer bin lengths for maps x -> floor(K*x/n), all <= n/2 here.
    length=[((i+1)*n+K-1)//K-(i*n+K-1)//K for i in range(K)]
    mismatch=sum(np.minimum(distance,ell) for ell in length)/n
    assert abs(prob.sum()-1)<1e-8
    return float(prob@mismatch)


def joint():
    examples=[]
    for n in (101*103,1009*1013):
        f,nu=density(n)
        diff=np.fft.fft(f-nu)
        j=np.arange(n)
        for u,v in ((1,3),(2,5),(1,34)):
            i=(u*j%n)*7//n
            k=(v*j%n)*4//n
            bins=i*4+k
            adaptive=i*2+(k<=i%4)
            def tv(labels):
                return np.abs(np.bincount(labels,weights=f-nu)).sum()/2
            joint_tv,adaptive_tv=tv(bins),tv(adaptive)
            assert adaptive_tv<=joint_tv+1e-8
            for A,B in ((4,2),(16,5),(64,12)):
                got=screen(n,1,u,v,A,B,Counter())
                val=dict(n=n,strides=[u,v],bandwidths=[A,B],factor=got)
                if got is None:
                    assert max(abs(diff[h]) for h in cube(n,u,v,A,B))<1e-8
                    bound=5.5*(collision_probability(n,A,7)+collision_probability(n,B,4))
                    assert joint_tv<=bound+1e-8
                    val.update(joint_tv=round(joint_tv,10),adaptive_tv=round(adaptive_tv,10),leakage_bound=round(bound,10))
                examples.append(val)
    return examples


def large():
    p,q=2**61-1,2**89-1
    n=p*q
    answers=[]
    for v in (313,p+19):
        stats=Counter()
        g=screen(n,1,1,v,256,256,stats)
        assert (v==313 and g is None) or (v!=313 and g is not None and 1<g<n and n%g==0)
        answers.append(dict(n=n,strides=[1,v],bandwidth=256,factor=g,stats=dict(stats)))
    return answers


if __name__=='__main__':
    print(json.dumps(dict(small=small(),joint=joint(),large=large()),sort_keys=True,indent=2))
