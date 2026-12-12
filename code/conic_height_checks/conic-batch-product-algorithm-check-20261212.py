"""Small exact tests of ring-safe polynomial blocks and whole-modulus leaf handling."""
from math import gcd, isqrt, prod
from itertools import product
from pathlib import Path
import json, hashlib

def value(f,x,N):
    r=0
    for a in reversed(f):r=(r*x+a)%N
    return r

def mul(f,g,N):
    h=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g):h[i+j]=(h[i+j]+a*b)%N
    return h

def shift(f,a,N):
    # Horner composition, valid over every residue ring.
    h=[0]
    for c in reversed(f):
        h=mul(h,[a,1],N);h[0]=(h[0]+c)%N
    while len(h)>1 and h[-1]==0:h.pop()
    return h

def monic_rem(f,g,N):
    assert g[-1]%N==1
    r=[a%N for a in f]
    while len(r)>=len(g):
        c=r[-1];off=len(r)-len(g)
        for i,b in enumerate(g):r[off+i]=(r[off+i]-c*b)%N
        r.pop()
    return r or [0]

def points_tree(xs,N):
    if len(xs)==1:return ([-xs[0]%N,1],None,None,xs[0])
    m=len(xs)//2;a=points_tree(xs[:m],N);b=points_tree(xs[m:],N)
    return (mul(a[0],b[0],N),a,b,None)

def eval_tree(f,t,N):
    r=monic_rem(f,t[0],N)
    if t[1] is None:return [r[0]]
    return eval_tree(r,t[1],N)+eval_tree(r,t[2],N)

def block_product(f,a,L,N):
    if L==0:return 1
    b=isqrt(L)
    if b*b<L:b+=1
    P=[1]
    for i in range(b):P=mul(P,shift(f,i,N),N)
    q=L//b
    vals=eval_tree(P,points_tree([a+j*b for j in range(q)],N),N)
    z=prod(vals)%N
    for j in range(q*b,L):z=z*value(f,a+j,N)%N
    return z

def first_nonunit(f,a,L,N):
    if L==0 or gcd(block_product(f,a,L,N),N)==1:return None
    if L==1:return a
    m=L//2
    x=first_nonunit(f,a,m,N)
    return x if x is not None else first_nonunit(f,a+m,L-m,N)

def factor_or_none(f,a,L,N):
    assert 0<=L<N
    f=[c%N for c in f]
    while f and not f[-1]:f.pop()
    if not f or L==0:return None
    g=gcd(f[-1],N)
    if 1<g<N:return g
    if len(f)==1:return None
    g=gcd(block_product(f,a,L,N),N)
    if g==1:return None
    if 1<g<N:return g
    j=first_nonunit(f,a,L,N)
    assert j is not None
    g=gcd(value(f,j,N),N)
    if 1<g<N:return g
    assert g==N
    if len(f)==2:
        for aa,ll in ((a,j-a),(j+1,a+L-j-1)):
            ii=first_nonunit(f,aa,ll,N)
            if ii is not None:
                gg=gcd(value(f,ii,N),N)
                assert 1<gg<N
                return gg
        return None
    q=[0]*(len(f)-1);q[-1]=f[-1]
    for k in range(len(q)-2,-1,-1):q[k]=(f[k+1]+j*q[k+1])%N
    assert (f[0]+j*q[0])%N==0
    g=factor_or_none([-j,1],a,L,N)
    return g if g is not None else factor_or_none(q,a,L,N)

ring_cases=0
for N in (9,15,25,27,35):
    for f in ([1,0,1],[0,3,1],[6,2,3],[-1,0,0,1]):
        for a in (-4,0,7):
            for L in (1,7,16,33,65):
                z=block_product(f,a,L,N)
                assert z==prod(value(f,a+j,N) for j in range(L))%N
                ring_cases+=1

count=proper_promises=certified_empty=additional_factors=0
for N in (9,15,21,25,27,33,35,45,49,65,77,91):
    for degree in range(4):
        for f in product((-1,0,1,2),repeat=degree+1):
            for a in (-5,0,7):
                for L in sorted({1,2,7,min(N-1,32)}):
                    promise=any(1<gcd(value(f,a+j,N),N)<N for j in range(L))
                    g=factor_or_none(f,a,L,N)
                    count+=1;proper_promises+=promise
                    if g is None:
                        assert not promise
                        certified_empty+=1
                    else:
                        assert 1<g<N and N%g==0
                        additional_factors+=not promise
out=Path('/tmp/conic-batch-product-algorithm-check-20261212.json')
d={'ring_safe_block_cases':ring_cases,'factor_or_no_proper_leaf_cases':count,
 'proper_leaf_promises':proper_promises,'no_factor_returns_with_verified_absent_proper_leaf':certified_empty,
 'verified_factors_even_without_original_proper_leaf':additional_factors,
 'all_checks_passed':True,'scope':'Exact finite consistency check, not an asymptotic rate. Naive polynomial convolution realizes the algebra of the ring-safe fast algorithm; timing is not used as evidence.'}
out.write_text(json.dumps(d,indent=2)+'\n')
print(json.dumps(d,indent=2))
print(len(out.read_bytes()),hashlib.sha256(out.read_bytes()).hexdigest())
