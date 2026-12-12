"""Exact finite coherent-orbit likelihoods. Named primes are fixture data."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd,prod


def chi(x,p):
    x%=p
    return 0 if not x else (1 if pow(x,(p-1)//2,p)==1 else -1)


def order(u,p):
    x=1
    for r in range(1,p):
        x=x*u%p
        if x==1:return r
    raise AssertionError('fixture input must be a nonzero field element')


def phi(r):
    return sum(gcd(x,r)==1 for x in range(1,r+1))


def block_weight(p,signs):
    if len(set(signs))>1:return F(1,p)
    return F(1+(p-1)*2**(len(signs)-1),p)


def weight_order(p,k,signs,r):
    return prod(block_weight(p,tuple(signs[i] for i in range(k) if i%r==a))
                for a in range(min(r,k)))


def weight_parent(p,k,signs,u):
    blocks={}
    for i in range(k):blocks.setdefault(pow(u,i+1,p),[]).append(signs[i])
    return prod(block_weight(p,s) for s in blocks.values())


@lru_cache(None)
def local(p,k,signs):
    assert len(signs)==k and all(s in (-1,1) for s in signs)
    short=sum(phi(r) for r in range(1,k) if (p-1)%r==0)
    generic=F(p-1-short,p-1)
    by_order={r:F(phi(r),p-1)*weight_order(p,k,signs,r)
              for r in range(1,k) if (p-1)%r==0}
    z=generic+sum(by_order.values(),F(0))
    alpha=by_order[1]/z
    generic_post=generic/z
    return {'Z':z,'alpha':alpha,'generic':generic,'generic_post':generic_post,
            'short':1-generic_post,'by_order':{r:w/z for r,w in by_order.items()}}


def direct_global(parts,k,words):
    n=prod(p**e for p,e in parts)
    masses={}
    for u in range(1,n):
        if gcd(u,n)!=1:continue
        masses[u]=prod(weight_parent(p,k,words[p],u%p) for p,e in parts)
    total=sum(masses.values(),F(0))
    z=prod(local(p,k,words[p])['Z'] for p,e in parts)
    assert total/len(masses)==z
    split=sum(w for u,w in masses.items() if 1<gcd(u-1,n)<n)/total
    simultaneous=sum(w for u,w in masses.items()
                     if all(order(u%p,p)<k for p,e in parts))/total
    generic=sum(w for u,w in masses.items()
                if all(order(u%p,p)>=k for p,e in parts))/total
    predicted=1-prod(1-local(p,k,words[p])['alpha'] for p,e in parts)-prod(
        local(p,k,words[p])['alpha']/p**(e-1) for p,e in parts)
    assert split==predicted
    assert generic==prod(local(p,k,words[p])['generic_post'] for p,e in parts)
    assert simultaneous==prod(local(p,k,words[p])['short'] for p,e in parts)
    return {'n':n,'split':split,'simultaneous_short':simultaneous,'generic':generic,
            'pure_extraction':{p:sum(w for u,w in masses.items() if gcd(u-1,n)==p**e)/total for p,e in parts}}


def stringify(x):
    if isinstance(x,F):return str(x)
    if isinstance(x,dict):return {str(k):stringify(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [stringify(v) for v in x]
    return x
