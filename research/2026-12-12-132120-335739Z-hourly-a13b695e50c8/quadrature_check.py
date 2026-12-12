"""Independent finite check of word probabilities, cubic resonances, and cyclic reflection."""
from itertools import product
from fractions import Fraction
from math import log, pi
import numpy as np


def power(t):
    return ((1+np.cos(2*pi*t))/2)**2


def states(a,b):
    mapped = {}
    for digits in product((-1,0,1), repeat=len(a)):
        u = sum(h*x for h,x in zip(a,digits))
        v = sum(h*x for h,x in zip(b,digits))
        if u in mapped and mapped[u]!=v:
            return None
        mapped[u]=v
    return set(mapped.items())


def exact_word_check(a,b,p,q,K,ell,r):
    alpha = log(p)/log(p*q)
    A = sum(abs(x) for x in a)
    aa = np.array(a)
    bb = np.array(b)
    terms = states(a,b)
    assert terms is not None
    modes = {(u-v,x-y) for u,x in terms for v,y in terms}
    jump = 4*A+1
    H = 2*max(abs(u+jump*v) for u,v in modes)+1
    m = np.arange(H)
    indices = np.arange(r,K,ell)
    weights = np.zeros(H, dtype=np.complex128)
    for u,v in sorted(modes):
        moment = np.mean(np.exp(2j*pi*((u*indices+v)*alpha)))
        weights += moment*np.exp(-2j*pi*(u+jump*v)*m/H)/H
    assert np.max(abs(weights.imag)) < 1e-12
    assert np.min(weights.real)>0 and abs(sum(weights.real)-1)<1e-12
    synthetic = power(np.outer(m/H,aa+jump*bb))
    true = power(np.outer(indices*alpha,aa)+bb*alpha)
    err = 0
    for row in product((0,1),repeat=len(a)):
        mask=np.array(row,dtype=bool)
        s=np.prod(np.where(mask,synthetic,1-synthetic),axis=1)
        t=np.prod(np.where(mask,true,1-true),axis=1)
        err=max(err,abs(np.dot(weights.real,s)-np.mean(t)))
    return len(modes),H,err


def cubic_dc(a):
    h={-2:Fraction(1,16),-1:Fraction(1,4),0:Fraction(3,8),
       1:Fraction(1,4),2:Fraction(1,16)}
    by_shift={}
    for i,j,k in product(h, repeat=3):
        if a[0]*i+a[1]*j+a[2]*k==0:
            by_shift[k]=by_shift.get(k,Fraction(0))+h[i]*h[j]*h[k]
    return by_shift


def reflection(p,q,K):
    alpha=log(p)/log(p*q)
    J=np.arange(K)
    raw=np.mean(power(J*alpha)*power(((-J)%K)*alpha))
    ck=np.cos(2*pi*K*alpha)
    dc=9/64+ck/8+(2*ck**2-1)/128
    delta=(1-power(K*alpha))/K
    # Finite geometric products using the unwrapped partner K-J, then repair J=0.
    h={-2:1/16,-1:1/4,0:3/8,1:1/4,2:1/16}
    remainder=0j
    for i,j in product(h,repeat=2):
        d=i-j
        if d:
            z=np.exp(2j*pi*d*alpha)
            remainder+=h[i]*h[j]*np.exp(2j*pi*j*K*alpha)*(-np.expm1(2j*pi*d*alpha*K))/(K*(1-z))
    return abs(raw-(dc+remainder.real+delta)),abs(raw-dc)


if __name__=='__main__':
    for a,b in [((1,3,9),(2,-1,3)),((1,4,5),(0,3,3)),
                ((1,2,9,9),(1,2,-1,-1)),((1,-2,7),(1,-2,1))]:
        print('quadrature',a,b,exact_word_check(a,b,1009,1877,4099,3,1))
    assert states((1,3,5),(0,0,1)) is None
    d=cubic_dc((1,3,5))
    assert d=={0:Fraction(27,512),1:Fraction(1,128),-1:Fraction(1,128)}
    print('incompatible triple (1,3,5), exact all-ones constant coefficients',d)
    errors=[reflection(p,q,B) for p,q in [(101,149),(1009,1877),(10007,12203)]
            for B in [2000,2001,4096,4097]]
    print('reflection: fitted finite formula max error',max(x for x,y in errors),
          'constant approximation max error',max(y for x,y in errors))
