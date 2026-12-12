"""Compare both sampler paths with a same-threshold verifier using fixture factors."""
from importlib import import_module
from random import Random
from fractions import Fraction
from mpmath import mp
from flint import arb, ctx
from sympy import isprime

from check import sample, exact_cdf


class Word:
    def __init__(self, value, bits):
        self.value, self.bits = value, bits
    def getrandbits(self, count):
        assert count <= self.bits
        self.bits -= count
        chunk, self.value = divmod(self.value, 1<<self.bits)
        return chunk


rng=Random(415042)
ctx.prec=256
mp.dps=80
passed=0
branch_counts=[0,0]
max_literal_error=mp.mpf(0)
for p,q in [(101,149),(1009,1877),(10007,12203)]:
    assert isprime(p) and isprime(q)
    n=p*q
    for a,s in [(3,263),(3,10**32+1),(2,0)]:
        # Literal summation checks the finite geometric comparator independently.
        alpha=mp.log(p)/mp.log(n)
        power=lambda j: (1+mp.cos(2*mp.pi*j*alpha))**2/4
        probs=[mp.mpf(0)]*4
        J=range(2,160,3)
        for j in J:
            x,y=power(j),power(a*j+s)
            for i,v in enumerate([(1-x)*(1-y),(1-x)*y,x*(1-y),x*y]):
                probs[i]+=v/len(J)
        literal=[sum(probs[:i]) for i in (1,2,3)]
        c=exact_cdf(n,p,a,s,160,3,2,220)
        max_literal_error=max(max_literal_error,*[abs(mp.mpf(float(x))-y) for x,y in zip(c,literal)])
        K=2*(int(n**.5)+1)*n.bit_length()
        cdf=exact_cdf(n,p,a,s,K,3,2,220)
        for _ in range(180):
            raw=rng.getrandbits(256)
            w=Word(raw,256)
            label,gate=sample(n,a,s,K,3,2,w)
            lower=arb(raw)/arb(2)**256
            upper=arb(raw+1)/arb(2)**256
            assert all(upper < x or lower > x for x in cdf)
            assert sum(lower>x for x in cdf)==label
            passed+=1
            branch_counts[int(gate)]+=1
print('same-threshold labels verified',passed, 'fast and factor paths',branch_counts)
print('max literal discrepancy at float reporting precision',float(max_literal_error))
