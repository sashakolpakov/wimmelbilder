"""Literal native and masked Fourier sums, using certified complex balls."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
import json
from flint import arb, acb, fmpq, ctx
from gauss_sampler import character


def floor_sum(count, modulus, slope, intercept):
    a, slope = divmod(slope,modulus)
    b, intercept = divmod(intercept,modulus)
    result = a*count*(count-1)//2 + b*count
    while True:
        a, slope = divmod(slope,modulus)
        b, intercept = divmod(intercept,modulus)
        result += a*count*(count-1)//2 + b*count
        top = slope*count+intercept
        if top < modulus:
            return result
        count,intercept = divmod(top,modulus)
        slope,modulus = modulus,slope


def real(x):
    x=F(x)
    return arb(fmpq(x.numerator,x.denominator))


@lru_cache(None)
def root(x):
    x = F(x) % 1
    return acb(fmpq(2*x.numerator,x.denominator)).exp_pi_i()


@lru_cache(None)
def geometric(alpha,length):
    return sum((root(F(j)*alpha % 1) for j in range(length)), acb(0))


def check():
    out = dict(written_cases=0,positive_masks=0,zero_masks=0,
               near_terms=0,far_terms=0,zero_near_frequencies=0,
               exact_resonances=0,nearest_integer_ties=0)
    eps=arb(2)**-125
    for p,P,m,hstep,i0 in product((3,5,7,11,29),(5,8,13,20),(4,17,43),
                                   (-3,1,4),(0,3)):
      for low,high in [(0,P//2),(P-2,P)]:
        out['written_cases']+=1
        count=floor_sum(m,P,hstep,i0+P-low)-floor_sum(m,P,hstep,i0+P-high)
        indices=[j for j in range(m) if low<=(hstep*j+i0)%P<high]
        assert count==len(indices)
        if not count:
            out['zero_masks']+=1
            continue
        out['positive_masks']+=1
        signed=sum(character(-7-2*j,p) for j in indices)
        bp=(-7*pow(-2,-1,p))%p
        tau=arb(p).sqrt()*(acb(1) if p%4==1 else acb(0,1))
        full=arb(0)
        for t in range(P):
            coeff = root(F(t*i0,P))*sum((root(F(-t*x,P)) for x in range(low,high)),acb(0))/P
            at=F(t*hstep,P)
            nearest=(-p*at+F(1,2))//1
            k0=nearest%p
            if (-p*at).denominator==2:
                out['nearest_integer_ties']+=1
            for h in range(p):
                freq = (F(h,p)+at)%1
                signal=character(-2,p)*character(h,p)*(coeff*root(F(h*bp,p))*geometric(freq,m)/tau).real/count
                full += signal
                z=(h-k0)%p
                dist=min(z,p-z)
                if not dist:
                    out['near_terms']+=1
                    if h==0:
                        out['zero_near_frequencies']+=1
                    bound=abs(coeff)*m/(arb(p).sqrt()*count)
                else:
                    out['far_terms']+=1
                    bound=abs(coeff)*arb(p).sqrt()/(count*dist)
                if not freq:
                    out['exact_resonances']+=1
                assert abs(signal)<=bound+eps
        assert (full*count).contains(signed)
        assert (full*count).rad()<arb(2)**-90
    return out


with ctx.workprec(190):
    print(json.dumps(check(),indent=2,sort_keys=True))
