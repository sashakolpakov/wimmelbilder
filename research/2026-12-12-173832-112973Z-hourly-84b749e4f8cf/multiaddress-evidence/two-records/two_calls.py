from cmath import exp
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, pi
import json


def transform(weights, character, modulus):
    return sum(float(w)*exp(2j*pi*(v*character%modulus)/modulus) for v,w in weights.items())


def run():
    # Products nC are large enough here to separate the amplitude from its error.
    tests = ((25,5),(35,5),(49,7),(77,7),(125,5))
    total = 0
    worst = 0
    bound_fraction = 0
    for n,p in tests:
        C = next(a for a in range(n**3,2*n**3,2) if all(a%i for i in range(2,isqrt(a)+1)))
        assert gcd(n,C)==1
        assert all(C%i for i in range(2,int(C**.5)+1))
        s = (p-1)//2
        ws = Counter(i-j for i in range(s-1) for j in range(s))
        weights = {w:Fraction(v,s*(s-1)) for w,v in ws.items()}
        reference = Fraction(2*s-1,3*s*(s-1))
        assert sum(v*v for v in weights.values())==reference
        target = (p*reference-1)/(p-1)
        units = [i for i in range(1,n) if gcd(i,n)==1]
        inv = pow(p,-1,C)
        alpha = sum(transform(weights,-2*(b+n)*inv,C)*transform(weights,-2*b*inv,C).conjugate() for b in units)/len(units)
        worst = max(worst,abs(float(target)-alpha))
        bound_fraction = max(bound_fraction,abs(float(target)-alpha)/(n/C))
        assert abs(float(target)-alpha) < 12*pi*n/C
        for r in (0,1,n//3,C//2):
            addr = {(inv*(r-2*w))%C:v for w,v in weights.items()}
            assert len(addr)==len(weights)
            a = sum(transform(addr,b+n,C)*transform(addr,b,C).conjugate() for b in units)/len(units)
            assert abs(a-alpha*exp(2j*pi*(r*(n//p)%C)/C)) < 2e-13
            total += len(units)
    return dict(native_moduli=len(tests),physical_residue_unit_addresses=total,maximum_absolute_amplitude_error=round(worst,12),maximum_error_in_n_over_C_units=round(bound_fraction,12))

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
