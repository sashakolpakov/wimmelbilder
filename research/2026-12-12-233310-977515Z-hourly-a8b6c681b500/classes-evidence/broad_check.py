from fractions import Fraction
from math import isqrt
import json
m=2**46
D=65536
sigma=isqrt(m)//2
assert sigma**2==m//4
out=[]
for s in [1,2,4,8]:
    assert D%s==0
    # For q=D or s, all q-1 nonconstant Fourier modes have size
    # at most exp(-2m/q²) <= 2^(-floor(2m/q²)).
    # Use their uniform absolute sum to bound q*Pr[K=c mod q].
    eps=Fraction(1,2**100)
    for q in (D,s):
        assert (2*m)//(q*q) >= 100+q.bit_length()
    # Orthogonality leaves only K=1 mod s, with nonzero weight s².
    # On any included class, the conditional mass divided by (s/D)
    # falls in [(1-eps)/(1+eps), (1+eps)/(1-eps)].
    lo=(1-eps)/(1+eps)
    hi=(1+eps)/(1-eps)
    bound=512*s*s*(Fraction(1,D)+Fraction(1,sigma))
    assert bound<1 and hi*Fraction(s,D)<bound
    assert 1-lo < 2**-98 and hi-1<2**-98
    out.append(dict(frequencies=s,included_classes=D//s,excluded_classes=D-D//s,
                    class_mass_reference=str(Fraction(s,D)),universal_bound=str(bound),
                    relative_error_less_than_two_to_minus=98))
print(json.dumps(dict(binomial_trials=m,modulus=D,rows=out),indent=2,sort_keys=True))
