"""Preregistered 239-bit large-arm control. Requires python-flint."""
import json
from math import gcd
from random import Random
from flint import fmpz
from quotient import parameters,chi
from shell import raw_at


def main():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    ell=(1<<72)+3
    while not fmpz(ell).is_prime():
        ell+=4
    e,d=parameters(n,ell)
    assert gcd(n,ell)==1
    cases={"public_regular":(1+d)%ell,"empty":next(c for c in range(ell) if chi(c*c-4*d,ell)==-1),
           "planted_exception":(-p-e*q)%ell}
    ans={}
    for name,c in cases.items():
        value,counts=raw_at(n,ell,c,Random(12121758))
        if name=="public_regular":
            assert value==(1 if Random(12121758).getrandbits(1) else -1)
            assert counts["branch"]=="clear" and (c+p+e*q)%ell
        if name=="empty":
            assert value is None and counts["branch"]=="empty"
        if name=="planted_exception":
            assert value==0 and counts["verified_factor"]==p
            assert counts["LLL_blocks"]>=1 and counts["scalar_gcd_sites"]==0
        ans[name]=dict(c=c,value=value,**counts)
    return dict(input_bits=n.bit_length(),ell=ell,epsilon=e,cases=ans)


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
