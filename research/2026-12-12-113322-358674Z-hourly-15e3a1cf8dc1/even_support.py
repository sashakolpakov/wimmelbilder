"""Constructed even-support panels, supplementary to the first menu."""
from fractions import Fraction as F
import json
from check import hist, sign, units


def run():
    rows=[]
    for n in (105,315):
        words=[1,2,31,62]; us=units(n); D=15
        den=sum(sum(hist(n,a)[(1-x*x)%n] for x in range(n)) for a in words)
        informative=sum(sign(w,3)*sign(w,5)<0 for w in us)
        assert 2*informative==len(us)
        ratios=[]
        for c in (0,21):
            count=sum(1 for a in words for y in range(n) for z in range(n)
                      if ((-c*y)**2+y*y-a*z*z-1)%n==0)
            r=F(n*count,den)
            assert r==(1 if c==0 else F(7,8))
            if c:
                for e in (F(-1,16*n),F(1,16*n)):
                    assert round(n*(1-r-e)/(1+r+e))==n//D
            ratios.append(str(r))
        rows.append(dict(n=n,ratios=ratios,informative_unit_norms=informative))
    print(json.dumps(rows,indent=2))


if __name__=="__main__":
    run()
