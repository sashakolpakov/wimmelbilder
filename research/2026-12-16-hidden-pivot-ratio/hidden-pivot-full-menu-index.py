"""Exactly compute the homogeneous full-menu cost and cross-check the native cusp overlap."""
from fractions import Fraction
from math import cos,log,pi
import json
from pathlib import Path

def minimum_by_convergents(p,a):
    hi,lo=p,min(a,p-a)
    qprev,q=0,1
    best=lo
    while lo:
        if q<=p//2:best=min(best,q*lo)
        k,nxt=divmod(hi,lo)
        hi,lo=lo,nxt;qprev,q=q,k*q+qprev
    return best

def direct(p,a):
    return min(h*min(h*a%p,p-h*a%p) for h in range(1,1+p//2))

def main():
    release=[]
    for p in [17,37,67,127,257,509,1009,4099,16381,65537,262147]:
        costs=[minimum_by_convergents(p,i) for i in range(1,p)]
        for i in (range(1,p) if p<=509 else [17,p//3,p//2,p-1]):
            assert costs[i-1]==direct(p,i)
        moment=Fraction(sum(u*u for u in costs),p*p*(p-1))
        row=dict(ell=p,sum_integer_min_squared=str(sum(u*u for u in costs)),
                 mean_D_squared=float(moment),mean_D_squared_times_log_squared=float(moment)*log(p)**2)
        if p<=1009:
            # 1-cos(2*pi*(x+0.5)/ell) is the exactly positioned ideal cusp.
            w=[1-cos(2*pi*(i+.5)/p) for i in range(p)];z=sum(w[1:])
            w=[v*(p-1)/z for v in w]
            A=sum(min(w[i]*w[r*i%p] for i in range(1,p)) for r in range(1,p))/(p-1)
            row['ideal_pair_overlap']=A;row['overlap_times_ell_squared_log_squared']=A*(p*log(p))**2
        release.append(row)
    Path(__file__).with_suffix('.json').write_text(json.dumps(release,indent=1)+'\n')
    print([(d['ell'],round(d['mean_D_squared_times_log_squared'],4)) for d in release])
if __name__=='__main__':main()
