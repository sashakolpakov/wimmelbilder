"""Certify disagreement using intervals for each unknown relaxed minimum."""
from fractions import Fraction as Q
from math import gcd,isqrt,prod
from random import Random
import json
from balanced_relaxed import construct
from literal_wide import floor_cuberoot,front,nextprime,prime


def main():
    p,q=(1<<255)-19,(1<<256)-(1<<32)-977
    n=p*q
    ds=[1]
    primes,split=front(n,Random(202612121404))
    assert split is None
    for a in primes:
        ds += [v*a for v in ds]
    D=prod(primes)
    S=Q(n,D)
    H=floor_cuberoot(n)
    L=n.bit_length()
    G=L**5
    width=int(S/G)
    small=[v for v in range(2,4097) if prime(v)]
    groups=[]
    centers=[]
    for lo,hi in ((80,85),(160,170),(320,340)):
        lower=-(-lo*n//(1000*D))
        mid=(lo+hi)*n//(2000*D)
        start=lower+(mid-lower)//width*width
        centers.append(Q(start)/S)
        rows=[]
        for frac in (1,3):
            ell=nextprime(start+frac*width//4)
            assert start<=ell<start+width and gcd(ell,n*D)==1
            x=Q(ell)/S
            k=ell*D
            a=max(t for t in ds if 25*t*t<=16*k)
            candidates=[construct(n,D,ell,a,31,7,small,power=t) for t in range(4,11)]
            w=min((z for z in candidates if z['below_cube_root']),key=lambda z:sum(z['actuated']))
            # Every positive pair in the native strip exceeds the lower bound,
            # while the public admitted witness gives the upper bound.
            relaxed=[isqrt(4*k*(n-H)),sum(w['actuated'])]
            assert relaxed[0]<=relaxed[1]
            label=min(e*g*ell+n*D//(e*g) for e in ds for g in (1,p,q,n))
            rows.append((x,label,relaxed,isqrt(4*k*n)))
        groups.append(rows)
    def line(group,column):
        a,b=group
        slope=(b[column]-a[column])/(b[0]-a[0])
        return slope,a[column]-slope*a[0]
    results=[]
    for i,j in ((0,1),(0,2),(1,2)):
        crossings=[]
        for col in (1,3):
            sa,ba=line(groups[i],col); sb,bb=line(groups[j],col)
            crossings.append((bb-ba)/(sa-sb))
        z=centers[i]*centers[j]*G**2
        base=Q(isqrt(z.numerator//z.denominator),G)
        probes=[('reference midpoint', Q(round(sum(crossings)*5*G),10*G)),
                ('public left',base-Q(2000,G)),('public right',base+Q(2000,G))]
        for label,probe in probes:
            true=Q(0); low=Q(0); high=Q(0); norm=Q(0)
            for ix,sign in ((i,1),(j,-1)):
                a,b=groups[ix]
                t=(probe-a[0])/(b[0]-a[0])
                for coef,row in zip((sign*(1-t),sign*t),groups[ix]):
                    norm+=abs(coef); true+=coef*row[1]
                    l,u=sorted(coef*v for v in row[2])
                    low+=l; high+=u
            assert low<=high
            results.append(dict(bands=[i+1,j+1],method=label,probe=str(probe),
                                widths=[str(x) for x in crossings],
                                true_sign=(true>0)-(true<0),
                                relaxed_sign=(low>0)-(high<0),
                                signed_disagreement=(true>0 and high<0 or true<0 and low>0),
                                true_margin_above_tolerance=abs(true)**4>norm**4*n**3))
    print(json.dumps(dict(n=n,D=D,H=H,results=results),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
