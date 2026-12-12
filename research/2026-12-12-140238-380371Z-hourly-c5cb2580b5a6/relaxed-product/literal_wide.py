"""Independent literal wide-front and unbiased eligible-cell packet control."""
from fractions import Fraction as Q
from math import ceil, floor, gcd, isqrt, prod
from random import Random
import json
from flint import fmpz
from decoder import (Inconclusive,crossing_box,factor_in_box,six_reading_box,
                     sign_crossings)


def prime(x):
    return bool(fmpz(x).is_prime())


def nextprime(x):
    z=x|1
    while not prime(z):
        z+=2
    return z


def floor_cuberoot(x):
    lo,hi=0,1<<((x.bit_length()+2)//3)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**3<=x:
            lo=mid
        else:
            hi=mid
    return hi if hi**3<=x else lo


def front(n,rng):
    A=9867
    ps=[3,5,7,11,13,17,19,23,29,31,37]
    D=prod(ps)
    cap=floor_cuberoot(n*n)
    while D*D < A*A*n:
        R=min(D//(2*A*A),cap//D)
        while True:
            r=rng.randrange((R+1)//2,R+1)
            if prime(r) and r not in ps:
                break
        if gcd(r,n)>1:
            return ps,gcd(r,n)
        ps.append(r)
        D*=r
    assert D**3<=n*n
    return ps,None


def packet(n,D,rng):
    L=n.bit_length()
    S=Q(n,D)
    h=floor(S/L**5)
    assert h>=1
    rows=[]
    for left,right in ((Q(8,100),Q(85,1000)),(Q(16,100),Q(17,100)),(Q(32,100),Q(34,100))):
        lo,hi=ceil(S*left),floor(S*right)
        cells=(hi-lo+h)//h
        for tries in range(1,2_000_001):
            index=rng.randrange(cells)
            base=lo+index*h
            a,b=sorted((base+rng.randrange(h),base+rng.randrange(h)))
            if (b>hi or a==b or (b-a)*L**3<h
                or not prime(a) or not prime(b) or D%a==0 or D%b==0):
                continue
            if gcd(a*b,n)>1:
                return h,rows,gcd(a*b,n)
            assert left<=Q(a)/S<Q(b)/S<=right
            assert (a-lo)//h==(b-lo)//h==index
            rows.append({"p":a,"q":b,"cell":index,"cell_left":base,"trials":tries,
                         "spacing":b-a,"eligible_cells":cells})
            break
        else:
            raise RuntimeError("announced public proposal cap exhausted")
    return h,rows,None


def main():
    rng=Random(202612121358)
    p=nextprime(2**119+12345)
    q=nextprime(2**119+2**118+67891)
    n=p*q
    L=n.bit_length()
    ps,hit=front(n,rng)
    D=prod(ps)
    out={"n":n,"L":L,"native_reference_primes":[p,q],"front_primes":ps,
         "D":D,"front_gcd_exit":hit}
    if hit:
        return out
    h,data,hit=packet(n,D,rng)
    out.update(cell_width=h,prime_packet=data,packet_gcd_exit=hit)
    if hit:
        return out
    C=n*D
    fac=[(v,1) for v in ps]
    # Only the external reference uses the two native primes.
    ds=[1]
    for base in ps+[p,q]:
        ds += [d*base for d in ds]
    endpoints=[]
    slopes=[]
    for row in data:
        pair=[]
        active=[]
        for l in (row["p"],row["q"]):
            F=min(C//e+l*e for e in ds)
            winners={e for e in ds if C//e+l*e==F}
            active.append(winners)
            pair.append((l,F))
        common=active[0]&active[1]
        slopes.append(next(iter(common)) if len(common)==1 else None)
        endpoints.append(pair)
    out.update(reference_lines=len(ds),active_slopes=slopes)
    good=(all(slopes) and slopes[0]>slopes[1]>slopes[2] and 1<gcd(n,slopes[1])<n
          and max(C//slopes[1],data[1]["q"]*slopes[1])<n)
    out["good_reference_packet"]=bool(good)
    if not good:
        return out
    crosses=[Q(D*D,slopes[i]*slopes[j]) for i,j in ((0,1),(0,2),(1,2))]
    exact=crossing_box(D,[(x,x) for x in crosses])
    assert exact==(slopes[1],slopes[1])
    actual=factor_in_box(n,fac,exact,backend="lattice")
    assert actual["status"]=="verified" and n%actual["factor"]==0
    out.update(exact_crossing_result=actual)
    S=Q(n,D)
    A=Q(n**3,17)
    B=Q(-5*n,11)
    gain=Q(-11,7)
    lines=[]
    noisy=[]
    E=isqrt(isqrt(n**3))
    for i,primes in enumerate(endpoints):
        (a,Fa),(b,Fb)=primes
        ya=A+B*a+gain*Fa
        yb=A+B*b+gain*Fb
        slope=(yb-ya)/(b-a)
        lines.append((slope,ya-slope*a))
        noisy.append([(a,ya+gain*E),(b,yb-gain*E)])
    runs=[]
    for reverse in (False,True):
        calls=0
        def compare(i,j,x):
            nonlocal calls
            calls+=1
            mi,bi=lines[i]
            mj,bj=lines[j]
            return bool((mi-mj)*S*x+bi-bj>0)^reverse
        ranges=sign_crossings(compare,0,L+32)
        assert all(lo<=x<=hi for x,(lo,hi) in zip(crosses,ranges))
        inferred=crossing_box(D,ranges)
        assert inferred==exact
        res=factor_in_box(n,fac,inferred,backend="lattice")
        assert res["status"]=="verified" and n%res["factor"]==0
        runs.append({"reversed":reverse,"bits":calls,"middle_box":inferred,"result":res})
    out["fine_sign_recoveries"]=runs
    try:
        wide=six_reading_box(n,D,noisy,abs(gain)*E)
        assert wide[0]<=slopes[1]<=wide[1]
        out["full_vertical_error"]={"E":E,"middle_box":wide,"middle_bits":slopes[1].bit_length(),
                                    "width_bits":(wide[1]-wide[0]).bit_length(),"truth_included":True}
    except Inconclusive as err:
        out["full_vertical_error"]={"E":E,"inconclusive":str(err)}
    return out


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
