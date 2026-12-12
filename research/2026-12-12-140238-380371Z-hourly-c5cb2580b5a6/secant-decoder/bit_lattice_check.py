"""Only this harness sees factor labels and true secants for the sign oracle."""
from collections import Counter
from fractions import Fraction as Q
import json
from math import gcd,prod
from random import Random
from check import study,nextprime,dense_front,divisors
from decoder import crossing_box,factor_in_box,sign_crossings
from lattice import block_roots


def sign_fixture(centers):
    # Starting the common selector with a fresh seed changes simulated errors
    # only; its stable-triple menu and selection are deterministic.
    public=study(centers,Random(202612121351))
    n,D=public["n"],public["D"]
    out={"n":n,"qualifying_triples":public.get("qualifying_triples",0)}
    eligible=[r for r in public.get("runs",[]) if r["kind"]=="graded_stable_triple"]
    if not eligible:
        out["status"]="no eligible triple"
        return out
    triple=eligible[0]
    slopes=triple["stable_slopes"]
    ts=triple["primes"]
    C=n*D
    S=Q(n,D)
    # Build the comparisons from six actual cutoff values with a signed
    # common affine drift, rather than passing true coordinates to the decoder.
    g=Q(-13,7)
    native=Counter(nextprime(x) for x in centers)
    _,dfac=dense_front(n,len(centers)>2)
    native.update(dict(dfac))
    ds=divisors(native)
    def reading(l):
        return Q(n**3,11)-Q(17*n+3,7)*l+g*min(l*a+C//a for a in ds)
    vals=[(reading(u),reading(v)) for u,v in ts]
    def extrap(i,x):
        u,v=ts[i]
        a,b=vals[i]
        return a+(b-a)*(S*x-u)/(v-u)
    truth={(i,j):Q(D*D,slopes[i]*slopes[j]) for i,j in ((0,1),(0,2),(1,2))}
    assert all(Q(1,50)<x<1 for x in truth.values())
    runs=[]
    for adverse in (False,True):
        eta=Q(1,2**16) if adverse else Q(0)
        for reverse in (False,True):
            calls=0
            def compare(i,j,x):
                nonlocal calls
                calls+=1
                physical=extrap(i,x)>extrap(j,x)
                # The oracle corrupts only inputs inside its advertised band.
                flip=adverse and abs(x-truth[i,j])<=eta/2
                return bool(physical)^bool(flip)^reverse
            bounds=sign_crossings(compare,eta,40)
            assert all(lo<=x<=hi for (lo,hi),x in zip(bounds,truth.values()))
            box=crossing_box(D,bounds)
            assert box[0]<=slopes[1]<=box[1]
            result=factor_in_box(n,dfac,box)
            assert result["status"]=="verified"
            assert result["factor"] not in (1,n) and n%result["factor"]==0
            runs.append({"adverse":adverse,"reverse":reverse,"bits":calls,
                         "middle_box":box,"verified":result["factor"]})
    exact=[(v,v) for v in truth.values()]
    box=crossing_box(D,exact)
    res=factor_in_box(n,dfac,box,backend="lattice")
    assert res["status"]=="verified" and n%res["factor"]==0
    return dict(out,runs=runs,lattice_decoder=res)


def lattice_cases():
    cases=blocks=clips=found=lll_blocks=0
    for n,centers in [(1000003*1700021,[1000003,1000000,1700021,1700000]),
                      (10007**2*17011,[10007,17011,10007**2])]:
        for ctr in centers:
            for length in (23,61,121):
                start=ctr-length//2
                last=start+length-1
                direct={v for v in range(start,last+1) if n%v==0}
                actual=set()
                first=True
                while start<=last:
                    j=start.bit_length()-1
                    width=1<<max(0,j*j//n.bit_length()-3)
                    end=min(last,start+width-1,2**(j+1)-1)
                    clips+=first and end<last
                    first=False
                    lll_blocks+=end-start+1>8
                    actual.update(block_roots(n,start,end,j))
                    blocks+=1
                    start=end+1
                assert actual==direct
                found+=len(actual)
                cases+=1
    return {"intervals":cases,"certified_slices":blocks,"lll_slices":lll_blocks,
            "clipped_intervals":clips,"verified_divisor_occurrences":found}


if __name__=="__main__":
    cases=[(10000,18000),(1000000,1700000),(10000,12000,14000),(10000,10000,17000),
           (10000,10000,26000),(10000,10000,38000),(10000,10000,45000)]
    print(json.dumps({"signs":[sign_fixture(row) for row in cases],
                      "lattice":lattice_cases()},sort_keys=True,indent=2))
