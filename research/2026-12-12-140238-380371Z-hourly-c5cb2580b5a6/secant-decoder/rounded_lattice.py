"""One nonzero-width, fully lattice-backed end-to-end recovery."""
from collections import Counter
from fractions import Fraction as Q
from math import ceil
import json
import lattice
from decoder import crossing_box, factor_in_box
from check import divisors


def main():
    n,D=1700026100063,4849845
    df=[(p,1) for p in (3,5,7,11,13,17,19)]
    # Reference measurement only. The public solver below does not receive these primes.
    fac=Counter(dict(df)); fac.update((1000003,1700021))
    C=n*D
    ds=divisors(fac)
    coords=((26681,29423),(54721,57457),(110807,113557))
    active=[]
    for a,b in coords:
        winners=[min(ds,key=lambda e:C//e+l*e) for l in (a,b)]
        assert winners[0]==winners[1]
        active.append(winners[0])
    grid=2**14
    cross=[Q(D*D,active[i]*active[j]) for i,j in ((0,1),(0,2),(1,2))]
    bins=[(Q(int(v*grid),grid),Q(ceil(v*grid),grid)) for v in cross]
    counted=Counter()
    original=lattice.block_roots
    def record(n,start,stop,j):
        results=original(n,start,stop,j)
        counted["slices"]+=1
        counted["lll_slices"]+=(stop-start+1>8)
        if results:
            counted["terminal_slice_used_lll"]+=(stop-start+1>8)
        return results
    lattice.block_roots=record
    box=crossing_box(D,bins)
    try:
        result=factor_in_box(n,df,box,20000,"lattice")
    finally:
        lattice.block_roots=original
    if result["factor"] is not None:
        assert n%result["factor"]==0 and 1<result["factor"]<n
    print(json.dumps({"rounded_crossings":[list(map(str,p)) for p in bins],
                      "native_slope_box":box,"actual_backend":dict(counted),"result":result},
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
