from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd,isqrt
from random import Random
import json

from fixed_lag import (baseline, below, cell_distance, complete_through, guard,
                       in_arcs, make_partition, rank_x, reciprocal_bracket,
                       reports_on_lower_gap, resolve, sample_at_upper_address)


def run():
    totals=Counter()
    for n in range(9,80,2):
        divs=[u for u in range(1,n+1) if n%u==0]
        ps=complete_through(n,n)
        reports=[(-2,1,n//2),(0,0,n//2),(1,n-2,n//2)]
        cuts,edges=make_partition(n,reports)
        guards=[guard(n,a) for a in range(n)]
        cells=[(l,r,cell_distance(n,l,r,edges)) for l,r in zip(cuts,cuts[1:])]
        for x in range(n):
            delta=sum(int((a*x)%n<n//2)!=int(((a+1)*x)%n<n//2) for a in range(n))
            assert delta==2*min(x,n-x)
            totals['half_arc_rotation_checks']+=1
        for t in range(1,n):
            j=bisect_right(divs,t)
            d,e=divs[j-1:j+1]
            s=n//e
            assert reciprocal_bracket(n,t,s,ps)==(d,e)
            R=(n+t-1)//t
            if min((u for u in divs if u*t>=n))>2*R:
                for x in range(e):
                    accepts=bool(x and (x>=t or not any(n%u==0 for u in range(R,(n-1)//x+1))))
                    assert accepts==(d<=x<e)
                    totals['upper_rejection_sites']+=1
            totals['reciprocal_boundaries']+=1
            if len(divs)>2 and divs[1]>17:
                mu=sum(Fraction(2*min(x,n-x),n) for x in range(d,e))/(e-d)
                assert (mu>Fraction(1,4))==(t>=n//divs[1])
            if t>isqrt(n):
                continue
            exact_gap=(len(divs)==2 or (len(divs)==3 and isqrt(n)**2==n))
            resolutions=[(d,e) if exact_gap else resolve(n,t,2,dist)
                         for _,_,dist in cells]
            for a in range(n):
                base=baseline(n,a,cuts)
                table=[[] for _ in cells]
                for x in range(d,e):
                    table[bisect_right(cuts,(a*x)%n)-1].append(x)
                accumulated=0
                for idx,((low,high,dist),support,known) in enumerate(zip(cells,table,resolutions)):
                    if idx:
                        exact=below(n,a,d,e,low)
                        assert exact==accumulated
                        assert abs(exact-(e-d)*base[idx-1])<=guards[a]
                        totals['cumulative_checks']+=1
                    accumulated+=len(support)
                    if not support:
                        continue
                    desired=Counter(in_arcs(n,a*x,reports,x) for x in support)
                    if known is None:
                        assert desired=={in_arcs(n,low,reports):len(support)}
                        totals['certified_cells']+=1
                    else:
                        assert known==(d,e)
                        actual=[rank_x(n,a,d,e,low,high,i) for i in range(len(support))]
                        assert actual==support
                        totals['conditionally_unranked_sites']+=len(actual)
                    totals['nonempty_cells']+=1
            totals['lower_addresses']+=1
    # Exercise both sides of the receiver beyond its small-prime cutoff.
    rough_cases=0
    for p,q in [(19,23),(23,29),(37,59),(53,71)]:
        n=p*q
        for d,e,t in [(p,q,q-1),(q,n,q)]:
            mu=sum(2*min(x,n-x) for x in range(d,e))/Fraction(n*(e-d))
            assert (mu>Fraction(1,4))==(t>=q)
            rough_cases+=1
    rng=Random(202612121450)
    draws=[]
    for n in (45,77,105,361,1009*1013):
        t=isqrt(n)
        reports=[(-2,1,n//2),(0,0,n//2),(1,n-2,n//2)]
        out=[reports_on_lower_gap(n,t,reports,rng) for _ in range(8)]
        upper=[sample_at_upper_address(n,n//2,rng) for _ in range(8)]
        assert all(0<x<n for x in upper)
        data=json.dumps([out,upper],sort_keys=True).encode()
        draws.append([n,len(out),len(upper),sha256(data).hexdigest()])
    return dict(totals=totals,rough_receiver_branches=rough_cases,seeded_draws=draws)


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
