"""Finite registered exact controls. Only the reference functions receive native prime factors."""
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from random import Random
import json

from conditional_sites import first_fiber, known_cdf, sample


def native_tables(n, p, pads, cuts):
    # Both unpadded physical slopes have common factor 2q. One period in
    # the original U has the same mass table as the whole unit interval.
    q = n // p
    period = F(1, 2*q)
    events = {F(0), period}
    for m in pads:
        length = m*(n-q)
        events.update(F(i, length) for i in range(1, int(period*length)))
    length = n-3*q
    for cut in cuts:
        for j in range(int(length*period)+1):
            x = (j+cut)/length
            if 0 < x < period:
                events.add(x)
    for j in range(1, int(length*period)):
        events.add(F(j, length))
    rows = defaultdict(lambda: Counter())
    edges = sorted(events)
    for a,b in zip(edges, edges[1:]):
        rank = (a+b)/2
        first = tuple((m*q+int(m*(n-q)*rank))%m for m in pads)
        physical = (n-3*q)*rank % 1
        rows[first][bisect_right(cuts,physical)] += (b-a)/period
    assert sum(sum(row.values()) for row in rows.values()) == 1
    return rows


def literal_cdf(first, pads, n, p, cut):
    # These conditioned cells are microscopic. A direct integral over each
    # individual wrap of the physical grid phase takes at most two strips.
    lo, hi = first_fiber(pads,first)
    s=(p-1)//2
    base, frac=divmod(s*cut,1)
    a,b=(s-1)*lo,(s-1)*hi
    assert b-a<=1
    width=F(0)
    for j in range(int(a),int(b)+1):
        width += max(F(0), min(b,F(j)+frac)-max(a,F(j)))
    return (base+width/(b-a))/s


def given_ranges(first):
    return (F(0), F(1,7), F((sum(first)%11)+1,13), F(1,2), F(6,7), F(1))


def check_ticket(cdf, got):
    first,label,record=got
    bits=record["bits"]
    left,right=F(record["prefix"],2**bits),F(record["prefix"]+1,2**bits)
    assert bisect_right(cdf,left)==label==bisect_right(cdf,right)


def main():
    fixtures=[(25,5),(35,5),(49,7),(77,7),(125,5),(245,5)]
    rng=Random(202612121)
    main_stats=Counter()
    repaired=Counter()
    for n,p in fixtures:
        for pads in [(1,p,11,p),(p*p,p)]:
            cuts=sorted({F(a,d) for d in set(pads)|{3,7} for a in range(d+1)})
            table=native_tables(n,p,pads,cuts)
            s=(p-1)//2
            for first,row in table.items():
                fiber=first_fiber(pads,first)
                width=fiber[1]-fiber[0]
                assert width==sum(row.values())
                for j,cut in enumerate(cuts):
                    truth=sum(v for k,v in row.items() if k<=j)/width
                    assert known_cdf(s,fiber,cut)==truth
                    assert abs(truth-cut)<=min(F(1,s),1/(4*s*(s-1)*width))
                    main_stats["exact_native_cdf_comparisons"]+=1
            main_stats["feasible_joint_first_vectors"]+=len(table)
            # Use an independently enumerated common fine cut set to grade
            # decisions on a partition that genuinely depends on the output.
            allcuts=sorted({F(1,7),F(1,2),F(6,7)}|{F(i,13) for i in range(1,12)})
            table=native_tables(n,p,pads,allcuts)
            for i in range(20):
                got=sample(n,pads,given_ranges,rng)
                first=got[0]
                row=table[first]
                width=sum(row.values())
                chosen=sorted(set(given_ranges(first))-{0,1})
                cumulative=[sum(v for k,v in row.items() if k<=allcuts.index(c))/width for c in chosen]
                check_ticket(cumulative,got)
                repaired["small_repair" if got[2]["repaired"] else "small_clear"]+=1
    for pads,first in [((5,5),(0,1)),((5,10),(1,4)),((7,7),(0,6))]:
        try:
            sample(35,pads,lambda _:[],rng,first=first)
        except ValueError as exc:
            assert str(exc)=="empty first fiber"
        else:
            raise AssertionError("accepted empty first vector")
        main_stats["empty_rejected"]+=1

    n=662567649291894123593736562778652219327064249535459777947332706732860013
    p=664613997892457936451903530140184963
    assert n%p==0 and n.bit_length()==239
    pads=(n,n*n,n)
    rng=Random(202612122)
    records=[]
    for i in range(33):
        got=sample(n,pads,given_ranges,rng,first=(0,0,0) if i==32 else None)
        first=got[0]
        chosen=sorted(set(given_ranges(first))-{0,1})
        check_ticket([literal_cdf(first,pads,n,p,c) for c in chosen],got)
        records.append(got)
    print(json.dumps(dict(small=dict(main_stats|repaired),large=dict(
        bits=n.bit_length(),fresh=32,prescribed=1,grade_comparisons=len(records),
        repairs=sum(row[2]["repaired"] for row in records),
        trial_tests=sum(row[2]["divisions"] for row in records),
        maximum_trial_tests=max(row[2]["divisions"] for row in records),
        transcript_sha256=sha256(json.dumps(records,sort_keys=True).encode()).hexdigest())),
        sort_keys=True,indent=2))


if __name__=="__main__":
    main()
