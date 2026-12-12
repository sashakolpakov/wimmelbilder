"""Preregistered exact controls; grading factors never enter the sampler."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from random import Random
import json
import conditional_grid as cg

NATIVES=(35,55,77,91,143,175,245,325,385,539,637)
EXPONENTS=(2,4,6,10,12,18,30,60,420,(1<<80)*3)
PRIMES=(5,7,11,13,17,19,23,29,31,37,41,43)
HARMONICS=(-17,-6,-1,0,1,2,3,6,17,(1<<80)+3)
FIRST=(F(0),F(1,7),F(1,3),F(1,2),F(6,7))
PARTITIONS=((F(0),F(1,3),F(2,3),F(1)),
            (F(0),F(1,7),F(1,2),F(5,7),F(1)),
            (F(0),F(1,4),F(1,2),F(3,4),F(1)))


def factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out


def mod1(x):
    return x-x.numerator//x.denominator


def literal(p,k,x):
    s=(p-1)//2
    result=Counter()
    for j in range(s):
        V=(j+x)/s
        result[mod1(k*mod1((s-1)*V))]+=F(1,s)
    return result


def direct_cdf(table,cuts):
    return [sum((w for z,w in table.items() if z<c),F(0)) for c in cuts[1:]]


def verify_label(value,ticket,cdf):
    lo,hi=ticket.enclosure()
    left=F(0) if value==0 else cdf[value-1]
    assert left<=lo and hi<=cdf[value]


def main():
    totals=Counter()
    minimum=F(1)
    table_digest=sha256()
    for n in NATIVES:
        ps=factors(n)
        units=[a for a in range(n) if gcd(a,n)==1]
        for E in EXPONENTS:
            statuses=Counter()
            for a in units:
                kind,d=cg.exclusion_pass(n,E,a)
                if kind=='exclude':assert all(E%(p-1) for p in ps)
                if kind=='factor':assert 1<d<n and n%d==0
                statuses[kind]+=1
                totals['unit_passes']+=1
            rate=F(len(units)-statuses['retry'],len(units))
            assert rate>=F(1,2)
            minimum=min(minimum,rate)
            totals['exponent_cases']+=1
            table_digest.update(f'{n}:{E}:{sorted(statuses.items())}\n'.encode())
    for n in (25,49,125,343,625,729,225):
        d=cg.perfect_power_factor(n)
        assert d and 1<d<n and n%d==0
        totals['perfect_power_controls']+=1
    for p in PRIMES:
        s=(p-1)//2
        for k in HARMONICS:
            for x in FIRST:
                native=literal(p,k,x)
                r=s//gcd(s,k)
                theta=F(k*(s-1),s)*x
                compressed=Counter({mod1(theta+F(j,r)):F(1,r) for j in range(r)})
                assert native==compressed
                totals['literal_grid_histograms']+=1
                for cuts in PARTITIONS:
                    direct=direct_cdf(native,cuts)
                    assert cg.grid_cdf(p,k,x,cuts)==direct
                    assert all(abs(z-b)<=F(1,r) for z,b in zip(direct,cuts[1:]))
                    totals['exact_grid_partitions']+=1
                    totals['exact_endpoint_hits']+=sum(b in native for b in cuts[:-1])
    rng=Random(20261212)
    runstats=Counter()
    maximum=0
    for ns,promise in (((25,35,49,55,77,91,143),True),((175,245,325,385,539,637),False)):
        for n in ns:
            p=factors(n)[0]
            for k in HARMONICS:
                for x in FIRST:
                    truth=literal(p,k,x)
                    for cuts in PARTITIONS:
                        kind,value,ticket,stats=cg.sample(n,k,x,cuts,semiprime=promise,rng=rng)
                        maximum=max(maximum,stats.pop('max_stage',0))
                        runstats.update(stats)
                        if kind=='factor':
                            assert not promise and 1<value<n and n%value==0
                            totals['general_factor_returns']+=1
                        elif ticket:
                            verify_label(value,ticket,direct_cdf(truth,cuts))
                            totals['same_ticket_labels']+=1
                        else:
                            assert direct_cdf(truth,cuts)[value]==1
                            totals['public_constant_labels']+=1
                        totals['sampler_calls']+=1
    print(json.dumps(dict(totals=dict(totals),sampler_work=dict(runstats),
                         max_stage=maximum,minimum_unit_pass_terminal_fraction=str(minimum),
                         exhaustive_exclusion_table_sha256=table_digest.hexdigest()),sort_keys=True,indent=2))


if __name__=='__main__':main()
