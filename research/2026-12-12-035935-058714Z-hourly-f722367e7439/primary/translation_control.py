"""Exact retrospective comparison against a common uniformly translated gcd target."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import gcd
from pathlib import Path
import sys


def signed_values(record, modulus):
    directions=[]
    for channel in record["channels"]:
        a,b,_=channel["diagonal"]
        x,y,z=channel["point"]
        if any(gcd(u,modulus)!=1 for u in (x,y,z)):
            return None
        from math import isqrt
        k=isqrt(abs(a+b)//modulus)
        directions.append({k*(sa*x+sb*y)*pow(z,-1,modulus) % modulus for sa,sb in product((-1,1),repeat=2)})
    return {(a-b-c)%modulus for a,b,c in product(*directions)}


def split_count(values, modulus, p, q):
    rp={n%p for n in values}
    rq={n%q for n in values}
    p_degree=Counter(n%p for n in values)
    q_degree=Counter(n%q for n in values)
    isolated={n for n in values if p_degree[n%p]==1 and q_degree[n%q]==1}
    counted=modulus-(p-len(rp))*(q-len(rq))-len(isolated)
    return rp,rq,isolated,counted


def main():
    full=Counter({0:1})
    panels=[]
    for panel in json.loads(Path(sys.argv[1]).read_text())["panels"]:
        modulus=panel["N"]
        p=next(g for r in panel["six_prime_rectangles"] for c in r.get("channels",[]) for g in c["native_gcds"] if 1<g<modulus)
        q=modulus//p
        assert p*q==modulus and gcd(p,q)==1
        frequency=[0]*modulus
        for record in panel["six_prime_rectangles"]:
            if "channels" not in record:
                continue
            values=signed_values(record,modulus)
            if values is None:
                continue
            rp,rq,isolated,counted=split_count(values,modulus,p,q)
            flags=[(t%p in rp or t%q in rq) and t not in isolated for t in range(modulus)]
            assert sum(flags)==counted
            for t,yes in enumerate(flags):
                frequency[t]+=yes
        histogram=Counter(frequency)
        observed=frequency[0]
        next_full=Counter()
        for a,na in full.items():
            for b,nb in histogram.items():
                next_full[a+b]+=na*nb
        full=next_full
        panels.append({"N":modulus,"histogram":dict(sorted(histogram.items())),
                       "observed_zero_shift":observed,"expected":str(Fraction(sum(frequency),modulus))})
    observed=sum(p["observed_zero_shift"] for p in panels)
    total=sum(full.values())
    expected=Fraction(sum(v*n for v,n in full.items()),total)
    tail=Fraction(sum(n for v,n in full.items() if v>=observed),total)
    print(json.dumps({"panels":panels,"observed":observed,"average":str(expected),
                      "average_decimal":float(expected),"fraction_at_least_observed":str(tail),
                      "fraction_decimal":float(tail),"histogram":dict(sorted(full.items()))},indent=2))


if __name__=="__main__":
    main()
