"""Exact dyad-limit incidence of zero-chart entries and native Cartier ranks."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path


def rank(d, residue):
    g = (d-1)//2
    return sum(1 <= i*residue % d <= g for i in range(1,g+1))


def zero_register(d, a, b, ratio):
    # p<q, (a,b) their residues. Equality at the upper carry has zero
    # limiting mass; ratio is strictly inside one piece of the partition.
    g = (d-1)//2
    for i in range(1,g+1):
        j = i*a*b % d
        if j > g:
            continue
        at_q = i*a % d <= g
        at_p = i*b % d <= g and 2*i*ratio < d
        if at_p != at_q:
            return True
    return False


def probability_ratio_leq(t):
    return 5-4/t-t


def evaluate(degrees):
    walls = {F(1),F(2)}
    for d in degrees:
        for i in range(1,(d+1)//2):
            t = F(d,2*i)
            if 1 < t < 2:
                walls.add(t)
    walls = sorted(walls)
    result = Counter()
    for l,r in zip(walls,walls[1:]):
        t = (l+r)/2
        weight = probability_ratio_leq(r)-probability_ratio_leq(l)
        for args in product(*(product(range(1,d), repeat=2) for d in degrees)):
            mass = weight
            for d in degrees:
                mass /= (d-1)**2
            separated = sum(rank(d,a)!=rank(d,b) for d,(a,b) in zip(degrees,args))
            zero = any(zero_register(d,a,b,t) for d,(a,b) in zip(degrees,args))
            result["mass"] += mass
            result["zero_chart_any_entry"] += mass * int(zero)
            result["some_unequal_native_rank"] += mass * int(separated>0)
            result["zero_or_any_rank_difference"] += mass * int(zero or separated>0)
            result["two_independent_quadratic_charts_per_section_lower"] += mass * (
                1 if zero else 1-F(1,4)**separated)
    assert result["mass"] == 1
    return {k:str(v) for k,v in result.items()}


if __name__ == "__main__":
    output = {",".join(map(str,degrees)):evaluate(degrees) for degrees in [(5,),(7,),(5,7)]}
    print(json.dumps(output,indent=2))
    Path(__file__).with_suffix(".json").write_text(json.dumps(output,indent=2)+"\n")
