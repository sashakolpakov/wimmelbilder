"""Compute the three-conic test on the saved supplementary census."""
import argparse
from collections import Counter
import hashlib
from itertools import product
import json
from math import gcd, isqrt
from pathlib import Path


def outcome(value, modulus):
    divisor = gcd(value, modulus)
    return "unit" if divisor == 1 else "full" if divisor == modulus else "proper"


def evaluate(rectangle, modulus):
    sign = rectangle["colors"][0]
    channels = []
    for channel in rectangle["channels"]:
        positive, negative, last = channel["diagonal"]
        x, y, z = channel["point"]
        first, second = positive, -negative
        if first < second:
            first, second, x, y, last = second, first, y, x, -last
        step = isqrt((first - second) // modulus)
        assert first - second == modulus * step**2
        assert last == -sign and first*x*x - second*y*y == sign*z*z
        channels.append((first, second, step, x, y, z))
    left, right, cross = channels
    assert left[0]*right[1]*cross[1] == left[1]*right[0]*cross[0]
    result = {"b":rectangle["b"],"s":rectangle["s"],"v":rectangle["v"]}
    if any(gcd(c,modulus)>1 for _,_,_,x,y,z in channels for c in (x,y,z)):
        return {**result,"cohort":"nonunit"}
    slopes = []
    for _,_,step,x,y,z in channels:
        inv_z = pow(z,-1,modulus)
        slopes.append([step*(sy*y-sx*x)*inv_z % modulus for sx,sy in product([1,-1],repeat=2)])
    canonical = (slopes[0][0]-slopes[1][0]-slopes[2][0]) % modulus
    divisors = Counter(gcd(a-b-c,modulus) for a,b,c in product(*slopes))
    return {**result,"cohort":"unit","canonical":outcome(canonical,modulus),
            "canonical_value":canonical,"canonical_gcd":gcd(canonical,modulus),
            "variants":dict(sorted(divisors.items()))}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("census",type=Path)
    source=parser.parse_args().census.read_bytes()
    panels=[]
    for panel in json.loads(source)["panels"]:
        modulus=panel["N"]
        records=[evaluate(r,modulus) for r in panel["six_prime_rectangles"] if "channels" in r]
        units=[r for r in records if r["cohort"]=="unit"]
        signed=Counter()
        for r in units:
            for d, n in r["variants"].items():
                signed[outcome(d,modulus)]+=n
        panels.append({"N":modulus,"records":records,"total":len(records),"unit_records":len(units),
                       "canonical":dict(Counter(r["canonical"] for r in units)),
                       "signed":dict(signed),"signed_hit_records":sum(any(1<d<modulus for d in r["variants"]) for r in units)})
    print(json.dumps({"source_sha256":hashlib.sha256(source).hexdigest(),"panels":panels},indent=2))


if __name__=="__main__":
    main()
