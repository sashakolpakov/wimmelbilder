"""Bounds for regular linked hits on each of the 28 fixed matched decimal inputs."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
CLOCKS = (255, 2047, 8191)


def denominator(r):
    return r + 1 - math.isqrt(4*r) - 10


def report(values, labels):
    exponents = [math.log2(x.denominator)-math.log2(x.numerator) for x in values]
    return dict(below_one=sum(x<1 for x in values), below_2_to_minus_50=sum(x*(1<<50)<1 for x in values),
                min_median_max_negative_log2=[round(x, 4) for x in
                    (min(exponents), median(exponents), max(exponents))],
                per_input_negative_log2={label: round(x, 4) for label,x in zip(labels,exponents)})


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--grade-keys", type=Path)
    args=parser.parse_args()
    raw=(HERE/"ordinary-critical-cross-slice-freeze.json").read_bytes()
    rows=json.loads(raw)["rows"]
    assert len(rows)==len({n for _,_,n in rows})==28
    labels=[label for _,label,_ in rows]
    moduli=[int(n) for _,_,n in rows]
    menus={"frozen":list(range(1,256,2)), "prime_menu":[1]+[
        p for p in range(257,1088,2) if all(p%j for j in range(3,math.isqrt(p)+1,2))]}
    assert all(len(b)==128 for b in menus.values())
    output={"inputs":28,"manifest_sha256":sha256(raw).hexdigest(),
            "eligible_side":"maximum over both roles",
            "balanced_bound_assumption":"both factors >= floor(isqrt(n)/2)",
            "scope":"eligible-side regular linked hits for fresh uniform admissible conic slopes",
            "public_balanced":{}}
    if args.grade_keys:
        keys=json.loads(args.grade_keys.read_text())
        sides=[list(map(int,keys[label])) for label in labels]
        assert all(math.prod(pair)==n and len(pair)==2 and min(pair)>=math.isqrt(n)//2
                   for pair,n in zip(sides,moduli))
        output["factor_aware_both_roles"]={}
    for b1 in CLOCKS:
        e=(1<<16)*math.lcm(*range(1,b1+1,2))
        public=output["public_balanced"][str(b1)]={}
        if args.grade_keys:
            native=output["factor_aware_both_roles"][str(b1)]={}
        for name,denoms in menus.items():
            bound=512*e**2*sum(b*b for b in denoms)
            public[name]=report([min(Fraction(1),Fraction(bound,denominator(math.isqrt(n)//2)))
                                 for n in moduli],labels)
            if args.grade_keys:
                caps=[]
                for pair in sides:
                    both=[]
                    for r in pair:
                        numerator=512*sum(e*b*math.gcd(e*b,r-1) for b in denoms)
                        both.append(min(Fraction(1),Fraction(numerator,denominator(r))))
                    caps.append(max(both))
                native[name]=report(caps,labels)
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    main()
