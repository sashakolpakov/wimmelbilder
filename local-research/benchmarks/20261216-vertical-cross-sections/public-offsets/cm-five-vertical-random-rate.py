"""Post-run split-probability upper bounds for uniformly written independent centers."""
from fractions import Fraction
from math import gcd, lcm
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent


def probability(n, r, width, bound):
    # Two scales, both conjugations, and the one-trace ±2 comparisons.
    assert r > 5 and n%r == 0
    e = (n**4-1)*lcm(*range(1,bound+1))
    if pow(5,(r-1)//2,r) == 1:
        orders = (r-1,r+1)
    else:
        chi = 1 if pow(-5,(r-1)//2,r) == 1 else -1
        orders = (r*r-chi,)
    largest = max(gcd(e,order) for order in orders)
    distances = width*(width+1)*(2*width+1)//6
    row_sum = width*(width+1)//2
    collision = Fraction(8*largest*distances,r-4)
    endpoints = Fraction(8*largest*row_sum,r-4)
    # In each scale, either of the two centers may be one of at most four poles.
    one_scale = Fraction(8,r) + collision + endpoints
    return min(Fraction(1),2*one_scale), largest


def main():
    # Require an independently verified, completed original stream before opening any keys.
    checked = json.loads((ROOT/"cm-five-vertical-grade.json").read_text())
    assert checked["verified_rows"] == 137
    keys = run_path(str(ROOT/"cm-line-affine-grade.py"))["load_keys"](False)
    groups, rows = {}, []
    for line in (ROOT/"cm-five-vertical-rows.jsonl").read_text().splitlines():
        r = json.loads(line)
        family = r["family"]
        if family not in ("solved","matched"):
            continue
        n = int(r["n"])
        p,q = keys[str(n)]
        assert n == p*q
        for width in (1,1024):
            a,gp = probability(n,p,width,256)
            b,gq = probability(n,q,width,256)
            u = min(Fraction(1),a+b)
            groups[family,width] = groups.get((family,width),Fraction(0))+u
            rows.append(dict(family=family,label=r["label"],width=width,upper=str(u),
                             local_gcd_bit_lengths=[gp.bit_length(),gq.bit_length()]))
    # Written powers of two are upward bounds, including for very small probabilities.
    sums=[]
    for (family,width),s in sorted(groups.items()):
        k = s.numerator.bit_length()-s.denominator.bit_length()
        if s > Fraction(2)**k:
            k+=1
        assert Fraction(2)**(k-1)<s<=Fraction(2)**k
        sums.append(dict(family=family,width=width,expected_number_upper_power_of_two=k))
    print(json.dumps(dict(cohort_bounds=sums,rows=rows),indent=2))


if __name__ == "__main__":
    main()
