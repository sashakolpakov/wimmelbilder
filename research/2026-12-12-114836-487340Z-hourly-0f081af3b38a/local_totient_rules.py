"""Input-derived lists and a separate factor-informed grader; requires python-flint."""
from collections import Counter
import json
from math import isqrt, log2, sqrt
from random import Random

from flint import fmpz


def sample_prime(rng, low, high):
    while True:
        x = rng.randrange(low, high)
        if fmpz(x).is_prime():
            return x


def add(p, a, left, right):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    z, w = right
    if x == z:
        if (y+w) % p == 0:
            return None
        slope = (3*x*x+a)*pow(2*y, -1, p) % p
    else:
        slope = (w-y)*pow(z-x, -1, p) % p
    r = (slope*slope-x-z) % p
    return r, (slope*(x-r)-y) % p


def multiple(scalar, ell, a):
    x = (0,1)
    result = None
    while scalar:
        if scalar % 2:
            result = add(ell,a,result,x)
        scalar //= 2
        x = add(ell,a,x,x)
    return result


def predictions(n, ell, first_input=False):
    a = n % ell
    finite_curve_checks = 0
    operands = [1,2]
    if (4*a**3+27) % ell:
        point = multiple(n,ell,a)
        if first_input:
            squares = Counter(y*y%ell for y in range(ell))
            order = 1+sum(squares[(u**3+a*u+1)%ell] for u in range(ell))
            assert multiple(n%order,ell,a) == point
            finite_curve_checks = 1
        if point is not None:
            operands = [point[0]+1,point[0]+2]
    root = isqrt(n)
    rows = {"fixed_operands":[1,2],"auxiliary_curve":operands,"integer_square_root":[root,root+1]}
    return {rule:{(n+1-u-n*pow(u,-1,ell))%ell for u in us if u%ell}
            for rule,us in rows.items()}, finite_curve_checks


def run():
    rng = Random(20261212)
    primes = [p for p in range(4096,8193) if fmpz(p).is_prime()]
    counts = Counter()
    rows = []
    for idx in range(32):
        p = sample_prime(rng,2**47,5*2**45)
        q = sample_prime(rng,7*2**45,2**48)
        n = p*q
        target = (p-1)*(q-1)
        measures = {}
        for ell in primes:
            lists, checks = predictions(n,ell,idx==0)
            counts["curve_order_crosschecks"] += checks
            for rule, guesses in lists.items():
                stats = measures.setdefault(rule,[0,0.0,0.0])
                stats[2] += len(guesses)*log2(ell)
                if target%ell in guesses:
                    stats[0] += 1
                    stats[1] += log2(ell)
        row = {"n":n,"rules":{}}
        for rule,(hits,G,B) in measures.items():
            ratio = G/(4*sqrt(log2(2*n)*B)) if B else 0
            row["rules"][rule] = {"hits":hits,"G":round(G,6),"B":round(B,6),"threshold_ratio":round(ratio,8)}
        rows.append(row)
    summary = {}
    for rule in rows[0]["rules"]:
        results = [r["rules"][rule] for r in rows]
        summary[rule] = {"hits":sum(r["hits"] for r in results),
                         "max_threshold_ratio":max(r["threshold_ratio"] for r in results)}
    return {"seed":20261212,"inputs":len(rows),"primes_per_input":len(primes),
            "curve_order_crosschecks":counts["curve_order_crosschecks"],"summary":summary,"rows":rows}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2,sort_keys=True))
