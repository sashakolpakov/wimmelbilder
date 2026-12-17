"""Screen short signed products for all harmonics. Read a decimal n on stdin."""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
certified_arm = run_path(str(HERE / "ordinary-critical-score-benchmark.py"))["certified_arm"]
BOUND = 4096


def signed_harmonics(n, d, bound):
    """Enumerate the folded nonzero roots of H² = ±mn mod d for 1≤m≤bound."""
    nonsquare = 2
    while fmpz(nonsquare).jacobi(d) != -1:
        nonsquare += 1
    inverse = pow(nonsquare, -1, d)

    def root_pair(x):
        twist = int(fmpz(x).jacobi(d) < 0)
        return int(fmpz(x * nonsquare**twist % d).sqrtmod(d)), twist

    def multiply(left, right):
        a, i = left
        b, j = right
        return a*b*(inverse if i and j else 1) % d, i ^ j

    smallest = list(range(bound+1))
    for p in range(2, math.isqrt(bound)+1):
        if smallest[p] == p:
            for k in range(p*p, bound+1, p):
                if smallest[k] == k:
                    smallest[k] = p
    products = [(1,0)]*(bound+1)
    priming = {1: root_pair(n), -1: root_pair(-n)}
    for m in range(1, bound+1):
        if m > 1:
            p = smallest[m]
            products[m] = root_pair(p) if p == m else multiply(products[p], products[m//p])
        for sign, pair in priming.items():
            h, twist = multiply(pair, products[m])
            if twist == 0:
                assert h*h % d == sign*m*n % d
                yield sign*m, min(h,d-h)


def screen(n, d):
    setup = math.gcd(n, d)
    if setup != 1:
        return {"factors": [str(setup)]}
    if d <= 2*BOUND:
        raise ValueError("The hard-control protocol needs d>2B.")
    divisors = [[] for _ in range(BOUND+1)]
    for a in range(1, BOUND+1):
        for m in range(a, BOUND+1, a):
            if math.gcd(a, m//a)==1:
                divisors[m].append(a)
    inverses = [0]+[pow(a,-1,d) for a in range(1,BOUND+1)]
    classes = set()
    roots = 0
    for product, h in signed_harmonics(n, d, BOUND):
        roots += 1
        for a in divisors[abs(product)]:
            r = h*inverses[a] % d
            classes.update((r, d-r))
    factors = set()
    count = 0
    for r in sorted(classes):
        for x in range(r if r>=2 else r+d, math.isqrt(n)+1, d):
            count += 1
            if n%x == 0:
                assert 1 < x < n and x*(n//x)==n
                factors.add(x)
    cap = None if factors else str(Fraction(d*d, 2*n*(BOUND+1)))
    return {"folded_roots": roots, "classes": len(classes), "divisions": count,
            "factors": list(map(str,sorted(factors))), "all_harmonic_gain_bound": cap}


if __name__ == "__main__":
    n = int(sys.stdin.readline())
    wall = monotonic()
    cpu = process_time()
    d = certified_arm(n)
    result = screen(n,d)
    print(json.dumps(dict(n=str(n), D=str(d), bound=BOUND, process_cpu_seconds=process_time()-cpu,
                          total_wall_seconds=monotonic()-wall, **result)))
