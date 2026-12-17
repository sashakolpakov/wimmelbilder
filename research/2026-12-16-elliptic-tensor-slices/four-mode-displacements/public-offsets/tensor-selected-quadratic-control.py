"""Modulus-only Lucas comparator using the same selected discriminant as the section."""

import json
from math import gcd
from pathlib import Path
from time import process_time

from flint import fmpz

HERE = Path(__file__).resolve().parent
BOUND = 256


def prime_powers():
    for p in range(2, BOUND+1):
        if all(p % t for t in range(2, int(p**0.5)+1)):
            v = p
            while v*p <= BOUND:
                v *= p
            yield v


def lucas(t, e, n):
    # V_j=z^j+z^(-j) and V_(j+1); trace of the initial torus element is t.
    a,b = fmpz(2),t
    for bit in bin(e)[2:]:
        ab = (a*b-t)%n
        if bit == '1':
            a,b = ab,(b*b-2)%n
        else:
            a,b = (a*a-2)%n,ab
    return a


def solve(n,d):
    start = process_time()
    delta = d if d%4==1 else -d
    modulus = fmpz(n)
    hits = []
    checks = 0
    for x in (2,3):
        den = x*x-delta
        guard = gcd(n,2*delta*den)
        if guard != 1:
            if guard < n:
                hits.append(dict(x=x,stage="denominator",divisor=guard))
            continue
        t = fmpz((2*(x*x+delta)*pow(den,-1,n)) % n)
        for name,mult in (("plain",1),("N-1",n-1),("N+1",n+1)):
            current = lucas(t,mult,modulus)
            for power in (1,*prime_powers()):
                if power>1:
                    current=lucas(current,power,modulus)
                checks += 2
                for target in (2,-2):
                    factor=gcd(n,int(current)-target)
                    if 1<factor<n:
                        assert n%factor==0
                        hits.append(dict(x=x,trajectory=name,stage=power,target=target,divisor=factor))
                if current==2:
                    break
    return dict(discriminant=delta,proper_divisors=sorted({r["divisor"] for r in hits}),
                first_hit=hits[0] if hits else None, gcd_tests=checks, cpu=process_time()-start)


if __name__ == '__main__':
    rows=json.loads((HERE/'tensor-adaptive-prime-section-size.json').read_text())
    rows += [dict(panel='holdout16',name=r['name'],n=r['n'],degree=r['chosen']['degree'])
             for r in map(json.loads,(HERE/'tensor-adaptive-holdout.jsonl').read_text().splitlines())]
    with (HERE/'tensor-selected-quadratic-control.jsonl').open('w') as out:
        for r in rows:
            result=solve(int(r['n']),r['degree'])
            print(json.dumps(dict(panel=r['panel'],name=r['name'],n=str(r['n']),degree=r['degree'],
                                  **result),separators=(',',':')),file=out,flush=True)
