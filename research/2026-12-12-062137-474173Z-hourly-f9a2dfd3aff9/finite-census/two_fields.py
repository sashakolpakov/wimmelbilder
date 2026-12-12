"""Choose the first prespecified fixture supporting off-diagonal pairs in both orders."""
import argparse
import json
import math
from pathlib import Path
from itertools import combinations
from sympy import nextprime, primerange
from check_challenge import one_input


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arithmetic', type=Path)
    parser.add_argument('endpoints', type=Path)
    args = parser.parse_args()
    trials = []
    result = None
    for j in range(64):
        p, q = int(nextprime(1500+2*j)), int(nextprime(1800+4*j))
        n = p*q
        t0 = math.isqrt(n)//8
        primes = [u for u in primerange(t0+1,2*t0+1) if u%24==5 and math.gcd(u,6*n)==1]
        counts = {s:0 for s in (2,6)}
        for b,t in combinations(primes,2):
            if any(pow(b*t,(v-1)//2,v)!=1 for v in (p,q)):
                continue
            for s in counts:
                if all(pow((-s*n)%v,(v-1)//2,v)==1 for v in (b,t)):
                    counts[s]+=2
        trials.append(dict(j=j,p=p,q=q,predicted_pairs=counts))
        if all(counts.values()):
            result = one_input((n,str(args.arithmetic.resolve()),str(args.endpoints.resolve())))
            break
    print(json.dumps(dict(trials=trials,selected=result),indent=2))
