#!/usr/bin/env python3
"""Fixed toy comparison of product blocks and direct odd trial division."""
import json
import itertools
import math
import statistics
import time
from distributed_gcd_sampling import prime
from hierarchical_factor_experiment import factor

PAIRS = [(1009, 1013), (10007, 10009), (100003, 100019), (1000003, 1000033)]


def trial(n):
    start = time.perf_counter()
    count = 0
    for d in itertools.chain((2,), range(3, math.isqrt(n)+1, 2)):
        count += 1
        if n % d == 0:
            return {'factors':[d,n//d], 'divisions':count, 'seconds':time.perf_counter()-start}
    return {'factors':None, 'divisions':count, 'seconds':time.perf_counter()-start}


def main():
    output=[]
    for p,q in PAIRS:
        assert prime(p) and prime(q)
        n = p*q
        for block in (1, 32, 256, 4096):
            runs = [factor(n,block) for _ in range(3)]
            if any(not r['factors'] or math.prod(r['factors']) != n for r in runs):
                raise AssertionError('unverified factor')
            result=runs[0].copy()
            result['median_seconds']=statistics.median(r['seconds'] for r in runs)
            result.pop('seconds')
            output.append(result)
        direct=[trial(n) for _ in range(3)]
        output.append({'N':n,'block':'odd_trial', 'factors':direct[0]['factors'],
                       'divisions':direct[0]['divisions'],
                       'median_seconds':statistics.median(r['seconds'] for r in direct)})
    print(json.dumps(output,indent=2))


if __name__ == '__main__':
    main()
