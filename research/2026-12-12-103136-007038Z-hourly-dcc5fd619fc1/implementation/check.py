"""Replay the tests specified in protocol.md; the large draw is saved separately."""
from collections import Counter
from fractions import Fraction
from math import gcd, sqrt
import hashlib
import json
import random

from transverse_bank import sample

TRIALS = 4000


def posterior_events(n, primes, h):
    squares = {p:{i*i % p for i in range(1,p)} for p in primes}
    den = first = joint = 0
    for u in range(1,n):
        if gcd(u,n) != 1:
            continue
        v = u*u % n
        total = matching = 0
        for a in range(n):
            for b in range(n):
                s = ((u+a)*u+b) % n
                w = ((v+a)*v+b) % n
                weight = 1
                for p in primes:
                    for y in (s%p, w%p):
                        weight *= 1 if y == 0 else 2*int(y in squares[p])
                total += weight
                matching += weight*int((s-2*a-b-4)%n == 0)
        den += total**h
        first += matching*total**(h-1)
        joint += matching**2*total**(h-2)
    return Fraction(first, den), Fraction(joint, den)


def main():
    rng = random.Random(202612121029)
    summary = []
    for n, primes in [(9,[3]),(15,[3,5]),(25,[5]),(45,[3,5])]:
        exact = posterior_events(n,primes,3)
        observed = [0,0]
        for _ in range(TRIALS):
            d = sample(n,3,{0:(2,1),1:(2,1)},rng=rng)
            events = [(d.values[i]-d.marks[i]-4)%n == 0 for i in (0,1)]
            observed[0] += events[0]
            observed[1] += all(events)
        assert all(abs(x/TRIALS-float(y)) <= 6/sqrt(TRIALS) for x,y in zip(observed,exact))
        summary.append(dict(n=n,exact=list(map(str,exact)),matches=observed))

    rough_modulus = 11**2*13
    zeros, marks = Counter(), {p:Counter() for p in (11,13)}
    for _ in range(TRIALS):
        d = sample(rough_modulus,2,{0:(1,0),1:(0,1)},rng=rng)
        for s,t in zip(d.values,d.marks.values()):
            for p in (11,13):
                zeros[p] += (s%p == 0)
                marks[p][t%p] += 1
    for p in (11,13):
        assert abs(zeros[p]/(2*TRIALS)-1/(2*p-1)) <= 6/sqrt(TRIALS)
        assert len(marks[p])==p
        assert max(abs(x/(2*TRIALS)-1/p) for x in marks[p].values()) <= 6/sqrt(TRIALS)

    for invalid in [{0:(1,1)},{1:(4,1)},{3:(1,0)},{-1:(1,0)}]:
        try:
            sample(45,3,invalid,rng=rng)
        except ValueError:
            continue
        raise AssertionError(invalid)
    large = sample(2**255+45,128,{i:((1,0),(0,1),(2,1),(7,6))[i%4] for i in range(32)},
                   rng=random.Random(202612121030))
    assert len(large.values)==128 and len(large.marks)==32 and large.certified_fractional_bits==35
    payload = json.dumps(large.__dict__,sort_keys=True)+'\n'
    print(json.dumps(dict(draws_per_case=TRIALS,small=summary,rough_zero_counts=dict(zeros),
                          large_replay_sha256=hashlib.sha256(payload.encode()).hexdigest(),
                          certified_fractional_bits=large.certified_fractional_bits),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
