"""Replay the public sampler entry point using the same hidden-uniform ticket."""
import argparse
import json
from random import Random

from check_native import direct_records
from check_side import DirectCounter
from shared_gap import Counter, UniformTicket, generate


def compare(counter, n, t, a, seed):
    if a is None:
        rank = 2
    else:
        rank = len(a)
    got = generate(counter, n, t, Random(seed), rank=rank, multipliers=a)
    reference = Random(seed)
    if a is None:
        a = tuple(reference.randrange(n) for _ in range(rank))
    ticket = UniformTicket(reference, 3*n.bit_length()+rank+8)
    left = max(x for x in range(1,t+1) if n%x==0)
    stop = next(x for x in range(t+1,n+1) if n%x==0)
    want = ticket.select(direct_records(n,a,left,stop))
    assert got == (a,want)
    return got


def main(executable):
    direct = DirectCounter()
    cases = 0
    for n in (5,9,12,15):
        for t in range(1,n):
            for a in ((0,), (1,), (2,4), None):
                compare(direct,n,t,a,2309+cases)
                cases += 1
    native = Counter(executable)
    sample = compare(native,5,2,(1,2),17303)
    return dict(direct_cases=cases,native_calls=native.calls,native_output=sample)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('count')
    print(json.dumps(main(parser.parse_args().count), indent=2, sort_keys=True))
