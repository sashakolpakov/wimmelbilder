"""Compare full residue-pair calls to a known-endpoint LattE replay."""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import isqrt,lcm
from pathlib import Path
from random import Random
import json
import sys

parser=argparse.ArgumentParser()
parser.add_argument('counter_module',type=Path)
parser.add_argument('source_module',type=Path)
parser.add_argument('count')
args=parser.parse_args()
sys.path[:0]=[str(args.counter_module.resolve()),str(args.source_module.resolve())]
from shared_gap import Counter
from quantile_residues import sample

n=662567649291894123593736562778652219327064249535459777947332706732860013
m=2**100
counter=Counter(args.count)
stats={}

def factor_requested(n):
    raise RuntimeError('A large fixture requested complete factorization')

draws=[sample(n,m,Random(i+310),lower=isqrt(n//2),factor_backend=factor_requested,stats=stats)
       for i in range(32)]
# The following independently graded counts use the known endpoints.
p=664613997892457936451903530140184963
q=n//p
assert p*q==n and p<=q<=2*p
period=lcm(n-q,n-3*q)
d1=period//(n-q)
d3=period//(n-3*q)
matrix=[[1,0,0],[1,-d1*m,0],[1,0,-d3*m]]
scale=1<<(2*n.bit_length()+4)
for i,got in enumerate(draws):
    rng=Random(i+310)
    while True:
        c1,c3=rng.randrange(m),rng.randrange(m)
        prefix=rng.randrange(scale)
        s1=d1*((c1-q)%m)
        s3=d3*((c3-3*q)%m)
        count=counter.image_box(matrix,[(0,period-1),(s1,s1+d1-1),(s3,s3+d3-1)])
        inside=Fraction(m*m*count*scale,2*period)-prefix
        if inside>=1 or (inside>0 and rng.randrange(inside.denominator)<inside.numerator):
            assert got==(c1,c3)
            break
print(json.dumps(dict(draws=len(draws),modulus=m,bits=n.bit_length(),
                      count_calls=counter.calls,sampler=stats,
                      digest=sha256(json.dumps(draws).encode()).hexdigest()),sort_keys=True,indent=2))
