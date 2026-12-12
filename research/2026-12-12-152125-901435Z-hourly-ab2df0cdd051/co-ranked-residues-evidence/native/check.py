"""Compare direct LattE counts for the rank coordinate with the fast formula."""
import argparse
from fractions import Fraction
from math import lcm
from pathlib import Path
import sys

parser=argparse.ArgumentParser()
parser.add_argument('counter_module', type=Path)
parser.add_argument('source_module', type=Path)
parser.add_argument('count')
args=parser.parse_args()
sys.path[:0]=[str(args.counter_module.resolve()),str(args.source_module.resolve())]
from shared_gap import Counter
from quantile_residues import cell_mass

counter=Counter(args.count)
p0,q0=664613997892457936451903530140184963,996920996838686904677855295210326351
cases=[(7,11,2,(0,1)),(13,29,9,(4,8)),(23,37,32,(0,9)),
       (p0,q0,2**40,(0,0)),(p0,q0,2**40,(123,543)),
       (p0,q0,2**40-1,(123,543))]
for p,q,m,(c1,c3) in cases:
    n=p*q
    period=lcm(n-q,n-3*q)
    s1=period//(n-q)
    s3=period//(n-3*q)
    b1=(c1-q)%m
    b3=(c3-3*q)%m
    matrix=[[1,0,0],[1,-s1*m,0],[1,0,-s3*m]]
    bounds=[(0,period-1),(s1*b1,s1*(b1+1)-1),(s3*b3,s3*(b3+1)-1)]
    observed=counter.image_box(matrix,bounds)
    assert Fraction(observed,period)==cell_mass(n,p,m,c1,c3)
    print(n.bit_length(),m,c1,c3,observed,period,flush=True)
