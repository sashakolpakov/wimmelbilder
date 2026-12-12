"""Try a bounded stream of native draws, given only N and the public exponent."""
import argparse
import json
from random import Random
from check_cyclotomic_tensor_cube_j30_20261212 import AXES, extract

def run(n,E,seed,cap):
    rng=Random(seed)
    counts={}
    for trial in range(1,cap+1):
        polys=[[rng.randrange(n) for _ in range(d)]+[1] for d in AXES]
        z=[rng.randrange(n) for _ in range(30)]
        data=dict(N=n,E=E,polys=polys,z=z)
        g,delta,_=extract(data)
        counts[g]=counts.get(g,0)+1
        if 1<g<n:
            return dict(seed=seed,attempts=trial,cap=cap,gcd_counts=counts,
                        factor=g,public_input=data)
    return dict(seed=seed,attempts=cap,cap=cap,gcd_counts=counts,factor=None)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('N',type=int)
    parser.add_argument('E',type=int)
    parser.add_argument('--seed',type=int,default=20261212)
    parser.add_argument('--cap',type=int,default=120)
    args=parser.parse_args()
    print(json.dumps(run(args.N,args.E,args.seed,args.cap),indent=2))
