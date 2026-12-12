from fractions import Fraction as F
from collections import Counter
from math import lcm
from random import Random
import json

from conditional_sites import first_fiber, small_prime_sites


def exact(n,p,pads):
    lengths=[]
    for m in pads:
        top=m*n
        lows=[max(d for d in range(1,top) if mod%d==0) for mod in (top,3*top)]
        lengths.append(tuple(top-d for d in lows))
    grid=lcm(*(s for pair in lengths for s in pair))
    data=Counter()
    for u in range(grid):
        vals=[tuple(((m*n-rate)+rate*u//grid)%m for rate in pair)
              for m,pair in zip(pads,lengths)]
        data[tuple(zip(*vals))]+=F(1,grid)
    return data, lengths


class Replay:
    def __init__(self,u,j):
        self.u=u
        self.j=j
        self.calls=0
    def randrange(self,*args):
        result=(self.u,self.j)[self.calls]
        self.calls+=1
        assert result in range(*args)
        return result


def main():
    checked=0
    random_calls=0
    rng=Random(202612123)
    for n in (4,6,8,9,12,15,18,27):
        p=2 if n%2==0 else 3
        pads=(p,p*p)
        reference,lengths=exact(n,p,pads)
        data=Counter()
        turns=n-n//p
        vectors={first for first,second in reference}
        for first in vectors:
            a,b=first_fiber(pads,first)
            grid=lcm(a.denominator,b.denominator,*(rate for _,rate in lengths))
            for k in range(int(a*grid),int(b*grid)):
                for j in range(turns):
                    pair=small_prime_sites(n,pads,Replay(k,j),first=first)
                    data[pair]+=F(1,grid*turns)
        assert data==reference
        checked+=len(data)
        for i in range(8):
            a,b=small_prime_sites(n,(1,p,p*p,n),rng)
            assert a[0]==b[0]==0 and all(0<=v<n for v in a+b)
            random_calls+=1
    print(json.dumps(dict(cases=8,positive_joint_atoms=checked,seeded_draws=random_calls),
                     indent=2,sort_keys=True))
if __name__=='__main__':
    main()
