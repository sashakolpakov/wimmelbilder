from fractions import Fraction as F
from math import isqrt
from random import Random
from itertools import product
from golden_rows import carrier
import json

def main():
    rng=Random(202612130)
    full=sampled=steps=0
    for n,p in [(175,5),(221,13),(245,5),(385,5),(10403,101),
                (662567649291894123593736562778652219327064249535459777947332706732860013,
                 664613997892457936451903530140184963)]:
        C=n
        q=n//p
        s=(p-1)//2
        m=n*C
        c=carrier(C)
        for j in range(1,isqrt(n).bit_length()+1):
            v=(2*C+2**j)//(2*2**j)
            if n<=385:
                choices=product(range(1-s,s-1),range(q))
            else:
                choices=[(rng.randrange(s-1)-rng.randrange(s),rng.randrange(q)) for _ in range(16)]
            for w,idx in choices:
                A=p*(v+C*idx)+2*w
                u=8*((1+n*c)*A%m)//m
                z=8*((1+n*(c+1))*A%m)//m
                zeta=F(z-u,8)
                low=p%(1<<(j-1))
                correct=min((low,low+(1<<(j-1))),
                            key=lambda x:abs((zeta-F(x,1<<j)+F(1,2))%1-F(1,2)))
                assert correct==p%(1<<j)
                full+=int(n<=385)
                sampled+=int(n>385)
            steps+=1
    print(json.dumps(dict(exhaustive_native_fibers=full,sampled_native_fibers=sampled,binary_centers=steps),
                     sort_keys=True,indent=2))
if __name__=='__main__':
    main()
