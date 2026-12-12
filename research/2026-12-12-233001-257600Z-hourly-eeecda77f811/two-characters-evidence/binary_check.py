"""Large-count exact sampler traces. The n=77 native fixture is prescribed."""
from collections import Counter
from fractions import Fraction as F
from math import gcd
from random import Random
import json

from sampler import Sampler

def main():
    n=2**127-1
    tiny=F(1,2**254)
    spectra=[("centered",n,F(1,2),-F(n,2**201),F(1,2**200)),
             ("offset",n,F(1,2),F(1,7),F(1,2**200)),
             ("rare",n,tiny,F(0),F(1,2)),
             ("complement",n,1-tiny,-F(n,2),F(1,2)),
             ("broad",2**80+1,F(1,3),F(2,7),-F(2,5))]
    rng=Random(2470313)
    result=[]
    for label,m,p,a,y in spectra:
        sampler=Sampler(m,p,a,y)
        stats=Counter()
        samples=[sampler.draw(rng,stats) for _ in range(16)]
        assert all(0<=k<=m and sampler.plan.phase(k)!=0 for k in samples)
        row={"label":label,"degree_bits":m.bit_length(),"branch":sampler.plan.branch,
             "first":str(samples[0]),"last":str(samples[-1]),"stats":dict(stats)}
        if label in ("rare","complement"):
            counts=[k if label=="rare" else m-k for k in samples]
            assert all(k%2 for k in counts)
            q=tiny
            # f(3)/f(1)≤R, f(k+2)/f(k)≤R for all odd k≥1.
            R=(m*q/(1-q))**2/6
            assert R/(1-R)<F(1,2**254)
            row["conditional_nonsingle_upper"]="2^-254"
            row["one_rare_letter"]=counts.count(1)
            row["proper_native_gcds"]=sum(1<gcd(pow(2,1+5*k,77)-1,77)<77 for k in counts)
        result.append(row)
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
