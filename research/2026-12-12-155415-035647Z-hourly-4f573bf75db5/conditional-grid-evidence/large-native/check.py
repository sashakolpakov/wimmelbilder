"""Independent forward check. Point this at the archived conditional_grid.py."""
from collections import Counter
from fractions import Fraction
from math import gcd
from random import Random
import sys
import json

sys.path.insert(0,sys.argv[1])
import conditional_grid as source

P=664613997892457936451903530140184963
Q=996920996838686904677855295210326351
N=P*Q
S=(P-1)//2
CUTS=(Fraction(0),Fraction(1,3),Fraction(9,16),Fraction(1))

def verify(x,k,seed):
    kind,label,ticket,counts=source.sample(N,k,x,CUTS,semiprime=True,rng=Random(seed))
    assert kind=="label"
    # Sorted grid from reduction of the complete uniform native branch.
    step_den=S//gcd(k,S)
    frac=lambda z: z-z.numerator//z.denominator
    phase=frac(Fraction(k*step_den,S)*(S-1)*x)
    endpoints=[]
    for t in CUTS:
        z=step_den*t
        count=z.numerator//z.denominator + int(phase<frac(z))
        endpoints.append(Fraction(count,step_den))
    low,high=ticket.enclosure()
    assert endpoints[label]<=low and high<=endpoints[label+1]
    counts["stage_sum"]=counts.pop("max_stage",0)
    counts["verified_enclosures"]=1
    return counts

public=Counter()
for x in (Fraction(2,7),Fraction(85,128)):
    for k in ((1<<256)+1,(1<<1024)+3):
        for seed in range(4):
            public.update(verify(x,k,3000+seed))
planted=verify(Fraction(2,7),S,135)
assert planted["factor_assisted_labels"]==1
print(json.dumps({"fixture_bits":N.bit_length(),"public_harmonic_bits":[257,1025],
  "public_draw_totals":dict(sorted(public.items())),
  "supplied_factor_positive_control":dict(sorted(planted.items()))},indent=2,sort_keys=True))
