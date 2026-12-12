from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
import json, random
import haar_tilted_quadratics as kernel

class Choice(Exception):
    pass

class Branch:
    def __init__(self, choices):
        self.choices=iter(choices)
    def randrange(self, n):
        try: return next(self.choices)
        except StopIteration: raise Choice(n)

def first_distribution(n):
    out=Counter()
    def walk(choices,mass):
        try: out[kernel.first_value(n,Branch(choices))]+=mass
        except Choice as new:
            count=new.args[0]
            for j in range(count): walk(choices+[j],mass/count)
    walk([],F(1))
    return out

def verify(n):
    primes = [p for p in range(2,n+1) if n%p==0 and all(p%j for j in range(2,int(p**0.5)+1))]
    squares = {p:Counter(x*x%p for x in range(p)) for p in primes}
    actual=first_distribution(n)
    for t in range(n):
        assert actual[t]==F(prod(squares[p][t%p] for p in primes),n)
    profiles=[(1,1),(-1,-1),(-1,F(1,2),1)]
    for ks in profiles:
        W=prod(1+F(k,2) for k in ks)
        for steps in (1,2,4):
            words=[0]*(steps-1)+[1]
            assert kernel.estimate_normalizer(n,ks,rng=Branch(words))==1+(W-1)*steps/n
    cases=0
    for seed,tilted in product((2,3,5,7),(False,True)):
        bank=kernel.sample(n,profiles[-1],tilted=tilted,include_target=True,rng=random.Random(seed))
        u=bank['U']; assert gcd(u,n)==1
        for row in bank['rows']:
            a,b,s,e,z,t=map(row.__getitem__,['A','B','S','E','Z','second_target'])
            assert (u*u+a*u+b)%n==s and (1+a+b+e)%n==z
            assert gcd(t,n)==1
            w=(u**4+a*u*u+b)%n
            for p in primes:
                assert squares[p][s%p]>0
                if w%p: assert squares[p][t*pow(w,-1,p)%p]>0
            cases+=1
    return dict(n=n,first_probability_checks=n,geometric_tickets=9,smoke_rows=cases)

ns=(9,15,21,25,27,45,175)
cases=[verify(n) for n in ns]
n=(1<<62)+1
large=kernel.sample(n,[F(2,3),F(-1)],tilted=True,include_target=True,rng=random.Random(359))
print(json.dumps(dict(cases=cases,larger_modulus=n,larger_seed=359,larger_rows=large),indent=2,sort_keys=True))
