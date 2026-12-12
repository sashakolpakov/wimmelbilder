from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import hashlib, json, random, sys
from flint import arb, ctx, fmpq

root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root))
import fejer_aligned_sampler as s
assert hashlib.sha256((root/'fejer_aligned_sampler.py').read_bytes()).hexdigest()=='3075e0196a2299dbed8f0989f01f988d02e69c6ed6361e1fde81d71093f520f0'

class Need(Exception):
    pass

class Branch:
    def __init__(self,path):
        self.path=iter(path)
    def randrange(self,*args):
        choices=range(*args)
        try: return next(self.path)
        except StopIteration: raise Need(choices)

def conditional_program(values,p,q):
    out=Counter()
    def discover(path,weight):
        try:
            vector=s._rare_y(values,p,q,Branch(path))
        except Need as e:
            choices=e.args[0]
            for c in choices:
                discover(path+(c,),weight/len(choices))
        else: out[vector]+=weight
    discover((),F(1))
    return out

def direct(values,p,q):
    sq=Counter(i*i%p for i in range(p))
    out=Counter()
    for u in range(1,p):
        rows=[]
        for v in values:
            row=Counter()
            for a,b in product(range(p),repeat=2):
                x=(u*u+a*u+b)%p
                z=(u**4+a*u*u+b)%p
                if x==v%p and sq[x]*sq[z]:
                    y=(1+a+b)%p
                    c=next(t for t in range(y,p*q,p) if t%q==v%q)
                    row[c]+=sq[x]*sq[z]
            rows.append(row)
        for vector in product(*(r.keys() for r in rows)):
            weight=1
            for r,x in zip(rows,vector): weight*=r[x]
            out[vector]+=weight
    mass=sum(out.values())
    return {x:F(c,mass) for x,c in out.items()}

def main():
    fibers=atoms=coins=0
    for p,q in [(3,5),(5,7),(7,5)]:
        squares=sorted({x*x%p for x in range(p)})
        for h in (1,2):
            for vals in product(squares,repeat=h):
                values=tuple(next(t for t in range(x,p*q,p) if t%q==(j+2)%q) for j,x in enumerate(vals))
                d=direct(values,p,q)
                assert conditional_program(values,p,q)==d
                fibers+=1;atoms+=len(d)
    with ctx.workprec(192):
        for n in (15,35,77,99):
            for D in sorted({2,3,(n-1)//2}):
                bands,_,_=s._envelope(n,D)
                for e in range(1,n):
                    r=min(e,n-e)
                    env=next(v for lo,hi,v in bands if lo<=r<=hi)
                    if D*e%n:
                        prob=(D+2*sum((D-j)*arb(fmpq(2*j*e,n)).cos_pi() for j in range(1,D)))/(n*D)
                    else: prob=arb(0)
                    ratio=prob/arb(fmpq(env.numerator,env.denominator))
                    for seed in range(4):
                        rng=random.Random(seed)
                        prefix=0
                        for i in range(1,8):
                            prefix=(prefix<<16)+rng.getrandbits(16)
                            if ratio>=arb(fmpq(prefix+1,1<<(16*i))): expected=True;break
                            if ratio<=arb(fmpq(prefix,1<<(16*i))): expected=False;break
                        else: raise AssertionError('undecided reference stream')
                        for backend in ('rational','flint'):
                            assert expected==s._lazy_accept(n,D,e,env,random.Random(seed),backend)
                            coins+=1
    print(json.dumps(dict(exact_field_conditionals=fibers,distinct_conditional_atoms=atoms,
                          checked_backend_coin_decisions=coins,arb_precision=192),sort_keys=True,indent=2))

if __name__=='__main__':main()
