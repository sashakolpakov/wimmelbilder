from collections import Counter
from itertools import product
from math import gcd
import json
from shell import mixed
from check import chi,jac

CIRCUITS=(lambda x:1+x,lambda x:1+x*x,lambda x:3-x,lambda x:x*(x-1),lambda x:4*x+7,lambda x:2*x*x-5*x+11,lambda x:x+13)


def route(n,A,B):
    for value in (A,B):
        g=gcd(value,n)
        if 1<g<n:return 'factor',g
    if not A%n or not B%n:return 'zero',0
    return 'unit',B*pow(A,-1,n)%n


def run(p,q):
    n=p*q
    squares={x*x%n for x in range(n) if gcd(x,n)==1}
    v=mixed(p,q)
    e0=(1+v)*pow(2,-1,n)%n
    stats=Counter()
    def bank(a,b,D,e,seed,production):
        ref=None
        lab=[]
        z=seed
        for depth in range(3):
            idx=z%len(CIRCUITS)
            H=CIRCUITS[idx]
            kind,g=route(n,H(a),H(b))
            if not production:
                stats[kind]+=1
                x=((1-e)*a+e*b)%n
                y=jac(H(x),n)
            else:
                if kind=='zero':y=0
                elif kind=='factor':
                    # A proper factor has already been revealed. For the grade of the
                    # full mark law continue consistently with the retained orientation.
                    p1=g
                    p2=n//g
                    if ref is None: chosen=(p1,p2)[D]
                    else: chosen=p1 if chi(ref,p1)==(-1,1)[D] else p2
                    other=n//chosen
                    y=chi(H(a),other)*chi(H(b),chosen)
                    # Fix this orientation for all later marks by choosing a negative ratio.
                    if ref is None:
                        ref=next(t for t in range(1,n) if jac(t,n)==-1)
                        D=int(chi(ref,chosen)==1)
                else:
                    base=jac(H(a),n)
                    if jac(g,n)==1:y=base*(1 if g in squares else -1)
                    else:
                        if ref is None:ref=g
                        y=base*(-1,1)[D]*(1 if g*pow(ref,-1,n)%n in squares else -1)
            lab.append(y)
            z=3*z+y+2+depth
        return (a,b,seed,*lab)
    real=Counter();oracle=Counter()
    for a,b,seed in product((0,1),(2,3),range(7)):
        for e in (e0,1-e0):real[bank(a,b,0,e,seed,False)]+=1
        for D in (0,1):oracle[bank(a,b,D,None,seed,True)]+=1
    assert real==oracle
    return dict(n=n,source_paths=sum(real.values()),transcripts=len(real),graded_calls=dict(stats))


if __name__=='__main__':
    print(json.dumps([run(*i) for i in ((5,7),(7,11),(11,13),(13,17),(19,23))],indent=2,sort_keys=True))
