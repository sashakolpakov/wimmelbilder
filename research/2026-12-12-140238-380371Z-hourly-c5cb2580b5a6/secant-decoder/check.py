"""Physical oracle and finite controls; no oracle or native factors enter decoder.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil,gcd,isqrt,prod
import json
import random
from decoder import (Inconclusive,crossing_box,factor_in_box,six_reading_box,two_reading_pair_box)


def isprime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))


def nextprime(x):
    x=max(3,ceil(x))
    x+=1-x%2
    while not isprime(x):
        x+=2
    return x


def divisors(fac):
    values=[1]
    for p,a in sorted(fac.items()):
        values=[d*p**i for d in values for i in range(a+1)]
    return values


def dense_front(n,three):
    D=1
    ds=[]
    p=3
    while D**(3 if three else 2)<n:
        r=nextprime(p)
        ds.append((r,1))
        D*=r
        p=r+2
    return D,ds


def study(centers,rng):
    primes=[nextprime(p) for p in centers]
    n=prod(primes)
    D,dfac=dense_front(n,len(centers)>2)
    summary={"n":n,"D":D,"native_fixture":primes}
    if gcd(n,D)>1:
        summary["front_factor"]=gcd(n,D)
        return summary
    C=n*D
    all_factors=Counter(primes)
    all_factors.update(dict(dfac))
    divs=divisors(all_factors)
    S=Q(n,D)
    def at(l):
        F=min(e*l+C//e for e in divs)
        active={e for e in divs if e*l+C//e==F}
        return F,active
    menu=[]
    for band in [Q(2,25),Q(4,25),Q(8,25)]:
        options=[]
        for off,den in product([-1,0,1],[512,256,128]):
            mid=band+Q(off,128)
            a=nextprime(S*(mid-Q(1,den)))
            b=nextprime(S*(mid+Q(1,den)))
            if a>=b or C%a==0 or C%b==0:
                continue
            ya,aa=at(a)
            yb,bb=at(b)
            common=aa & bb
            options.append({"coords":(a,b),"values":(ya,yb),"active":sorted(common),"key":(off,den)})
        menu.append(options)
    stable=[]
    public=None
    for combo in product(*menu):
        if all(p["key"]==(0,256) for p in combo):
            public=combo
        if any(len(p["active"])!=1 for p in combo):
            continue
        e1,e2,e3=[p["active"][0] for p in combo]
        if not e1>e2>e3 or e2//gcd(D,e2) in (1,n):
            continue
        if max(e2*combo[1]["coords"][1],C//e2)>=n:
            continue
        stable.append(combo)
    summary["listed_options"]=list(map(len,menu))
    summary["qualifying_triples"]=len(stable)
    def grade(combo,label):
        slopes=[p["active"][0] if len(p["active"])==1 else None for p in combo]
        good=bool(all(slopes) and slopes[0]>slopes[1]>slopes[2] and
                  1 < slopes[1]//gcd(D,slopes[1]) <n and
                  max(slopes[1]*combo[1]["coords"][1],C//slopes[1])<n)
        E=isqrt(isqrt(n**3))
        out={"kind":label,"primes":[p["coords"] for p in combo],"stable_slopes":slopes,
             "middle_is_certified":good,"E":E}
        modes=[]
        def handle(name,make_box):
            try:
                box=make_box()
            except Inconclusive:
                modes.append({"mode":name,"status":"inconclusive"})
                return None
            if good:
                assert box[0]<=slopes[1]<=box[1],(n,slopes,box)
            result=factor_in_box(n,dfac,box,cap=3_000_000)
            if result["factor"] is not None:
                assert 1<result["factor"]<n and n%result["factor"]==0
            if good:
                assert result["status"]!="empty"
            modes.append(dict(mode=name,box=box,**result))
            return box
        if good:
            exact_crossings=[Q(D*D,slopes[i]*slopes[j]) for i,j in ((0,1),(0,2),(1,2))]
            H=1<<n.bit_length()
            bounds=[(Q(int(x*H),H),Q(ceil(x*H),H)) for x in exact_crossings]
            handle("external_rounded_crossings",lambda:crossing_box(D,bounds))
        def readings(A,B,gain,errors):
            return [[(l,A+B*l+gain*(v+err)) for l,v,err in zip(
                    entry["coords"],entry["values"],errors[2*i:2*i+2])]
                    for i,entry in enumerate(combo)]
        A=Q(n**2)+Q(1,13)
        B=-n+Q(7,19)
        noerr=[0]*6
        def eqtest(errors):
            base=readings(0,0,1,errors)
            try:
                canonical=six_reading_box(n,D,base,E if any(errors) else 0)
            except Inconclusive:
                canonical=None
            for g in (Q(7,3),Q(-11,5)):
                seq=readings(A,B,g,errors)
                try:
                    shifted=six_reading_box(n,D,seq,abs(g)*(E if any(errors) else 0))
                except Inconclusive:
                    shifted=None
                assert shifted==canonical
            return canonical
        eqtest(noerr)
        handle("exact_six_unknown_negative_gain",lambda:six_reading_box(n,D,readings(A,B,-7,noerr),0))
        handle("exact_four_additive_only",lambda:two_reading_pair_box(n,D,readings(A,B,1,noerr)[:2],0))
        errors_alt=[E,-E,E,-E,E,-E]
        errors_rand=[rng.randint(-E,E) for _ in range(6)]
        for name,errors in (("alternating",errors_alt),("random",errors_rand)):
            eqtest(errors)
            handle("six_"+name,lambda:six_reading_box(n,D,readings(A,B,Q(-11,5),errors),Q(11,5)*E))
            handle("four_"+name,lambda:two_reading_pair_box(n,D,readings(A,B,1,errors)[:2],E))
        out["runs"]=modes
        return out
    summary["runs"]=[]
    if public:
        summary["runs"].append(grade(public,"ungraded_public_triple"))
    if stable:
        best=max(stable,key=lambda combo:min(p["coords"][1]-p["coords"][0] for p in combo))
        summary["runs"].append(grade(best,"graded_stable_triple"))
    return summary


def main():
    rng=random.Random(202612121351)
    fixtures=[study(l,rng) for l in [(10000,18000),(1000000,1700000),
                                     (10000,12000,14000),(10000,10000,17000)]]
    try:
        crossing_box(15,[(Q(1),Q(1)),(Q(0),Q(1)),(Q(1),Q(1))])
    except Inconclusive:
        pass
    else:
        raise AssertionError("zero lower endpoint accepted")
    print(json.dumps({"fixtures":fixtures,"invalid_positive_crossing_rejected":True},
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
