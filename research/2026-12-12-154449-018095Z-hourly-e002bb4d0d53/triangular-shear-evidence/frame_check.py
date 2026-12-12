"""Finite grading of previously specified polynomial frame menus."""
from itertools import combinations_with_replacement
from math import isqrt
import json


def prime(v):
    return v > 1 and all(v % d for d in range(2,isqrt(v)+1))


def next_prime(v):
    return next(i for i in range(v+1,2*v+1) if prime(i))


def frames(n,m):
    z=n%m
    return ((1,0,0,1),(1,z,0,1),(1,0,z,1),(z,1,-1,0),(1+z*z,z,z,1))


def cross(h):
    return tuple((u,v) for u in range(-h,h+1) for v in range(-h,h+1)
                 if (u or v) and max(1,abs(u))*max(1,abs(v))<=h)


def literal(m,rset,B,n):
    a,b,c,d=B
    candidates=set()
    for x,y in rset:
        u=(x*a+y*c)%m
        v=(x*b+y*d)%m
        if v:
            p=2*(u*pow(v,-1,m)%m)+1
            if 5<=p<=isqrt(n) and n%p==0:
                candidates.add(p)
    return candidates


def main():
    answers=[]
    counts={"pair_height_grades":0,"literal_frame_checks":0}
    for X in (512,1024,4096):
        primes=[p for p in range(X,2*X+1) if prime(p)]
        moduli=[next_prime(3*X),next_prime(4*X)]
        inverses=[[0]+[pow(j,-1,m) for j in range(1,m)] for m in moduli]
        for H in (4,8):
            frequencies=cross(H)
            lookup=[{None if v==0 else u*inv[v%m]%m for u,v in frequencies}
                    for m,inv in zip(moduli,inverses)]
            hits=[[0]*5 for _ in range(2)]
            union=picked=0
            for pair_index,(p,q) in enumerate(combinations_with_replacement(primes,2)):
                n=p*q
                found_any=selected=False
                for j,m in enumerate(moduli):
                    menu=frames(n,m)
                    for k,(a,b,c,d) in enumerate(menu):
                        v1=(a-((p-1)//2)*b)%m
                        v2=(c-((p-1)//2)*d)%m
                        slope=None if v1==0 else -v2*inverses[j][v1]%m
                        hit=slope in lookup[j]
                        if pair_index<40:
                            assert hit==(p in literal(m,frequencies,menu[k],n))
                            counts["literal_frame_checks"]+=1
                        hits[j][k]+=hit
                        found_any|=hit
                        if j==(n//2)%2 and k==n%5:
                            selected=hit
                union+=found_any
                picked+=selected
            size=len(primes)*(len(primes)+1)//2
            counts["pair_height_grades"]+=size
            answers.append(dict(X=X,H=H,moduli=moduli,primes=len(primes),pairs=size,
                                raw_nonzero_frequencies=len(frequencies),per_frame_hits=hits,
                                either_modulus_any_frame=union,selected_frame_and_modulus=picked))
    print(json.dumps(dict(counts=counts,results=answers),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
