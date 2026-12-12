from collections import Counter
import json
from math import isqrt
from flint import acb, arb
from check import direct_joint

def main():
    total=Counter()
    for n in (25,35,49,55,77,125,143,175,221):
        p=next(k for k in range(2,isqrt(n)+1) if n%k==0)
        for r in (5,7,11,13,17,19):
            M=n*r
            P=min(p,r)
            h=(r-1)//2
            den,law=direct_joint(M,M//P)
            amounts=Counter()
            for (x,y),number in law.items():
                amounts[(1-h)*x+h*y]+=number
            residues=[0]*r
            for z,w in amounts.items():
                residues[z%r]+=w
            if r<=p:
                explicit=Counter(M+i-j for i in range(h-1) for j in range(h))
                assert set(amounts)==set(explicit)
                assert all(w*h*(h-1)==den*explicit[z] for z,w in amounts.items())
                H=sum((acb(0,2*arb.pi()*j/r).exp()*count for j,count in enumerate(residues)),acb(0))/den
                assert abs(H).lower() > (4/(arb.pi()**2)).upper()
                total["resonant"]+=1
            else:
                assert all(w*r==den for w in residues)
                total["uniform_nulls"]+=1
            total["equal_pivot"]+=int(r==p)
            total["nonleast_present"]+=int(n%r==0 and r>p)
            total["suites"]+=1
    print(json.dumps(dict(total),sort_keys=True,indent=2))

if __name__=='__main__':
    main()
