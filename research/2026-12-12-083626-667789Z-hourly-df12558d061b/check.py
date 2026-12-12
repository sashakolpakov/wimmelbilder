"""Exact finite enumeration of interpolation, the leading filter and scaling."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd,prod
import json

def chi(i,p):
    i=i%p
    return 0 if not i else 1 if pow(i,(p-1)//2,p)==1 else -1

def cubic(y,d,c,b,a,n):
    return (((d*y+c)*y+b)*y+a)%n

def transformed(n,d,c,b,a):
    i3=pow(3,-1,n)
    return ((d*b-c*c*i3)%n,(d*d*a-d*b*c*i3+2*c**3*i3**3)%n)

def observation(z,u,v,n):
    g=gcd(pow(z,n.bit_length(),n),n); h=n//g
    k=z*u*u%h
    return k+h*((v-k)*pow(h,-1,g)%g) if g>1 else k

def transform_check(n,polys,scramblers):
    count=0
    for d,c,b,a in polys:
        A,B=transformed(n,d,c,b,a); inv=pow(d,-1,n)
        for y in range(n):
            x=(d*y+c*pow(3,-1,n))%n
            z=cubic(y,d,c,b,a,n)
            zz=cubic(x,1,0,A,B,n)
            assert zz==d*d*z%n
            for u,v in scramblers:
                assert observation(z,u,v,n)==observation(zz,u*inv%n,v,n)
                count+=1
    return count

def partition(ys):
    return tuple(tuple(i for i,v in enumerate(ys) if v==u) for u in dict.fromkeys(ys))

def family(p):
    sign=[chi(i,p) for i in range(p)]
    ys=list(product(range(p),repeat=4))
    parts={b:i for i,b in enumerate(dict.fromkeys(map(partition,ys)))}
    configs=[(*y,parts[partition(y)]) for y in ys]
    rows=[]
    for target in ((1,1,1,1),(1,2,3,4)):
        signs=[sign[i] for i in target]
        total=[0]*len(parts); retained=0
        for d,c,b,a in product(range(p),repeat=4):
            evals=[sign[cubic(y,d,c,b,a,p)] for y in range(p)]
            k0,k1,k2,k3=[[1+u*s for u in evals] for s in signs]
            subtotal=0
            for y0,y1,y2,y3,i in configs:
                z=k0[y0]*k1[y1]*k2[y2]*k3[y3]
                total[i]+=z
                subtotal+=z
            if d:
                retained+=subtotal
        for groups,i in parts.items():
            w=F(1); used=1
            for j,g in enumerate(groups):
                k=len(g)
                used*=p-j
                w*=F(1+(p-1)*(2**(k-1) if len({signs[i] for i in g})==1 else 0),p)
            assert total[i]==p**4*used*w
        depressed=0
        for A,B in product(range(p),repeat=2):
            S=sum(sign[cubic(y,1,0,A,B,p)] for y in range(p))
            depressed+=prod(p+s*S for s in signs)
        assert retained==depressed*p*(p-1)
        rows.append({'p':p,'targets':target,'weighted_total':sum(total),'unit_lead_probability':str(F(retained,sum(total))),'tested_partitions':len(parts)})
    return rows

def main():
    data={'families':[row for p in (5,7) for row in family(p)]}
    data['all_mod5_changes']=transform_check(5,((d,c,b,a) for d in range(1,5) for c,b,a in product(range(5),repeat=3)),list(product(range(1,5),repeat=2)))
    data['mod175_changes']=transform_check(175,((d,c,b,a) for d in (1,2,3,4,6,9) for c,b,a in ((0,0,0),(1,2,3),(4,10,15),(7,25,35),(31,49,91))), [(1,2),(11,13)])
    print(json.dumps(data,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
