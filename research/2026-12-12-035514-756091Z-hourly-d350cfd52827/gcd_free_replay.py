"""Verify the signed square-product relation space without using any supplied prime factorization."""
from collections import deque
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import hashlib
import json
import sys


def gcd_free_basis(values):
    active={abs(v) for v in values if abs(v)>1}
    checks=deque(combinations(sorted(active),2))
    while checks:
        a,b=checks.popleft()
        if a not in active or b not in active or a==b: continue
        g=gcd(a,b)
        if g==1:continue
        active.remove(a);active.remove(b)
        for new in sorted({g,a//g,b//g}):
            if new==1 or new in active:continue
            checks.extend((new,other) for other in active)
            active.add(new)
    basis=sorted(active)
    assert all(gcd(a,b)==1 for a,b in combinations(basis,2))
    return basis


def kernel(n,rows):
    values=[v for v,_ in rows]
    basis=gcd_free_basis(values)
    nonsquares=[isqrt(B)**2!=B for B in basis]
    pivots={};rels=[]
    for i,D in enumerate(values):
        d=abs(D);m=int(D<0)
        for j,B in enumerate(basis):
            exponent=0
            while d%B==0:
                exponent+=1;d//=B
            if exponent%2 and nonsquares[j]:m|=1<<(j+1)
        assert d==1
        r=1<<i
        while m:
            j=m.bit_length()-1
            if j not in pivots:
                pivots[j]=m,r;break
            m^=pivots[j][0];r^=pivots[j][1]
        if not m:
            indices=[j for j in range(i+1) if (r>>j)&1]
            d=prod(values[j] for j in indices);assert d>0
            R=isqrt(d);assert R*R==d
            Z=prod(rows[j][1] for j in indices)%n
            assert (Z*Z-R*R)%n==0 and gcd(R,n)==1
            rels.append([indices,gcd(Z-R,n),gcd(Z+R,n)])
    return len(pivots),rels,len(basis)


def main(source):
    contents=Path(source).read_bytes()
    assert hashlib.sha256(contents).hexdigest()=="4a4faab5619c3ff7a9777280b1da7aebdaf30432cdf91780824f0d6e921b77a6"
    collected=[]
    for p in json.loads(contents)["panels"]:
        n=p["N"]; blocks={}
        pooled=[]
        for row in p["rows"]:
            for a in (row["lower"][0],row["lower"][2]):
                blocks.setdefault(a,[])
            for extension in row["prime_extensions"]:
                for point in extension.get("channels",[]):
                    x,y,z=point["point"];L=point["lower"]
                    if gcd(x*y*z,n)!=1:continue
                    D=row["color"]*L*(x-y)*(x+y)
                    assert (D-z*z)%n==0
                    pooled.append((D,z));blocks[L].append((D,z))
        rank,rels,atoms=kernel(n,pooled)
        assert rank==p["combined"]["rank"] and len(rels)==p["combined"]["nullity"]
        for L,rows in blocks.items():
            r,k,_=kernel(n,rows)
            assert r==p["by_lower_prime"][str(L)]["rank"] and len(k)==p["by_lower_prime"][str(L)]["nullity"]
        collected.append({"N":n,"unit_columns":len(pooled),"pairwise_coprime_bases":atoms,
                          "rank":rank,"nullity":len(rels),"lower_prime_groups":len(blocks)})
    # A sign dependency involving composite bases and a genuine nontrivial CRT sign.
    n=77;z1=12
    z2=next(z for z in range(1,n) if (z*z+90)%n==0 and 1<gcd(z*z1-30,n)<n)
    r,k,_=kernel(n,[(-10,z1),(-90,z2)])
    assert r==1 and len(k)==1 and set(k[0][1:])=={7,11}
    return {"source_sha256":hashlib.sha256(contents).hexdigest(),"used_input_factorizations":False,
            "real_panels":collected,"constructed_sign_test":{"N":77,"signed_values":[-10,-90],
                    "roots":[z1,z2],"kernel_rank":len(k),"gcds":k[0][1:]}}


if __name__=="__main__":
    print(json.dumps(main(sys.argv[1]),indent=2))
