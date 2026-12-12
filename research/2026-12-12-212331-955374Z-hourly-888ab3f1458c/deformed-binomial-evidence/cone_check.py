"""Check the lifted one-dimensional signed cones before summing them."""
from functools import lru_cache
from itertools import product
from math import comb
import json


def times(a,b,m):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1))%m for i in range(len(a)))


def power(a,k,m):
    out=(1,)+(0,)*(len(a)-1)
    while k:
        if k&1:
            out=times(out,a,m)
        a=times(a,a,m)
        k//=2
    return out


def choose(a,j):
    return (-1)**j*comb(j-a-1,j) if a<0 else comb(a,j)


@lru_cache(None)
def coefficient(j,d,e,m):
    """[t^(j+1)] (1+t)^(e(j+d)) (t/[1−(1+t)^e])^(j+1)."""
    lim=j+1
    den=tuple(-choose(e,i+1)%m for i in range(lim+1))
    inv0=pow(den[0],-1,m)
    inverse=[inv0]
    for i in range(1,lim+1):
        inverse.append(-inv0*sum(den[l]*inverse[i-l] for l in range(1,i+1))%m)
    raised=power(tuple(inverse),lim,m)
    return sum(choose(e*(j+d),i)*raised[lim-i] for i in range(lim+1))%m


def cone(d,e,n,beta,s,use_nilpotent):
    m=n**beta
    eta=(1+n,1+n)+(0,)*(s-1)
    delta=(n,1+n)+(0,)*(s-1)
    running=[0]*(s+1)
    for j in range(beta+s if use_nilpotent else 1):
        scale=coefficient(j,d,e,m)
        v=power(delta,j,m)
        running=[(x+scale*y)%m for x,y in zip(running,v)]
    return times(power(eta,d,m),tuple(running),m)


def main():
    total=changes=0
    for n,beta,s,e,length,d in product((9,15,25,35),(2,3),(1,2,3),(-2,-1,1,2),(1,2,7,25),(0,3)):
        m=n**beta
        eta=(1+n,1+n)+(0,)*(s-1)
        desired=tuple(sum(items)%m for items in zip(*(power(eta,j,m) for j in range(d,d+length))))
        for use_nilpotent in (False,True):
            left=cone(d,e,n,beta,s,use_nilpotent)
            right=cone(d+length,e,n,beta,s,use_nilpotent)
            value=tuple((a-b)%m for a,b in zip(left,right))
            if use_nilpotent:
                assert value==desired
            else:
                changes+=value!=desired
        total+=1
    return dict(cases=total,corrected_agreements=total,uncorrected_disagreements=changes)

if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
