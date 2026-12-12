from math import isqrt
from collections import Counter
import json

def prime(d):
    return d>=2 and all(d%i for i in range(2,isqrt(d)+1))

def recover(ell,tvals,values):
    M0=sum(values)%ell
    M1=sum(t*f for t,f in zip(tvals,values))%ell
    M2=sum(t*t*f for t,f in zip(tvals,values))%ell
    quarter=pow(4,-1,ell)
    maybe={M1*pow((a*quarter - e)%ell,-1,ell)%ell
           for a in (1,-1) for e in (0,1,-1) if (a*quarter-e)%ell}
    if ell<19:
        return maybe,None,None
    inv=M0*M2*pow(M1*M1,-1,ell)%ell
    branches={3%ell:0,13*pow(9,-1,ell)%ell:1,19*pow(25,-1,ell)%ell:-1}
    assert len(branches)==3
    lam=branches[inv]
    if lam==0:
        a,e=-M0,0
    else:
        a,e=M0*lam,M0
    result=M1*pow(a*quarter-e,-1,ell)%ell
    return maybe,result,lam

def run():
    stats=Counter(); exceptions=Counter(); maxlist=0
    for ell in range(7,264,4):
        if not prime(ell): continue
        stats['prime_arms']+=1
        c=[-1]*ell;c[0]=0
        for x in range(1,ell): c[x*x%ell]=1
        for kernel in (-1,1):
            ts=[t for t in range(1,ell) if c[t]==kernel]
            for s in range(1,ell):
                for o in (-1,1):
                    tie=(-s % ell) in ts
                    for e in ((-1,1) if tie else (0,)):
                        out=[o*c[(t+s)%ell] if (t+s)%ell else e for t in ts]
                        choices,answer,lam=recover(ell,ts,out)
                        assert s in choices and len(choices)<=6
                        maxlist=max(maxlist,len(choices))
                        stats['directed_vectors']+=1
                        if tie:stats['arbitrary_tie_vectors']+=1
                        if ell>=19:
                            assert answer==s and lam==(e*o*kernel if tie else 0)
                            stats['unique_recoveries']+=1
                        else:exceptions[ell]+=1
    return dict(**stats, maximum_first_moment_list=maxlist,small_list_cases=exceptions)

if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
