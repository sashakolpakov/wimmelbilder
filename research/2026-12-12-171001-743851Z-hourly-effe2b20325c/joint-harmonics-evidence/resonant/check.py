"""Registered exact native grading and public-branch demonstrations, Python 3."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from math import prod
from random import Random
import json
from resonant import Ticket, compile_cells, cumulative, native_masses, sample


class ExactTicket:
    """Only used to target the interior of known singleton-mass CDF intervals."""
    def __init__(self,x): self.x=x
    def bounds(self): return self.x,self.x
    def at_least(self,cut): return self.x>=cut


def actual_label(n,C,p,rows,W):
    v=(-2*pow(p,-1,C)*W)%C
    return tuple(bisect_right(cuts,F((a*v)%C,C))-1 for a,_,_,cuts in rows)


def rows_for(n,p,C,index):
    ts=((2,3),(3,6),(2,3),(3,6),(7,3),(5,2))[index]
    ks=((1,-(3*C//n)),(0,-(2*C//n)),(-1,1),(3*C//n,-(5*C//n)),(1,-1),(2*C//n,-(3*C//n)))[index]
    rows=[]
    for i,(t,k) in enumerate(zip(ts,ks)):
        z=(n*k*pow(C,-1,2*t))%(2*t)+(2*t if i else -2*t)
        a=(C*z-n*k)//(2*t)
        w=0 if p==5 and i==0 else (-1 if i else 1)
        v=-2*w*pow(p,-1,C)%C
        pivot=F((a*v)%C,C)
        cuts=sorted({F(0),F(1,3),F(1,2),pivot,(pivot-F(1,2**70))%1,(pivot+F(1,2**70))%1})
        rows.append((a,t,z,cuts))
    return rows


def discrete_fixture(n,p,C,index,rng):
    rows=rows_for(n,p,C,index)
    T,cells=compile_cells(n,C,rows)
    s=(p-1)//2
    q=n//p
    counts=Counter((q*(i-j)%T,i-j) for i in range(s-1) for j in range(s))
    denominator=s*(s-1)
    # Independent raw ordering uses the original discrete sites and their literal physical rows.
    actual=[]
    for k,multiplicity in sorted(counts.items()):
        actual.append((k,F(multiplicity,denominator),actual_label(n,C,p,rows,k[1])))
    direct_masses=[]
    by_r={}
    for key,mass,label in actual:
        by_r.setdefault(key[0],[]).append((F(key[1],p),mass,label))
    for r,lo,hi,label,_ in cells:
        points=[(mass,phase) for w,mass,phase in by_r.get(r,[])
                if (w==lo if lo==hi else lo<w<hi)]
        assert all(phase==label for _,phase in points)
        direct_masses.append(sum((mass for mass,_ in points),F(0)))
    modeled=native_masses(n,p,T,cells)
    assert direct_masses==modeled and sum(modeled)==1
    reference=cumulative(modeled)
    branch=Counter()
    for i in range(24):
        seed=rng.getrandbits(64)
        out,stats=sample(n,C,rows,Ticket(Random(seed),100))
        stable=Ticket(Random(seed),100)
        total=F(0)
        for _,mass,label in actual:
            total+=mass
            if not stable.at_least(total):
                assert out==label
                break
        branch[stats['branch']]+=1
    singleton=0
    for pos,(_,lo,hi,label,_) in enumerate(cells):
        if lo==hi and modeled[pos]:
            mid=reference[pos]-modeled[pos]/2
            out,stats=sample(n,C,rows,ExactTicket(mid))
            assert out==label and stats['branch']=='native'
            singleton+=1
    return dict(n=n,T=T,categories=len(cells),native_offset_keys=len(actual),
                exact_singleton_tickets=singleton,physical_I_J=denominator,branches=dict(branch))


def large_grade(n,p,C,rows,tape):
    """Independent quantile of W for T=1; the compiler and its AP sums are not used."""
    s=(p-1)//2
    total=s*(s-1)
    lo,hi=1-s,s-2
    while lo<hi:
        w=(lo+hi)//2
        a=s+w if w<0 else s-2-w
        count=(a*(a+1)//2) if w<0 else total-a*(a+1)//2
        if tape.at_least(F(count,total)):
            lo=w+1
        else:
            hi=w
    return actual_label(n,C,p,rows,lo)


def run():
    rng=Random(2026121271)
    C=2**61-1
    fixtures=[]
    for index,(n,p) in enumerate(((35,5),(49,7),(143,11),(289,17),(385,5),(125,5))):
        fixtures.append(discrete_fixture(n,p,C,index,rng))
    p=664613997892457936451903530140184963
    n=p*996920996838686904677855295210326351
    C=2**521-1
    rows=[]
    for j in range(1,13):
        a=n*((j*C)//(13*n))
        b=(2,3,4)[(j-1)%3]
        rows.append((a,1,0,[F(i,b) for i in range(b)]))
    large=[]
    for seed in (98991,232354):
        bits=2*n.bit_length()+20
        decoded,stats=sample(n,C,rows,Ticket(Random(seed),bits))
        correct=large_grade(n,p,C,rows,Ticket(Random(seed),bits))
        assert decoded==correct and stats['branch']=='public'
        large.append(dict(labels=decoded,**stats))
    return dict(small=fixtures,large=dict(n_bits=n.bit_length(),pad_bits=C.bit_length(),
            written_row_boundaries=sum(len(row[3]) for row in rows),
            bins_product=prod(len(row[3]) for row in rows),
            compiled_open_intervals=(large[0]['categories']-1)//2,trials=large))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
