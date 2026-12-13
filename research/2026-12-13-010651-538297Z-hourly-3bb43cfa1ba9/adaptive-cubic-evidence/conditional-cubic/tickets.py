from itertools import combinations
from random import Random
from math import gcd
import json
from flint import arb,fmpq,ctx
from check import crt,known_roots,low,phase
from small_roots import window


class Ticket:
    def __init__(self,seed):
        self.rng=Random(seed)
        self.top=0
        self.bits=0

    def extend(self):
        self.top=(self.top<<24)+self.rng.getrandbits(24)
        self.bits+=24

    def endpoints(self):
        return arb(fmpq(self.top,1<<self.bits)),arb(fmpq(self.top+1,1<<self.bits))


def acceptance(n,a,b,rs,lo,hi,partial=False):
    """In the operational fixtures all records have four native roots."""
    W=hi-lo
    value=arb(4)
    for x,y in combinations(rs,2):
        h=(x-y)%n
        assert h
        coefficient=2*(phase(n,a,b,x)-phase(n,a,b,y))
        phase_over_pi=fmpq(coefficient,n*n)+fmpq((lo+hi-1)*h,n)
        term=(arb(fmpq(W*h,n)).sin_pi()*arb(phase_over_pi).cos_pi()/
              (W*arb(fmpq(h,n)).sin_pi()))
        value+=2*term
    return value/16


def compare(n,a,b,rs,lo,hi,ticket):
    while True:
        ticket.extend()
        with ctx.workprec(ticket.bits+4*n.bit_length()+32):
            lower,upper=ticket.endpoints()
            true=acceptance(n,a,b,rs,lo,hi)
            if upper<=true:return True
            if lower>=true:return False


def decide(n,r,K,j,tape,counts):
    lo,hi=j*n//K,(j+1)*n//K
    a=1
    b=low(n,a,r)
    assert gcd(r,n)==1 and (n%2)
    ticket=Ticket(tape)
    # Finite backend uses direct screening of eligible congruence roots.
    D=min(n//2,max(8,2*K))
    while True:
        roots,fs=window(n,r,1,D,counts,direct=True)
        if fs:
            p=fs[0];q=n//p
            assert p*q==n
            counts["factor_decisions"]+=1
            return compare(n,a,b,known_roots(p,q,r),lo,hi,ticket)
        assert all(h%n in {0,2*r%n,(-2*r)%n} for h in roots)
        if D==n//2:
            raise AssertionError("a semiprime unit root has nonpublic differences")
        ticket.extend()
        with ctx.workprec(ticket.bits+4*n.bit_length()+32):
            lower,upper=ticket.endpoints()
            base=acceptance(n,a,b,[r,(-r)%n],lo,hi,partial=True)
            # At most five unordered unknown pairs; divide the interval mass by 4w.
            error=arb(fmpq(5*n,16*D*(hi-lo)))
            if upper<=base-error:
                counts["cleared_decisions"]+=1
                return True
            if lower>=base+error:
                counts["cleared_decisions"]+=1
                return False
        D=min(n//2,2*D)


def run():
    p,q=1009,1013
    n=p*q
    rng=Random(917233)
    v=crt(p,q,1,-1)
    output=[]
    for r in (1,9*pow(2*v,-1,n)%n):
        for K in (2,17):
            counts=dict(scanned=0,certified_tiles=0,max_dimension=0,factor_decisions=0,cleared_decisions=0)
            labels=[]
            while len(labels)<16:
                proposal=rng.randrange(n)
                j=((proposal+1)*K-1)//n
                seed=rng.getrandbits(128)
                accepted=decide(n,r,K,j,seed,counts)
                oracle=compare(n,1,low(n,1,r),known_roots(p,q,r),j*n//K,(j+1)*n//K,Ticket(seed))
                assert accepted==oracle
                if accepted:
                    labels.append(j)
            output.append(dict(n=n,r=r,K=K,labels=labels,counters=counts))
    print(json.dumps(output,indent=2,sort_keys=True))


if __name__=='__main__':
    run()
