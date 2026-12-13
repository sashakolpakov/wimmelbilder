from collections import Counter
from random import Random
import json
from flint import arb,ctx,fmpq
from shell import search,mixed,eigenspectrum,public_spectrum


class Ticket:
    def __init__(self,seed):
        self.rng=Random(seed)
        self.top=self.bits=0

    def extend(self):
        self.top=(self.top<<24)+self.rng.getrandbits(24)
        self.bits+=24

    def bounds(self):
        return arb(fmpq(self.top,1<<self.bits)),arb(fmpq(self.top+1,1<<self.bits))


def real_avg(n,h,offset,left,right):
    h%=n
    W=right-left
    if not h:return arb(fmpq(2*offset,n)).cos_pi()
    phase=fmpq(2*offset+(left+right-1)*h,n)
    return arb(phase).cos_pi()*arb(fmpq(W*h,n)).sin_pi()/(W*arb(fmpq(h,n)).sin_pi())


def acceptance(n,K,i,sign,spectrum):
    l,r=i*n//K,(i+1)*n//K
    k=i*i+13*i+17
    phi=3*i+2
    val=1+sign*real_avg(n,k,phi,l,r)
    # True density 1 + (1/4) sum signed cos; initial envelope eight, soft bit divides by two.
    for h,c in spectrum:
        val+=c*real_avg(n,h,0,l,r)/4
        val+=c*sign*(real_avg(n,h+k,phi,l,r)+real_avg(n,h-k,-phi,l,r))/8
    return val/16


def compare(n,K,i,sign,seed,stats,known=None):
    ticket=Ticket(seed)
    k=i*i+13*i+17
    W=(i+1)*n//K-i*n//K
    D=2*K
    spectrum=eigenspectrum(n,known) if known is not None else None
    while True:
        if spectrum is None:
            for shift in (0,k,-k):
                fs=search(n,1,shift,D,stats,direct=True)
                if fs:
                    p=fs[0]
                    spectrum=eigenspectrum(n,mixed(p,n//p))
                    break
        ticket.extend()
        with ctx.workprec(ticket.bits+4*n.bit_length()+48):
            low,high=ticket.bounds()
            mass=acceptance(n,K,i,sign,spectrum if spectrum is not None else public_spectrum(n))
            err=arb(0) if spectrum is not None else arb(fmpq(7*n,16*W*D))
            if high<mass-err or low>mass+err:
                stats['factor_decisions' if spectrum is not None else 'clear_decisions']+=1
                return bool(high<mass-err)
        if spectrum is None:D=min(2*D,n//2)


def run():
    p,q=1009,1013
    n=p*q
    rng=Random(830914)
    out=[]
    for K in (5,23):
        stats=Counter()
        labels=[]
        while len(labels)<24:
            y=rng.randrange(n)
            i=((y+1)*K-1)//n
            sign=1 if rng.randrange(2) else -1
            seed=rng.getrandbits(128)
            target=compare(n,K,i,sign,seed,stats)
            assert target==compare(n,K,i,sign,seed,Counter(),known=mixed(p,q))
            if target: labels.append([i,sign])
        out.append(dict(n=n,K=K,labels=labels,counters=dict(stats)))
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':run()
