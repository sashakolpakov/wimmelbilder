"""Adaptive phase bits on a single zero-address sample. Requires python-flint."""
from math import gcd, isqrt
from random import Random
from flint import acb, arb, ctx, fmpq


def circle(k,c):
    sn,cs=arb.sin_cos_pi_fmpq(fmpq(2*(k%c),c))
    return acb(cs,sn)


def expectation(P,c,a):
    b=(-2*a*pow(P,-1,c))%c
    if not b:
        return acb(1)
    s=(P-1)//2
    first=(1-circle((s-1)*b,c))/((s-1)*(1-circle(b,c)))
    second=(1-circle(s*b,c))/(s*(1-circle(b,c)))
    return first*second.conjugate()


def tree(c,depth,rule):
    leaves=[]
    def node(path,poly):
        if len(path)==depth:
            leaves.append((path,poly))
            return
        a,is_sine=rule(path)
        for bit in (0,1):
            coeff=acb(0,-1) if is_sine else acb(1)
            coeff *= 1 if bit else -1
            coeff/=4
            child={}
            for k,val in poly.items():
                for j,z in ((k,val/2),((k+a)%c,val*coeff),((k-a)%c,val*coeff.conjugate())):
                    child[j]=child.get(j,acb(0))+z
            node(path+(bit,),child)
    node((),{0:acb(1)})
    return leaves


def distribution(P,c,leaves):
    modes={a for _,poly in leaves for a in poly}
    expectations={a:expectation(P,c,a) for a in modes}
    return [sum((z*expectations[a] for a,z in poly.items()),acb(0)).real for _,poly in leaves]


class Ticket:
    def __init__(self,seed,num_bits):
        self.rng=Random(seed)
        self.bits=num_bits
        self.k=self.rng.getrandbits(num_bits)

    def bounds(self):
        return arb(fmpq(self.k,1<<self.bits)),arb(fmpq(self.k+1,1<<self.bits))

    def refine(self):
        self.k=2*self.k+self.rng.getrandbits(1)
        self.bits+=1


def locate(probs,ticket,guard=0):
    lo,hi=ticket.bounds()
    total=arb(0)
    for i,mass in enumerate(probs[:-1]):
        total+=mass
        if hi<total-guard:
            return i
        if not lo>total+guard:
            return None
    return len(probs)-1


def native_path(p,c,leaves,ticket):
    while True:
        ctx.prec=max(ctx.prec,2*c.bit_length()+ticket.bits+40)
        idx=locate(distribution(p,c,leaves),ticket)
        if idx is not None:
            return leaves[idx][0]
        ticket.refine()


def sample(n,c,depth,rule,seed):
    # Compare rigorous balls for the same ticket to the public and native CDFs.
    ctx.prec=4*c.bit_length()+8*depth+100
    leaves=tree(c,depth,rule)
    modes={a for _,poly in leaves for a in poly}
    refs=distribution(n,c,leaves)
    ticket=Ticket(seed,2*n.bit_length()+depth+20)
    H=1
    old=0
    tallies=dict(heights=0,gcds=0,shared=0,divisions=0)
    while True:
        tallies['heights']+=1
        for u in range(max(2,2*old+1),min(2*H,isqrt(n))+1):
            tallies['divisions']+=1
            if n%u==0:
                return ('label',native_path(u,c,leaves,ticket)),{**tallies,'exit':'trial','height':H}
        for a in sorted(modes):
            # Re-evaluating shorter windows does not change the first obstruction.
            lo=-((-2*a + H*c)//c)
            hi=(2*a+H*c)//c
            for z in range(lo,hi+1):
                g=gcd(n,c*z-2*a)
                tallies['gcds']+=1
                if g==n:
                    tallies['shared']+=1
                elif g!=1:
                    return ('factor',g),{**tallies,'exit':'gcd','height':H}
        idx=locate(refs,ticket,arb(fmpq(64*(1<<depth),H)))
        if idx is not None:
            return ('label',leaves[idx][0]),{**tallies,'exit':'clear','height':H}
        old,H=H,2*H
