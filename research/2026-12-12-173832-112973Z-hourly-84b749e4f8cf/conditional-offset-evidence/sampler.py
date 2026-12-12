"""Exact labels on promised balanced semiprimes, with certificate-capped finite LLL backend."""
from fractions import Fraction as F
from math import gcd
from random import SystemRandom
from flint import acb,arb,ctx,fmpq,fmpz
from roots import RootSearch
from conditional import expectation,exact_cut,progressions,resonance_cut


class Ticket:
    def __init__(self,rng=None,bits=256):
        self.rng=SystemRandom() if rng is None else rng
        self.bits=bits
        self.k=self.rng.getrandbits(bits)
    def refine(self):
        self.k=2*self.k+self.rng.getrandbits(1)
        self.bits+=1
    def bounds(self):
        return F(self.k,1<<self.bits), F(self.k+1,1<<self.bits)


def as_arb(x):
    return arb(fmpq(x.numerator,x.denominator)) if isinstance(x,F) else arb(x)


def label(cuts,tape,guard):
    lo,hi=tape.bounds()
    for i,x in enumerate(cuts):
        if as_arb(hi)<as_arb(x)-as_arb(guard):
            return i
        if not as_arb(lo)>as_arb(x)+as_arb(guard):
            return None
    return len(cuts)


def tree(depth,rule):
    leaves=[]
    def node(path,pol):
        if len(path)==depth:
            leaves.append((path,pol)); return
        k,sine=rule(path)
        unit=acb(0,-1) if sine else acb(1)
        for bit in (0,1):
            u=unit*(1 if bit else -1)/4
            child={}
            for j,z in pol.items():
                for l,c in ((j,z/2),(j+k,u*z),(j-k,u.conjugate()*z)):
                    child[l]=child.get(l,acb(0))+c
            node(path+(bit,),child)
    node((),{0:acb(1)})
    return leaves


def soft_cuts(P,T,a,leaves):
    E={k:expectation(P,T,a,k) for _,pol in leaves for k in pol}
    cdf=[]; total=arb(0)
    for _,pol in leaves[:-1]:
        total+=sum((v*E[k] for k,v in pol.items()),acb(0)).real
        cdf.append(total)
    return cdf


def graded(P,T,a,leaf,tape):
    while True:
        ctx.prec=max(ctx.prec,4*P.bit_length()+tape.bits+100)
        i=label(soft_cuts(P,T,a,leaf),tape,0)
        if i is not None:
            return leaf[i][0]
        tape.refine()


def native_factor(n):
    return min(int(f) for f,_ in fmpz(n).factor())


def prepare(n,T,R,tape,search,fallback):
    if T<1 or gcd(n,T)!=1:
        raise ValueError("T must be positive and coprime to n")
    while tape.bits < n.bit_length()+8:
        tape.refine()
    a=R*pow(n,-1,T)%T
    if 16*T<=search.P0:
        return a,None,True
    p=fallback(n)
    try:
        progressions(p,T,a)
    except ValueError:
        return a,p,False
    return a,p,True


def soft(n,T,R,depth,rule,tape,search,fallback=native_factor):
    a,p,available=prepare(n,T,R,tape,search,fallback)
    if not available:
        return None,dict(branch='empty',height=0,**search.stats())
    # Every path polynomial has exact dyadic coefficients of denominator at most 4^depth.
    ctx.prec=6*n.bit_length()+tape.bits+4*depth+100
    leaves=tree(depth,rule)
    if p is not None:
        return graded(p,T,a,leaves,tape),dict(branch='direct',height=0,**search.stats())
    ks=sorted({k for _,pol in leaves for k in pol if k})
    reference=soft_cuts(n,T,a,leaves)
    H=1
    while True:
        p=None; why=None
        if 8*H*T>=search.P0:
            p=fallback(n); why='terminal'
        else:
            for k in ks:
                f,_=search.screen(k*T,H*T)
                if f:
                    p=min(f,n//f); why='proper'; break
        if p:
            return graded(p,T,a,leaves,tape),dict(branch=why,height=H,**search.stats())
        guard=F(2048*(1<<depth),H)
        i=label(reference,tape,guard)
        if i is not None:
            return leaves[i][0],dict(branch='public',height=H,**search.stats())
        H*=2


def hard(n,T,R,k,cuts,tape,search,fallback=native_factor):
    a,direct,available=prepare(n,T,R,tape,search,fallback)
    if not available:
        return None,dict(branch='empty',height=0,**search.stats())
    ctx.prec=max(512,8*n.bit_length()+tape.bits)
    H=1
    while True:
        p=None; shared=None
        if direct is not None:
            p=direct; why='direct'
        elif 8*H*T>=search.P0:
            p=fallback(n); why='terminal'
        else:
            for h in range(1,H+1):
                f,r=search.screen(h*k*T,H*T//h)
                if f:
                    p=min(f,n//f); why='proper'; break
                if r is not None:
                    shared=(h,r); break
        if p is None and shared:
            h,r=shared
            B=(h*k*T-r)//n
            m=h//gcd(h,B)
            slope=F(r,h*T)
            bounds=[resonance_cut(m,slope,-slope*a,c) for c in cuts]
            i=label(bounds,tape,F(8192*H*T,search.P0))
            if i is not None:
                return i,dict(branch='shared-public',height=H,residual=r,subgroup=m,**search.stats())
            p=fallback(n); why='shared-repair'
        if p is not None:
            bounds=[exact_cut(p,T,a,k,c) for c in cuts]
            while True:
                ctx.prec=max(ctx.prec,tape.bits+100)
                i=label(bounds,tape,0)
                if i is not None:
                    return i,dict(branch=why,height=H,**search.stats())
                tape.refine()
        i=label(cuts,tape,F(65536*(1+n.bit_length()),H))
        if i is not None:
            return i,dict(branch='nonresonant-public',height=H,**search.stats())
        H*=2
