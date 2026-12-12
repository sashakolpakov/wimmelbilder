"""One projected address bin and a bank of unit-row labels with retained tickets."""
from fractions import Fraction as F
from math import gcd, isqrt
from bisect import bisect_right
from address_base import Ticket,bank_at,least,native_count

def ceildiv(x,y):
    return -((-x)//y)

def bounds(c,a,h,H):
    k=-2*h*h*a
    den=h*c
    return ceildiv(k-H*c,den),(k+H*c)//den

def repair(n,c,a,r,cuts,rows,rank,ticket,limit=None):
    if limit is not None and isqrt(n)>limit:
        raise RuntimeError('harness native repair cap')
    p=least(n)
    s=(p-1)//2
    q=n//p
    priv=pow(p,-1,c)
    table=sorted(((a*((r-2*w)*priv)%c,(r-2*w)*priv%c,w)
                  for w in range(1-s,s-1)))
    total=0
    for y,v,w in table:
        total+=native_count(w,s)
        if not ticket.cell(F(total,s*(s-1))):
            theta=(rank.floor(q)+F((p*v+2*w)%(p*c),p*c))/q
            return bisect_right(cuts,F(y,c)),bank_at(theta,r,c,rows)
    raise AssertionError('inverse CDF exhausted')

def sample(n,c,a,r,cuts,rows,seeds,max_pairs=None,repair_limit=None):
    assert gcd(n,a)==1 and 0<=r<c
    K=len(cuts)+sum(k for _,k in rows)
    rank,ticket=[Ticket(seed,(32*n*(K+1)).bit_length()) for seed in seeds]
    bankcuts={(F(i,k)-F(b*r,c))%1+d for b,k in rows for i in range(k) for d in (-1,0,1)}
    if not rank.clear(bankcuts,F(1,isqrt(n))):
        return repair(n,c,a,r,cuts,rows,rank,ticket,repair_limit),'bank',0
    bank=bank_at(F(rank.k,rank.d),r,c,rows)
    if a%c==0:
        return (bisect_right(cuts,F(0)),bank),'constant',0
    H,old,work=1,0,0
    while True:
        if any(n%x==0 for x in range(max(2,old+1),min(isqrt(n),H)+1)):
            return repair(n,c,a,r,cuts,rows,rank,ticket,repair_limit),'trial',work
        guard=1
        for h in range(1,H+1):
            left,right=bounds(c,a,h,H)
            if h<=old:
                l0,u0=bounds(c,a,h,old)
                pieces=((left,l0-1),(u0+1,right))
            else:
                pieces=((left,right),)
            for l,u in pieces:
                if l>u:
                    continue
                v=(2*h*a+c*l)%n
                step=c%n
                for _ in range(u-l+1):
                    guard=(guard*v)%n
                    v=(v+step)%n
                work+=u-l+1
            if max_pairs is not None and work>max_pairs:
                raise RuntimeError('harness pair cap')
        if gcd(guard,n)>1:
            return repair(n,c,a,r,cuts,rows,rank,ticket,repair_limit),'alias',work
        if ticket.clear(cuts,F(256*(1+n.bit_length()),H)):
            return (sum(ticket.cell(x) for x in cuts),bank),'clear',work
        old,H=H,2*H
