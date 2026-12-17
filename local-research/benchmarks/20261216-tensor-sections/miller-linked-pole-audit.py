"""Divisor witnesses for the frozen four-model, six-offset Miller schedule."""

from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from runpy import run_path
import json


HERE=Path(__file__).resolve().parent
I=range(1,7)
M=2048
H=659
SMOOTH=lcm(*range(1,65))


def primes(n):
    return [j for j in range(2,n+1) if all(j%k for k in range(2,isqrt(j)+1))]


def jordan2_sieve(n):
    j2=[k*k for k in range(n+1)]
    for p in primes(n):
        for k in range(p,n+1,p):
            j2[k]=j2[k]//(p*p)*(p*p-1)
    return j2


def chart_support():
    # Overestimate the excluded orders by requiring [2b]P=O for any of
    # the four base/quotient checks [b]phi(P)=O. This also covers infinity.
    b=set(range(1,82))
    for i in I:
        j=69+2*i
        b.update([i,j,M*i])
        b.update(abs(j-sign*(2**h)*i)
                 for h in range(12) for sign in (-1,1))
    assert 0 not in b
    orders={t for k in b for t in range(1,2*k+1) if (2*k)%t==0}
    J=jordan2_sieve(max(orders))
    return len(b),len(orders),max(orders),sum(J[t] for t in orders)


def add(P,Q,ab,r):
    if P is None:
        return Q
    if Q is None:
        return P
    x,y=P
    u,v=Q
    a,b=ab
    if x==u and (y+v)%r==0:
        return None
    slope=((3*x*x+2*a*x+b)*pow(2*y,-1,r) if x==u
           else (v-y)*pow(u-x,-1,r))%r
    xx=(slope*slope-a-x-u)%r
    return xx,(slope*(x-xx)-y)%r


def mul(k,P,ab,r):
    R=None
    while k:
        if k&1:
            R=add(R,P,ab,r)
        P=add(P,P,ab,r)
        k//=2
    return R


def fixture(r,miller):
    # The trace-zero curve y²=x³−x has full rational 2-torsion at r=3 mod 4.
    base=(0,r-1)
    cofactor=(r+1)//(4*H)
    for x in range(2,r):
        y=pow((x**3-x)%r,(r+1)//4,r)
        if (y*y-x**3+x)%r:
            continue
        P=mul(cofactor,(x,y),base,r)
        if (P is not None and mul(2*H,P,base,r) is None
                and mul(2,P,base,r) is not None and mul(H,P,base,r) is not None):
            break
    else:
        raise ArithmeticError("order-1318 witness missing")
    K=mul(H,P,base,r)
    assert K[1]==0
    target_root=K[0]
    roots=(0,1,r-1)
    checked=[]
    for s in (None,*roots):
        Pbar,ab=(P,base) if s is None else miller["quotient"](P,roots,s,r,[])
        assert mul(H,Pbar,ab,r) is None if s==target_root else mul(H,Pbar,ab,r) is not None
        for i in I:
            j=69+2*i
            A=mul(i,Pbar,ab,r)
            B=mul(j,Pbar,ab,r)
            assert A and B
            if s==target_root and i==1:
                curr=A
                for h in range(1,12):
                    doubled,slope=miller["double"](curr,ab,r,[])
                    tangent=(B[1]-curr[1]-slope*(B[0]-curr[0]))%r
                    vertical=(B[0]-doubled[0])%r
                    assert tangent and (vertical!=0)==(h<11)
                    curr=doubled
                assert B==curr and B[1]
                # Derivative against invariant dP; the model uses a normalized
                # separable 2-isogeny, so its invariant differential pulls back to dP.
                derivative=2*B[1]*(j-M*i)%r
                assert derivative
            else:
                checked.append(miller["miller"](A,B,ab,r,[]))
    assert len(checked)==23 and all(v%r for v in checked)
    return dict(prime=r,P=P,order=2*H,kernel_point=K,pole_slot=[target_root,1],
                other_23_nonzero_values=checked,nonzero_vertical_derivative=derivative)


def convert(f):
    with localcontext() as ctx:
        ctx.prec=18
        ctx.rounding=ROUND_CEILING
        return str(Decimal(f.numerator)/Decimal(f.denominator))


def grade(L):
    panel=json.loads((HERE/"cf-qr-multiplier-panel-inputs.json").read_text())
    keys=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    out=[]
    for row in panel:
        if row["cohort"]!="solved":
            continue
        n=int(row["n"])
        local=[]
        for rs in keys[str(n)]:
            r=int(rs)
            rr=isqrt(r)+1
            Nlow=r+1-2*rr
            eps=min(Fraction(1),Fraction(L*rr, Nlow-L)) if Nlow>L else Fraction(1)
            tau=(r-1)//gcd(r-1,(n-1)*SMOOTH)
            local.append(Fraction(1,tau)+(1-Fraction(1,tau))*eps)
        union=min(Fraction(1),2**23*sum(local))
        out.append(dict(label=row["label"],digits=len(str(n)),section_union_upper=convert(union)))
    return out


def main():
    support=chart_support()
    assert support==(177,467,24738,5277617664)
    checks={}
    for h in (H,2*H):
        checks[h]=[(i,j,sign) for i in I for j in range(12) for sign in (-1,1)
                   if (69+2*i-sign*2**j*i)%h==0]
    assert checks=={H:[(1,11,1)],2*H:[]}
    blocks=[]
    for i in I:
        t=(2046*i-69)//3
        rules={m:[(j,h,s) for j in I for h in range(12) for s in (-1,1)
                  if (69+2*j-s*2**h*j)%m==0] for m in [t,2*t]}
        assert rules[t]==[(i,11,1)] and rules[2*t]==[]
        # Order-t gives the sum of all four unit vectors at this offset.
        # The three order-2t directions test each nonidentity quotient separately.
        local=[[-1,-1,-1,-1]]+[[0]+[-int(j==k) for j in range(3)] for k in range(3)]
        row0=[local[0][j]-sum(row[j] for row in local[1:]) for j in range(4)]
        assert row0==[-1,0,0,0]
        blocks.append(dict(offset=i,order=t,check=rules,valuations=local))
    miller=run_path(str(HERE/"miller-linked-isogeny.py"))
    examples=[]
    for t in range(5,200):
        r=4*H*t-1
        if any(r%v==0 for v in range(2,isqrt(r)+1)):
            continue
        examples.append(fixture(r,miller))
        if len(examples)==3:
            break
    assert len(examples)==3
    print(json.dumps(dict(aliases=checks,unimodular_blocks=blocks,support=dict(address_magnitudes=support[0],orders=support[1],
                         largest_order=support[2],J2_total=support[3]),
                         fixtures=examples,solved_conditional_grade=grade(support[-1])),indent=2))


if __name__=="__main__":
    main()
