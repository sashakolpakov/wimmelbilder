"""Exact conditional one-crossing fixtures, using known primes for grading."""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import ceil, floor, gcd, isqrt, prod
import json
from flint import fmpz
from lattice import block_roots


A=9867
base_primes=(3,5,7,11,13,17,19,23,29,31,37)
def iroot(x,k):
    return int(fmpz(x).root(k))


def certified_near(x):
    # A Proth witness gives exact primality with no large-input ECPP fallback.
    h=x.bit_length()//2+3
    scale=1<<h
    c=((x-1+scale-1)//scale)|1
    for i in range(12000):
        u=c+2*i
        v=u*scale+1
        assert u<scale
        if not fmpz(v).is_probable_prime():
            continue
        for w in (3,5,7,11,13,17,19,23,29,31,37):
            if pow(w,(v-1)//2,v)==v-1:
                return v
    raise ArithmeticError('certified prime proposal cap')


def ordinary_near(x,down=False):
    step=-2 if down else 2
    v=x|1
    if down and v>x:
        v-=2
    for _ in range(20000):
        if fmpz(v).is_prime():
            return v
        v+=step
    raise ArithmeticError('small prime proposal cap')


def front(n,low):
    ps=list(base_primes)
    D=prod(ps)
    cap=iroot(n*n,3) if low else iroot(n**18,125)
    target=A*(1+isqrt(n)) if low else iroot(n**143,1000)+1
    for _ in range(20):
        if D>=target:
            break
        R=min(D//(2*A*A),cap//D)
        if R<50:
            raise AssertionError('insufficient fixture cap')
        r=ordinary_near(R,True)
        assert 2*r>=R and r not in ps and gcd(n,r)==1 and r*A*A<=D
        D*=r
        ps.append(r)
    assert D>=target and D<=cap
    dset=[1]
    for r in ps:
        dset+= [d*r for d in dset]
    return D,sorted(dset),ps


def native_divs(factors):
    out=[1]
    for p,e in factors:
        out=[d*p**i for i in range(e+1) for d in out]
    return sorted(out)


def active(n,D,ds,natives,ell):
    best=None
    for d in natives:
        y=isqrt((n*D)//(ell*d*d))
        j=bisect_left(ds,y)
        for s in ds[max(0,j-1):min(len(ds),j+2)]:
            e=s*d
            value=n*D//e+ell*e
            item=(value,e,d,s)
            if best is None or item<best:
                best=item
    return best


def packet(n,D,ds,natives,j):
    c=Q(8,25)*Q(5,6)**j
    S=Q(n,D)
    l0=ceil(S*c*Q(201,200))
    # A tiny, prechosen separation for exact secants; no noise-oracle simulation.
    gap=max(1,ceil(S*c/(n.bit_length()**4)))
    e1=certified_near(l0)
    e2=certified_near(e1+gap)
    assert c*S<=e1<e2<=S*c*Q(101,100)
    assert gcd(e1*e2,n*D)==1
    A1,A2=(active(n,D,ds,natives,e) for e in (e1,e2))
    assert A1[1:]==A2[1:], (j,A1,A2)
    F1,e,d,s=A1
    F2=A2[0]
    assert (F2-F1)==e*(e2-e1) and 1<d<n
    assert n*D//e<n and e2*e<n
    return dict(j=j,x1=e1/S,x2=e2/S,height1=F1,height2=F2,e=e,s=s,d=d)


def crossing(a,b):
    m1=Q(a['height2']-a['height1'],a['x2']-a['x1'])
    m2=Q(b['height2']-b['height1'],b['x2']-b['x1'])
    return (b['height1']-b['x1']*m2-a['height1']+a['x1']*m1)/(m1-m2)


def start_square(x):
    a=isqrt(x.numerator//x.denominator)
    return a+int(a*a<x)


def case(factors,low):
    n=prod(p**e for p,e in factors)
    D,ds,front_primes=front(n,low)
    native=native_divs(factors)
    packet_rows=[packet(n,D,ds,native,j) for j in (range(63) if low else (0,3))]
    target_power=Q(1,4) if low else Q(249,1000)
    eps=Q(1,1<<ceil(n.bit_length()*target_power))
    hits=Counter()
    example=None
    for a,b in combinations(packet_rows,2):
        z=crossing(a,b)
        assert z==Q(D*D,a['e']*b['e'])
        hits['secant_crossings']+=1
        if low and a['d']!=b['d']:
            continue
        d=a['d'] if low else a['d']*b['d']
        mod=n if low else n*n
        assert mod%d==0 and 1<d<n and 1<gcd(n,d)<n
        if low and d>isqrt(n):
            d=n//d
            reflected=True
        else:
            reflected=False
        for perturb in (-1,1):
            obs=z*(1+perturb*eps)
            zl,zh=obs/(1+eps),obs/(1-eps)
            k=Q(D*D,a['s']*b['s'])
            if low:
                if reflected:
                    lo=start_square(n*n*zl/k)
                    hi=isqrt((n*n*zh/k).numerator//(n*n*zh/k).denominator)
                else:
                    lo=start_square(k/zh)
                    hi=isqrt((k/zl).numerator//(k/zl).denominator)
            else:
                lo,hi=ceil(k/zh),floor(k/zl)
            assert lo<=d<=hi
            hits['perturbed_brackets']+=1
            if hi-lo<64 and example is None:
                found=next((x for x in range(max(2,lo),min(n-1,hi)+1) if mod%x==0),None)
                assert found and 1<gcd(found,n)<n
                example=dict(bands=[a['j'],b['j']],factor=gcd(found,n),root=found)
        hits['informative_pairs']+=1
        hits['square_mod_only']+=int(mod==n*n and n%d!=0)
    assert hits['informative_pairs'] and (low or example)
    return dict(n=n,D=D,multiplier_prime_count=len(front_primes),front_divisors=len(ds),Omega=sum(e for _,e in factors),
        native_divisors=len(native),native_factors=factors,bands=len(packet_rows),
        min_grid_separation=str(min(r['x2']-r['x1'] for r in packet_rows)),
        correct_third_digit_front=D**1000>=n**143 if not low else None,
        universal_stop_met=D**7>=A**7*n if not low else D*D>=A*A*n,
        realized_small_prime_mesh=D>=A*factors[0][0],
        checked=dict(hits),example=example)


def lattice_demo():
    p=certified_near((1<<140)+12867)
    q=certified_near((1<<142)+76543)
    n=p*q**6
    g=p*p
    j=g.bit_length()-1
    m=n*n
    width=1<<max(0,j*j//m.bit_length()-3)
    assert width>=256
    rows=[]
    # A conservative written interval. Every entry would also be accepted on verification.
    for off in (0,37,255):
        lo=g-off
        hi=lo+255
        assert 1<lo<=g<=hi<n and m%g==0 and n%g!=0
        roots=block_roots(m,lo,hi,j)
        direct=[x for x in range(lo,hi+1) if m%x==0]
        assert roots==direct and g in roots
        assert all(1<gcd(n,x)<n for x in roots)
        rows.append(dict(offset=off,found=len(roots),recovered=gcd(n,g)))
    return dict(native=n,target=g,band=j,guaranteed_block=width,actual_block=256,cases=rows)


def run():
    lo=[(certified_near((1<<(79+i))+3001*(i+1)),1) for i in range(5)]
    p=certified_near((1<<81)+3449)
    qs=[certified_near((1<<(143+i))+13411*(i+1)) for i in range(6)]
    cases=[case(lo,True),case([(p,1)]+[(q,1) for q in qs],False),
           case([(p,2),(qs[0],5)],False)]
    return dict(cases=cases,lattice_square=lattice_demo())
if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
