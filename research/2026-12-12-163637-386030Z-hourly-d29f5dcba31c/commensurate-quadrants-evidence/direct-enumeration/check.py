"""Direct physical-rank enumeration; no triangular-law sampling."""
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
from math import lcm
import json

NATIVES=(25,35,49,55,77,125,143,175,221,245,323,343,385)


def least_prime(n):
    return next(d for d in range(2,n+1) if n%d==0)


def record(f):
    return dict(numerator=str(f.numerator),denominator=str(f.denominator))


def physical(n,pad,p):
    M=n*pad
    q=n//p
    left=q*pad
    l1=M-left
    l3=M-3*left
    length=lcm(l1,l3)
    for R in range(length):
        yield left+l1*R//length,3*left+l3*R//length


def main():
    rows=[]
    totals=Counter()
    for n in NATIVES:
        p=least_prime(n)
        q=n//p
        s=(p-1)//2
        zhist=Counter()
        atoms=0
        zeroA=0
        broad=0
        for x,y in physical(n,1,p):
            atoms+=1
            A=(3*x-y)%n
            Z=(A+1)%n
            zhist[Z]+=1
            zeroA+=A==0
            broad+=2<=Z<=(n-1)//2
        assert zhist[0]==0
        assert all(zhist[z]==zhist[(-z)%n] for z in range(n))
        observed=Fraction(broad,atoms)
        expected=Fraction(1,2)-Fraction(2*p,n*(p-1))
        assert observed==expected
        assert Fraction(zeroA,atoms)==Fraction(2*p,n*(p-1))
        totals['unpadded_rank_atoms']+=atoms
        C=n
        M=n*C
        padded_atoms=0
        admitted=0
        below=0
        fibers=defaultdict(lambda:[0,0])
        for x,y in physical(n,C,p):
            padded_atoms+=1
            D=y-x
            W=x+s*D-M
            T=(-D)%(q*C)
            v=T%C
            A=(3*x-y)%M
            B=n*(x-y)%M
            assert A==(p*T+2*W)%M
            assert B==n*T%M==n*v
            totals['pointwise_physical_identities']+=1
            if 1<=v<=(C-3)//2:
                admitted+=1
                bit=2*A<M
                below+=bit
                fibers[(v,W)][0]+=1
                fibers[(v,W)][1]+=bit
        for size,hits in fibers.values():
            assert 2*q*hits==(q+1)*size
        assert Fraction(admitted,padded_atoms)==Fraction(C-3,2*C)
        assert Fraction(below,admitted)==Fraction(q+1,2*q)
        totals['commensurate_rank_atoms']+=padded_atoms
        totals['conditional_v_W_fibers']+=len(fibers)
        row=dict(n=n,p=p,q=q,unpadded_atoms=atoms,unpadded_broad_hits=broad,
                 unpadded_broad_probability=record(observed),A_zero_hits=zeroA,
                 A_zero_probability=record(Fraction(zeroA,atoms)),
                 histogram_sha256=sha256(json.dumps(sorted(zhist.items())).encode()).hexdigest(),
                 padded_native=M,padded_atoms=padded_atoms,admission_hits=admitted,
                 admission_probability=record(Fraction(admitted,padded_atoms)),
                 conditional_half_hits=below,conditional_half_probability=record(Fraction(below,admitted)),
                 conditional_v_W_fibers=len(fibers))
        rows.append(row)
    print(json.dumps(dict(fixtures=rows,totals=dict(totals),
                         scope='Known grading factors; direct physical floor atoms; no scalar solver.'),
                     sort_keys=True,indent=2))


if __name__=='__main__':main()
