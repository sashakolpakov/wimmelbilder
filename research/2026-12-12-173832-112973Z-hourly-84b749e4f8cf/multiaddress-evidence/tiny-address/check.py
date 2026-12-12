from fractions import Fraction as F
from collections import defaultdict
import json

FIXTURES = [(25,29),(35,37),(49,53),(77,79),(125,127)]

def floor(x):
    return x.numerator // x.denominator

def prime_factor(n):
    return next(d for d in range(2,n+1) if n%d==0)

def state(U,n,p,C):
    m=n*C; Q=(n//p)*C; s=(p-1)//2
    x=Q+floor((m-Q)*U); y=3*Q+floor((m-3*Q)*U)
    W=x+s*(y-x)-m; A=(3*x-y)%m
    return x,y,W,A,A%C,(x-y)%C

out=[]
for n,C in FIXTURES:
    p=prime_factor(n); q=n//p; s=(p-1)//2; m=n*C; Q=q*C
    inv=pow(p,-1,C); b=2*pow(n,-1,C)%C
    small=F(1,m); large=F(b,2*C)
    cuts={F(0),F(1),1-small,1-large}
    for slope in [m-Q,m-3*Q]:
        for j in range(slope+1):
            z=F(j,slope)
            cuts.add(z)
            cuts.add((z-small)%1)
            cuts.add((z-large)%1)
    cuts=sorted(cuts)
    mass=defaultdict(F); hist=defaultdict(F)
    adjacent_mass=F(0); adjacent_atoms=0
    for lo,hi in zip(cuts,cuts[1:]):
        U=(lo+hi)/2; weight=hi-lo
        x,y,W,A,r,v=state(U,n,p,C)
        mass[r]+=weight; hist[r,W]+=weight
        xp,yp,Wp,Ap,rp,vp=state((U+small)%1,n,p,C)
        wrap=floor(U+small)
        ex=xp-x+wrap*(m-Q); ey=yp-y+wrap*(m-3*Q)
        assert ex in (0,1) and ey in (0,1)
        assert (rp-r)%C == (3*ex-ey)%C
        assert (vp-v)%C == (ex-ey)%C
        if (rp-r)%C == 2:
            assert ex==ey==1 and vp==v and Wp==W+1
            adjacent_atoms+=1; adjacent_mass+=weight
        xp,yp,Wp,Ap,rp,vp=state((U+large)%1,n,p,C)
        assert Wp==W and (rp-r)%C==2
        assert (vp-v)%C==2*inv%C and (Ap-A)%m==n*b%m
    multiplicities=defaultdict(int)
    for I in range(s-1):
        for J in range(s): multiplicities[I-J]+=1
    assert all(mass[r]==F(1,C) for r in range(C))
    for r in range(C):
        for W,count in multiplicities.items():
            assert hist[r,W]*C==F(count,s*(s-1))
    paired=0
    for W in multiplicities:
        v2=inv*(2-2*W)%C; v3=inv*(3-2*W)%C; v4=inv*(4-2*W)%C
        for a in range(C):
            assert a*(v4-v2-2*inv)%C==0
            assert a*(v4+v2-2*v3)%C==0
            paired+=1
    aliases=0
    for a in sorted({0,1,2,3,C//2,C-1}):
        # A shared alias is any z with n | Cz-2a.
        z=2*a*pow(C,-1,n)%n
        u=F(z)-F(2*a,C)
        for P in sorted({p,n}):
            sp=(P-1)//2; invP=pow(P,-1,C)
            for W in range(1-sp,sp-1):
                for r in range(-3,5):
                    v=invP*(r-2*W)%C
                    phase=F(r*z,2)+u*(F(W)-F(r,2))/P
                    assert (F(a*v,C)-phase).denominator==1
                    aliases+=1
    out.append(dict(n=n,C=C,p=p,physical_atoms=len(cuts)-1,
                    adjacent_atoms=adjacent_atoms,
                    adjacent_mass=str(adjacent_mass),
                    all_residue_and_W_masses_exact=True,
                    paired_frequency_identities=paired,
                    odd_address_alias_identities=aliases))
print(json.dumps(dict(scope='Exact forward identities; no unfactored paired-report supplier',
                      fixtures=out,
                      total_physical_atoms=sum(x['physical_atoms'] for x in out),
                      total_paired_identities=sum(x['paired_frequency_identities'] for x in out),
                      total_alias_identities=sum(x['odd_address_alias_identities'] for x in out)),
                 indent=2,sort_keys=True))
