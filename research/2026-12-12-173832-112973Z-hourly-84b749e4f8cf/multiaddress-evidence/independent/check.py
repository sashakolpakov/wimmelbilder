from fractions import Fraction as F
from itertools import product
from math import gcd
from flint import acb, arb, ctx, fmpq, fmpz
import json

ctx.prec=512
NATIVES=[(25,5),(49,7),(121,11),(143,11),(961,31),(1022117,1009)]

def prime_after(x):
    x+=1
    if x%2==0: x+=1
    while not fmpz(x).is_prime(): x+=2
    return x

def circle(k,C):
    sn,cs=arb.sin_cos_pi_fmpq(fmpq(2*(k%C),C))
    return acb(cs,sn)

def cf(P,C,A,B):
    inv=pow(P,-1,C); s=(P-1)//2; b=-2*A*inv%C
    if b==0: triangle=acb(1)
    else:
        den=1-circle(b,C)
        triangle=((1-circle((s-1)*b,C))/((s-1)*den))*((1-circle(s*b,C))/(s*den)).conjugate()
    return circle(inv*B,C)*triangle

def ceiling(x): return -((-x.numerator)//x.denominator)

def direct(p,C,aa,rr,signs):
    s=(p-1)//2; inv=pow(p,-1,C); out=arb(0)
    for I in range(s-1):
        for J in range(s):
            W=I-J; val=arb(1)
            for a,r,sg in zip(aa,rr,signs):
                val *= (1+sg*circle(a*inv*(r-2*W),C).real)/2
            out+=val
    return out/(s*(s-1))

tally=dict(pads=0,menus=0,signed_words=0,split_words=0,unit_screen_clear=0,
           unit_screen_nonclear=0,certified_character_bounds=0,
           direct_path_checks=0,rotation_identities=0)
rows=[]
for n,p in NATIVES:
    q=n//p; B0=n**3
    for offset in [0,37,211,997]:
        C=prime_after(B0+offset); R=(7*C//13+offset)%C
        menus=[([1,n+1],[(n+1)*R%C,R]),
               ([1,1],[R,(R+n)%C]),
               ([1,n+1,3*n+1],[R*pow(a,-1,C)%C for a in [1,n+1,3*n+1]]),
               ([n**5-1],[R])]
        tally['pads']+=1
        for aa,rr in menus:
            d=len(aa); tally['menus']+=1
            words=[]
            for eps in product([-1,0,1],repeat=d):
                A=sum(e*a for e,a in zip(eps,aa)); B=sum(e*a*r for e,a,r in zip(eps,aa,rr))
                assert gcd(A,n)==1 or A%n==0
                tally['signed_words']+=1
                nu=pow(n,-1,C)*B%C
                assert pow(p,-1,C)*B%C==q*nu%C
                tally['rotation_identities']+=1
                ep=cf(p,C,A,B); en=cf(n,C,A,B)
                if A%n==0:
                    tally['split_words']+=1
                    rho=F(-2*A,C)
                    dist=min(F(nu,C),abs(F(nu,C)-F(1,2)),1-F(nu,C))
                    assert abs(rho)<=1 and n*dist<=1
                    assert abs(ep-en)<arb(fmpq(128,p))
                    tally['certified_character_bounds']+=1
                else:
                    for H in [1,2,4,8,16,32]:
                        if p<=2*H: continue
                        center=F(2*A,C)
                        failed=any(gcd(n,C*z-2*A)>1 for z in range(ceiling(center-H),(center+H).numerator//(center+H).denominator+1))
                        if failed: tally['unit_screen_nonclear']+=1
                        else:
                            tally['unit_screen_clear']+=1
                            assert abs(ep)<=arb(fmpq(4,H*H)) and abs(en)<=arb(fmpq(4,H*H))
                            tally['certified_character_bounds']+=2
                words.append((eps,ep))
            if p<=7:
                for signs in product([-1,1],repeat=d):
                    total=acb(0)
                    for eps,val in words:
                        coeff=F(1)
                        for e,sg in zip(eps,signs): coeff*=F(1,2) if e==0 else F(sg,4)
                        total+=val*arb(fmpq(coeff.numerator,coeff.denominator))
                    brute=direct(p,C,aa,rr,signs)
                    assert (total.real-brute).contains(0) and total.imag.contains(0)
                    tally['direct_path_checks']+=1
        rows.append(dict(n=n,p=p,pad_offset=offset,C=str(C)))
print(json.dumps(dict(scope='Certified forward identities and bounds; no averaged-runtime benchmark',tallies=tally,fixtures=rows),indent=2,sort_keys=True))
