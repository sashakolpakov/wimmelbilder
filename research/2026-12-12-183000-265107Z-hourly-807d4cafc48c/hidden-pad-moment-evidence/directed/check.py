"""Preregistered exceptional directions and error correction; python-flint only for prime fixtures."""
from math import prod
import json
from flint import fmpz

from moments import recover, run as census


def chi(x,ell):
    v=pow(x%ell,(ell-1)//2,ell)
    return -1 if v==ell-1 else v


def sites(n,ell):
    return [t for t in range(1,ell) if chi(t,ell)==-chi(n,ell)]


def directions(ell,ts,shift,orientation,tie_sign):
    return [orientation*chi(t+shift,ell) if (t+shift)%ell else tie_sign for t in ts]


def exceptional():
    p,q,ell=37,43,19
    n=p*q
    ts=sites(n,ell)
    assert all(chi((1+p)*(1+t*q),ell)==0 for t in ts)
    native=pow(q,-1,ell)
    out=directions(ell,ts,1,1,1)
    _,wrong,_=recover(ell,ts,out)
    assert native==4 and wrong==1
    return dict(n=n,ell=ell,coset=ts,reported_directions=out,
                true_signed_bias_numerators=[0]*len(ts),
                moments=[sum(t**j*v for t,v in zip(ts,out))%ell for j in range(3)],
                true_shift=native,inferred_shift=wrong,actual_q_mod=q%ell,wrong_q_mod=pow(wrong,-1,ell))


def operands():
    base=2*19*23*31
    j=((1<<43)+base)//base
    p=j*base-1
    while not fmpz(p).is_prime():
        p+=base
    q=2*p+1
    while not fmpz(q).is_prime():
        q+=2
    return p,q


def fixture(p,q):
    n=p*q
    modulus=1; ell=19; records=[]
    while modulus*modulus<=64*n**3:
        if fmpz(ell).is_prime() and n%ell:
            shift=pow(q,-1,ell)
            ts=sites(n,ell)
            orient=-chi((1+p)*q,ell)
            tie=1 if len(records)%2==0 else -1
            if not orient:
                fake=1 if shift!=1 else 2
                signs=directions(ell,ts,fake,1,tie)
            else:
                signs=directions(ell,ts,shift,orient,tie)
                assert all(sign == -chi((1+p)*(1+t*q),ell) for t,sign in zip(ts,signs) if (t+shift)%ell)
            records.append((ell,signs)); modulus*=ell
        ell+=4
    return records


def convergents(x,y):
    an2,an1,bn2,bn1=0,1,1,0
    while y:
        k,r=divmod(x,y)
        a,b=k*an1+an2,k*bn1+bn2
        yield a,b
        an2,an1,bn2,bn1=an1,a,bn1,b
        x,y=y,r


def blind(n,records):
    residual, modulus=0,1
    recovered=[]
    for ell,word in records:
        ts=sites(n,ell)
        try:
            _,s,_=recover(ell,ts,word)
            qhat=pow(s,-1,ell)
        except (AssertionError,KeyError,ValueError,TypeError):
            qhat=-n%ell
        recovered.append((ell,qhat))
        residual+=modulus*((qhat-residual)*pow(modulus,-1,ell)%ell)
        modulus*=ell
    trials=0
    for a,b in convergents(residual,modulus):
        k,r=divmod(a*modulus,b)
        if r:
            continue
        u=residual-k
        if not 1<u<n:
            continue
        trials+=1
        if n%u==0:
            return sorted((u,n//u)),recovered,trials,modulus
    return None,recovered,trials,modulus


def integrated():
    p,q=operands()
    rec=fixture(p,q)
    got,hats,trials,modulus=blind(p*q,rec)
    assert got==[p,q]
    wrong=[ell for ell,z in hats if z!=q%ell]
    exceptional=[ell for ell,_ in rec if (1+p)%ell==0]
    E=prod(wrong)
    assert wrong==exceptional and {19,23,31} <= set(wrong)
    assert (p+1)%E==0 and 2*q*E*E<modulus
    return dict(n=p*q,bits=(p*q).bit_length(),verified=got,arms=len(rec),
                range=[rec[0][0],rec[-1][0]],CRT_product=modulus,
                incorrect_arms=wrong,corrupt_prime_product=E,trial_division_candidates=trials)


if __name__=='__main__':
    print(json.dumps(dict(census=census(),exceptional=exceptional(),integrated=integrated()),
                     indent=2,sort_keys=True))
