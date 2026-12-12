"""Controls for the fixed N-dependent arm, including real prime pad generation."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from random import Random
import json
import numpy as np
from flint import fmpz


def table(ell):
    a=[-1]*ell
    a[0]=0
    for x in range(1,ell):
        a[x*x%ell]=1
    return a


def arm(z):
    k=z+((3-z)%4)
    while not fmpz(k).is_prime():
        k+=4
    return k


def interval(n,ell):
    return ((1<<(ell-1))+n-1)//n,((1<<ell)-1)//n


def grade(p,q,r,ell,ch):
    n=p*q
    assert r>n and (r*n).bit_length()==ell and arm((r*n).bit_length())==ell
    eps=-ch[(r*n)%ell]
    t=eps*r%ell
    sign=-ch[(1+p)*(1+eps*q*r)%ell]
    alpha=-ch[(1+p)%ell]*ch[q%ell]
    assert sign == alpha*ch[(t+pow(q,-1,ell))%ell]
    assert ch[t]==-ch[n%ell]
    return t,sign


def score(ell,public_rows):
    ch=table(ell)
    all_scores=[sum(y*ch[(t+h)%ell] for t,y in public_rows) for h in range(ell)]
    ranking=sorted(range(ell),key=lambda x:(-abs(all_scores[x]),x))
    return ranking[0],all_scores[ranking[0]],abs(all_scores[ranking[0]])-abs(all_scores[ranking[1]])


def small_primes(a,b):
    sieve=bytearray(b'\x01')*(b+1)
    sieve[:2]=bytes([0,0])
    for k in range(2,isqrt(b)+1):
        if sieve[k]:
            sieve[k*k::k]=bytes((b-k*k)//k+1)
    return [r for r in range(a,b+1) if sieve[r]]


def small():
    out=[]
    for p,q in [(3,5),(5,7),(7,11)]:
        n=p*q
        for ell in [19,23]:
            lo,hi=interval(n,ell)
            ch=table(ell)
            arrivals=Counter()
            pre= {}
            hist=Counter()
            for r in small_primes(lo,hi):
                t,sgn=grade(p,q,r,ell,ch)
                arrivals[t]+=1
                pre.setdefault(t,set()).add(r%ell)
                hist[t,sgn]+=1
            assert max(map(len,pre.values()))<=2
            tot=sum(arrivals.values())
            true=pow(q,-1,ell)
            corr=sum(count*y*ch[(t+true)%ell] for (t,y),count in hist.items())
            out.append(dict(n=n,ell=ell,r_range=[lo,hi],pads=tot,support=len(arrivals),
                            max_t_count=max(arrivals.values()),max_preimages=max(map(len,pre.values())),
                            signed_true_trace=str(Fraction(corr,tot))))
    p,q,ell=257,263,43
    lo,hi=interval(p*q,ell)
    r=int(fmpz(lo-1).next_prime()) if hasattr(fmpz(7),'next_prime') else lo
    while not fmpz(r).is_prime():
        r+=1
    assert lo<=r<=hi and (p+1)%ell==0
    t,y=grade(p,q,r,ell,table(ell))
    assert y==0
    return out,dict(n=p*q,ell=ell,r=r,t=t,zero_mean=True)


def pad_draw(n,ell,rng):
    lo,hi=interval(n,ell)
    first=lo|1
    count=0
    while True:
        r=first+2*rng.randrange((hi-first)//2+1)
        count+=1
        if fmpz(r).is_prime():
            return r,count


def simulator(N,p,rng):
    """Known-factor simulated oracle, accepts no requested arm or excluded shift."""
    ell=arm(N.bit_length())
    ch=table(ell)
    eps=-ch[N%ell]
    native=-ch[(p+1)*(1+eps*(N//p))%ell]
    reps=64*(ell-2)**2
    positive=int(rng.binomial(reps,(1+native/(2*(ell-2)))/2))
    return (1 if positive*2>=reps else -1),reps


def large():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    ell=arm(2*n.bit_length()+5)
    prng=Random(12121820)
    rng=np.random.Generator(np.random.PCG64(12121821))
    records=[]
    for _ in range(2):
        ch=table(ell); public=[]; tests=total=wrong=hits=0; widths=[]
        for i in range(128):
            r,count=pad_draw(n,ell,prng)
            y,reps=simulator(n*r,p,rng)
            t=(-ch[(n*r)%ell]*r)%ell
            public.append((t,y))
            # Grading is performed after obtaining the public response.
            tt,native=grade(p,q,r,ell,ch)
            assert t==tt
            wrong+=int(native!=0 and y!=native)
            hits+=native==0
            tests+=count
            total+=reps
            widths.append(r.bit_length())
        best,signed,margin=score(ell,public)
        records.append(dict(ell=ell,padded_input_bits=ell,prime_pad_bits=[min(widths),max(widths)],
                            certified_draws=len(public),odd_proposals=tests,represented_records=total,
                            zero_bias_pads=hits,wrong_nonzero_majorities=wrong,
                            distinct_t=len({t for t,_ in public}),blind_candidate=best,
                            true_q_inverse=pow(q,-1,ell),winner_score=signed,absolute_score_gap=margin))
        ell=arm(ell+1)
    return dict(n_bits=n.bit_length(),arms=records)


if __name__=='__main__':
    small_rows,bad=small()
    print(json.dumps({'small':small_rows,'bad_arm':bad,'large':large()},indent=2,sort_keys=True))
