"""One-bit prime-arm score census. This decoder receives only arm, j, bit."""
from math import gcd
from random import Random
from time import monotonic
import json
from flint import fmpz
import numpy as np
from check import prime_after,recover


def primitive_root(ell):
    a=ell-1
    primes=[]
    d=2
    while d*d<=a:
        if a%d==0:
            primes.append(d)
            while a%d==0:
                a//=d
        d+=1
    if a>1:
        primes.append(a)
    return next(g for g in range(2,ell) if all(pow(g,(ell-1)//d,ell)!=1 for d in primes))


def score_arm(ell,data):
    """Return integer agreement sums indexed by the candidate residue."""
    g=primitive_root(ell)
    order=ell-1
    listing=np.empty(order,dtype=np.int64)
    v=1
    for i in range(order):
        listing[i]=v
        v=v*g%ell
    assert v==1
    hist=np.zeros(ell,dtype=np.int64)
    for j,bit in data:
        if j:
            hist[j]+=1-2*bit
    signs=np.where(2*listing<ell,1,-1)
    cyclic=np.fft.ifft(np.conj(np.fft.fft(hist[listing]))*np.fft.fft(signs)).real
    rounded=np.rint(cyclic)
    assert max(abs(cyclic-rounded),default=0)<1.e-6
    scores=np.zeros(ell,dtype=np.int64)
    scores[listing]=rounded.astype(np.int64)
    return scores


def exact_score(ell,data,t):
    return sum((1-2*bit)*(1 if 2*((j*t)%ell)<ell else -1) for j,bit in data if j)


def reports(n,q,p,arms,C):
    b=(-C*pow(2,-1,n))%n
    k=(C+2*b)//n
    gen=Random(12122027)
    s=(p-1)//2
    views=[[] for _ in arms]; changed=[0,0]
    for _ in range(1048576):
        arm=gen.randrange(len(arms))
        if arm==1:
            arm=2; changed[1]+=1
        ell=arms[arm]
        j=gen.randrange(ell)
        if arm==0:
            bit=int(2*((q+1)*j%ell)>=ell)
            changed[0]+=1
        else:
            h=(2*n*j+ell)//(2*ell)
            w=gen.randrange(s-1)-gen.randrange(s)
            bit=int(2*((q*k*(h-w))%C)>=C)
        views[arm].append((j,bit))
    return views,changed


def main():
    p=664613997892457936451903530140184963
    q=996920996838686904677855295210326351
    n=p*q
    arms=[ell for ell in range(16385,32769,2) if fmpz(ell).is_prime()][:1024]
    C=prime_after(n**3)
    start=monotonic()
    views,changed=reports(n,q,p,arms,C)
    chosen=[]; misses=[]; good_floor=1.0; tests=0
    for i,(ell,data) in enumerate(zip(arms,views,strict=True)):
        if monotonic()-start>120:
            raise TimeoutError(f"two-minute limit after {i} arms")
        assert gcd(n,ell)==1
        scores=score_arm(ell,data)
        winner=1+int(scores[1:].argmax()) if data else 0
        chosen.append(winner)
        # The native residues enter only the independent grade of the complete score vector.
        for t in (winner or 1,1,q%ell,(-q)%ell):
            assert int(scores[t])==exact_score(ell,data,t)
            tests+=1
        if winner!=q%ell:
            misses.append((i,ell,winner,q%ell))
        if i>=2 and data:
            true=q%ell
            other=max(max(scores[1:true],default=-len(data)),max(scores[true+1:],default=-len(data)))
            good_floor=min(good_floor,(int(scores[true])-int(other))/len(data))
    factor,steps,den,product=recover(n,arms,chosen)
    assert factor==q
    return dict(arm_count=len(arms),largest_ell=max(arms),records=sum(map(len,views)),
                corrupted_records=changed,whole_record_TV_upper="1/512",reported_bits_per_record=1,
                candidate_scores=sum(l-1 for l in arms),exact_direct_checks=tests,
                incorrect_arms=misses,minimum_uncorrupted_true_margin=round(good_floor,6),
                CRT_product_bits=product.bit_length(),convergents_until_verified=steps,
                winning_denominator=den,verified_proper_factor=str(factor))


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
