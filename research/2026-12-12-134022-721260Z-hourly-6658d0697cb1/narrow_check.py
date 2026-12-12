"""Separate exact representation check for the prescribed narrow front."""
from math import gcd, prod, isqrt
from random import Random
from pathlib import Path
from hashlib import sha256
import json
import check as wide


def main():
    A,D = wide.A,wide.D0
    nf={wide.next_prime((1<<128)+c):1 for c in (101,10001,50001)}
    n=prod(nf)
    assert len(nf)==3 and all(p>10**5 for p in nf)
    ps=list(wide.BASE)
    rng=Random(2026121217)
    assert all(n%p for p in ps)
    cap=wide.iroot(n*n,5)
    steps=[]
    checks=0
    while D**3<A**3*n:
        ru,rc=D//(2*A*A),cap//D
        R=min(ru,rc)
        lo=wide.ceildiv(R,2)
        rejects={'composite':0,'duplicate':0}
        while True:
            r=rng.randrange(lo,R+1)
            if not wide.prime(r):
                rejects['composite']+=1
                continue
            if r in ps:
                rejects['duplicate']+=1
                continue
            assert gcd(r,n)==1, 'unexpected legitimate factor exit'
            break
        old=D
        D*=r
        ps.append(r)
        assert r*A*A<=old and D<=cap
        ds,cc,mx=wide.check_mesh(ps)
        checks+=cc-1
        capped=rc<ru
        if capped:
            assert 3**5*D**5>=n*n and D**3>=A**3*n
        else:
            assert 5*A*A*D>=old*old
        steps.append({'D_before':str(old),'prime':str(r),'D_after':str(D),
                      'capped':capped,'rejected':rejects,
                      'divisors':len(ds),'central_divisors':cc,'max_gap':str(mx)})
    assert D**5<=n*n and D**3>=A**3*n
    t=n//2; W=99*t*t//100; B=t*t//200
    lo,hi=wide.ceildiv(W,n*D),(W+B)//(n*D)
    while True:
        ell=rng.randrange(lo,hi+1)
        if wide.prime(ell) and ell not in ps:
            assert gcd(ell,n)==1, 'unexpected legitimate factor exit'
            break
    k=D*ell;w=n*k
    assert W<=w<=W+B and gcd(k,n)==1 and isqrt(w)**2!=w
    kf=dict.fromkeys(ps+[ell],1);wf=nf|kf
    J,pair,counted,_=wide.earliest_from_factors(w,wf)
    assert J<=t and 1<gcd(pair[0],n)<n
    kd,nd=wide.divisors(kf),wide.divisors(nf)
    near=0; small=0;large=0; maximum=0; mini=None
    for u in kd:
        for v in nd:
            d=u*v
            if d*d>=w:continue
            e=w//d
            if d+e>2*t:continue
            near+=1
            if u<=D:small+=1
            else:
                assert u>=ell
                large+=1
            b=min(v,n//v)
            assert b**5<=3**5*n*n
            maximum=max(maximum,b)
            jj=(d+e)//2
            mini=jj if mini is None else min(mini,jj)
    assert near>0 and mini==J
    assert small>0 and large>0
    result={'protocol_sha256':sha256(Path('narrow-protocol.md').read_bytes()).hexdigest(),
            'n':str(n),'native_bits':n.bit_length(),
            'native_factors':list(map(str,sorted(nf))),
            'D':str(D),'D_bits':D.bit_length(),'D_divisors':2**len(ps),
            'k_divisors':len(kd),'steps':steps,'mesh_gap_checks':checks,
            'ell':str(ell),'w_bits':w.bit_length(),'J':str(J),
            'proper_gcd':str(gcd(pair[0],n)),
            'all_known_factor_pairs':counted,'near_square_pairs':near,
            'u_at_most_D':small,'u_at_least_ell':large,
            'largest_smaller_native_operand':str(maximum),
            'native_operand_bound_checked':'b^5 <= 3^5*n^2'}
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=='__main__':main()
