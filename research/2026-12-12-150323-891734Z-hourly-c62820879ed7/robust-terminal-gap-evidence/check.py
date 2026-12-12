"""Exact preregistered padded terminal-gap controls, standard library only."""
import json
from fractions import Fraction as Q
from math import isqrt


def divisors(n):
    return [d for d in range(1,n+1) if n%d==0]


def least_prime(n):
    return next((d for d in range(2,isqrt(n)+1) if n%d==0),n)


def triangular_prefix(n, k):
    """Sum of min(x,n-x) for 0<=x<k, exactly."""
    h=n//2
    low=min(k,h+1)
    out=low*(low-1)//2
    if k>h+1:
        count=k-h-1
        out+=count*n-(h+1+k-1)*count//2
    return out


def main():
    mismatch_cases=prefix_cases=0
    for n in range(5,66,2):
        h=n//2
        for x in range(1,n):
            count=sum(((a*x)%n<h)!=(((a+1)*x)%n<h) for a in range(n))
            assert count==2*min(x,n-x)
            mismatch_cases+=1
        for k in range(n+1):
            assert triangular_prefix(n,k)==sum(min(x,n-x) for x in range(k))
            prefix_cases+=1
    paths=updates=brackets=bad_windows=0
    max_rounds=0
    max_contraction=Q(0)
    recovered=[]
    for n in (9,15,25,45,77):
        p=least_prime(n)
        q=n//p
        for r in (67,131,257):
            if r<=n:
                continue
            N=n*r
            target=r*q
            b=r//64
            assert 2*b+1>=Q(r,64)
            cap=2*n.bit_length()+8
            bad={target-1,target,target+1}
            for choice in (-1,0,1):
                lo,hi=r,N-r
                rounds=0
                while 4*(hi-lo)>r:
                    width=hi-lo
                    center=(lo+hi)//2
                    t=center+choice*b
                    assert 1<=lo<t<hi<=N-1
                    hit=sum(center+z in bad for z in range(-b,b+1))
                    assert Q(hit,2*b+1)<=Q(len(bad),2*b+1)
                    bad_windows+=1
                    if t>=target:
                        hi=t
                    else:
                        lo=t+1
                    assert lo<=target<=hi
                    ratio=Q(hi-lo,width)
                    max_contraction=max(max_contraction,ratio)
                    assert ratio<=Q(5,8)
                    rounds+=1
                    updates+=1
                    assert rounds<=cap
                candidate=((lo+r-1)//r)*r
                assert candidate==target and candidate<=hi
                assert candidate//r==q and n%q==0 and 1<q<n
                paths+=1
                max_rounds=max(max_rounds,rounds)
            width=r//4
            for lo in range(target-width,target+1):
                hi=lo+width
                multiples=[z for z in range(lo,hi+1) if z%r==0]
                assert multiples==[target]
                brackets+=1
            recovered.append({'n':n,'r':r,'proper_quotient':q})
    native_gap_checks=0
    max_nonterminal=Q(0)
    min_terminal=Q(1)
    for n in (19**2,19*23,23**2,19**2*23):
        p=least_prime(n)
        q=n//p
        ds=divisors(n)
        for d,e in zip(ds,ds[1:]):
            mean=Q(2*(triangular_prefix(n,e)-triangular_prefix(n,d)),n*(e-d))
            if d==q:
                assert mean>Q(2,5)
                min_terminal=min(min_terminal,mean)
            else:
                assert mean<=Q(2,p)
                max_nonterminal=max(max_nonterminal,mean)
            native_gap_checks+=1
    positive_cases=reciprocal_cases=0
    for n in range(9,302,2):
        p=least_prime(n)
        if p==n:
            continue
        q=n//p
        for B in (1,2,3,5,11,19):
            known=next((d for d in range(2,min(B,n)+1) if n%d==0),None)
            errors=0
            for t in range(1,n):
                predicted=(t>=n//known) if known else True
                actual=t>=q
                errors+=predicted!=actual
                if B*t>=n:
                    report=not any(n%u==0 for u in range(2,(n+t-1)//t))
                    assert report==actual
                    reciprocal_cases+=1
            assert errors<=n//B
            positive_cases+=1
    pooled_controls=0
    R=64
    primes=[r for r in range(R,2*R+1) if least_prime(r)==r]
    for n in (15,25,45):
        moduli=[n*r for r in primes]
        assert len(set(moduli))==len(primes)
        assert len({M.bit_length()-1 for M in moduli})<=2
        profiles=[[1]*len(primes),[50 if i<2 else 0 for i in range(len(primes))],
                  [i%9 for i in range(len(primes))]]
        for counts in profiles:
            mean=sum((min(Q(1),Q(c,2*(r//64)+1)) for r,c in zip(primes,counts)),Q(0))/len(primes)
            bound=Q(64*sum(counts),R*len(primes))
            assert mean<=bound
            pooled_controls+=1
    print(json.dumps({
        'scope':'exact boundary and classifier controls; supplier not implemented',
        'mismatch_identities':mismatch_cases,
        'triangular_prefix_checks':prefix_cases,
        'padded_exact_paths':paths,
        'padded_updates':updates,
        'maximum_rounds':max_rounds,
        'maximum_contraction':str(max_contraction),
        'final_multiple_brackets':brackets,
        'bad_window_counts':bad_windows,
        'native_gap_checks':native_gap_checks,
        'maximum_nonterminal_mean':str(max_nonterminal),
        'minimum_terminal_mean':str(min_terminal),
        'public_positive_classifier_cases':positive_cases,
        'strict_reciprocal_tests':reciprocal_cases,
        'pooled_inventory_controls':pooled_controls,
        'pooled_auxiliary_primes':len(primes),
        'padded_fixtures':recovered,
    },indent=2,sort_keys=True))


if __name__=='__main__':
    main()
