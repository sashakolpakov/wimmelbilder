"""Preregistered exact mesh and semiprime-dictionary controls; stdlib only."""
import bisect
import json
from fractions import Fraction
from math import isqrt


def grid(bound, r):
    out = [1]
    while out[-1] <= bound:
        k = out[-1]
        out.append(min(bound + 1, k + max(1, k // r)))
    return out


def lower(length, points):
    if length == 0:
        return 0
    return points[bisect.bisect_right(points, length) - 1]


def tv(i, j):
    a, b = i
    c, d = j
    assert a < b and c < d
    return 1 - Fraction(max(0, min(b, d) - max(a, c)), max(b-a, d-c))


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def gap(n, u):
    v = (n + u - 1) // u
    return v - u


def first_less(n, b):
    lo, hi = 2, isqrt(n)+1
    while lo < hi:
        mid = (lo+hi)//2
        if mid*(mid+b-1) >= n:
            hi = mid
        else:
            lo = mid+1
    return lo


def kind(a, u, v):
    return 0 if a < u else (2 if v <= a else 1)


def compile_runs(n, addresses, r):
    upper = isqrt(n)
    cuts = {2, upper+1}
    cuts.update(k for k in grid(upper, r) if 2 <= k <= upper+1)
    cuts.update(first_less(n, b) for b in grid(n, r))
    for a in addresses:
        for k in (a+1, (n+a-1)//a):
            if 2 <= k <= upper+1:
                cuts.add(k)
    cuts = sorted(cuts)
    return [(a,b) for a,b in zip(cuts,cuts[1:]) if a < b]


def signature(n, u, addresses, r):
    v = (n+u-1)//u
    return (lower(u, grid(isqrt(n),r)), lower(v-u,grid(n,r)),
            tuple(kind(a,u,v) for a in addresses))


def main():
    length_checks = endpoint_checks = 0
    endpoint_max = Fraction(0)
    for bound in range(1,201):
        for r in (2,3,5,11):
            points=grid(bound,r)
            for length in range(bound+1):
                v=lower(length,points)
                assert 0 <= v <= length
                assert length-v <= Fraction(length,r)
                length_checks += 1
    for n in range(4,91):
        divisors=[d for d in range(1,n+1) if n%d==0]
        for a in range(1,n):
            pos=bisect.bisect_right(divisors,a)
            d,e=divisors[pos-1:pos+1]
            for r in (2,5,11):
                left=lower(a-d,grid(max(1,a-1),r))
                right=lower(e-a,grid(n-a,r))
                err=tv((d,e),(a-left,a+right))
                assert err <= Fraction(1,r)
                endpoint_max=max(endpoint_max,err)
                endpoint_checks += 1
    primes=[p for p in range(3,32,2) if prime(p)]
    cases = run_checks = address_checks = three_gap_checks = 0
    small_gap_hits = small_gap_trials = trivial_gap_rejections = 0
    max_tv=Fraction(0)
    max_runs=0
    for ip,p in enumerate(primes):
        for q in primes[ip+1:]:
            n=p*q
            for r in (2,3,5,11):
                for g in range(1,min(2*r,n)+1):
                    small_gap_trials += 1
                    z=isqrt(g*g+4*n)
                    if z*z==g*g+4*n and (z-g)%2==0:
                        a,b=(z-g)//2,(z+g)//2
                        assert a*b==n
                        if not 1<a<=b<n:
                            assert a==1 and b==n
                            trivial_gap_rejections += 1
                            continue
                        assert (a,b)==(p,q)
                        small_gap_hits += 1
                if q-p <= 2*r:
                    assert isqrt((q-p)**2+4*n)==p+q
                dictionaries=[sorted({1,p-1,p,q-1,q,n-1}),list(range(1,n)),
                              sorted({1,isqrt(n),n-1})]
                for addresses in dictionaries:
                    runs=compile_runs(n,addresses,r)
                    max_runs=max(max_runs,len(runs))
                    # Independent direct census: no arithmetic boundary formula.
                    direct=[]
                    old=None
                    for u in range(2,isqrt(n)+1):
                        sig=signature(n,u,addresses,r)
                        if sig != old:
                            direct.append(u)
                            old=sig
                    assert [a for a,b in runs]==direct
                    run_checks += len(runs)
                    a,b=next((a,b) for a,b in runs if a<=p<b)
                    v=(n+a-1)//a
                    truth=[(1,p),(p,q),(q,n)]
                    guess=[(1,a),(a,v),(v,n)]
                    for x,y in zip(truth,guess):
                        err=tv(x,y)
                        max_tv=max(max_tv,err)
                        assert err <= Fraction(3,r)
                        three_gap_checks += 1
                    for t in addresses:
                        actual=kind(t,p,q)
                        predicted=kind(t,a,v)
                        assert actual==predicted
                        err=tv(truth[actual],guess[predicted])
                        assert err <= Fraction(3,r)
                        address_checks += 1
                    cases += 1
    print(json.dumps({
        'scope':'exact finite mesh/dictionary controls; no unknown-gap sampler',
        'length_checks':length_checks,
        'general_input_address_mesh_checks':endpoint_checks,
        'general_input_max_tv':str(endpoint_max),
        'semiprime_dictionary_cases':cases,
        'compiled_runs_checked_against_direct_census':run_checks,
        'largest_run_inventory':max_runs,
        'dictionary_address_checks':address_checks,
        'three_gap_checks':three_gap_checks,
        'semiprime_max_tv':str(max_tv),
        'small_gap_discriminant_trials':small_gap_trials,
        'small_gap_hits':small_gap_hits,
        'trivial_gap_rejections':trivial_gap_rejections,
    },indent=2,sort_keys=True))


if __name__ == '__main__':
    main()
