from collections import Counter
from math import gcd,isqrt
import json
from localized import interval_divisors,prime_interval,residual_product,with_base,ceildiv,tangent


def reference_factors(n):
    factors = {}
    p = 2
    while p*p<=n:
        while n%p==0:
            factors[p] = factors.get(p,0)+1
            n//=p
        p+=1
    if n>1:
        factors[n] = factors.get(n,0)+1
    return factors


def divisors(factors):
    ds = [1]
    for p,e in factors.items():
        ds = [x*p**j for x in ds for j in range(e+1)]
    return sorted(ds)


def main():
    summary,stats,branches = Counter(),Counter(),Counter()
    for n in range(2,351):
        for u in range(1,min(n,35)+1):
            for l,h in ((u,u),(u,min(n,u+2)),(u,min(n,2*u)),(u,u-1)):
                assert interval_divisors(n,l,h,stats)==[x for x in range(l,h+1) if n%x==0]
                summary['small_divisor_ranges']+=1
    fixtures = (1009*1013,53*59*61,43**2*73,43*47*53*59,3**3*5**2*101*103,
                2**6*3**4*7**3,1009**3,1009*1013*1019)
    for n in fixtures:
        fac = reference_factors(n)
        ds = divisors(fac)
        for c in sorted(set(fac)|{isqrt(n)}):
            for l,h in ((c-2,c+2),(c,2*c),(ceildiv(c,2),c)):
                l,h = max(1,l),min(n,h)
                assert interval_divisors(n,l,h,stats)==[x for x in ds if l<=x<=h]
                assert prime_interval(n,l,h,stats)==[x for x in sorted(fac) if l<=x<=h]
                summary['named_divisor_and_prime_ranges']+=1
    example = {}
    for r in range(15,501):
        fac = reference_factors(r)
        if sum(fac.values())<2:
            continue
        center = isqrt(r)+int(isqrt(r)**2<r)
        for m in (2,4,8,16):
            for lo,hi in ((2,min(20,r-1)),(center,min(2*center,r-1))):
                for base in (2,3,5,7,11):
                    if gcd(base,r)!=1:
                        continue
                    before = branches.copy()
                    status,g = with_base(r,lo,hi,m,base,branches)
                    if status=='split':
                        assert 1<g<r and r%g==0
                    if status=='empty':
                        assert not any(lo<=p<=hi for p in fac)
                    for key in branches:
                        if branches[key]>before[key] and key not in example:
                            example[key] = [r,lo,hi,m,base]
                    summary['base_sweeps_'+status]+=1
                for p in fac:
                    if lo<=p<=hi:
                        s=lo
                        while ceildiv((m+1)*s,m)<=p:
                            s=ceildiv((m+1)*s,m)
                        a,b=tangent(r,s,m)
                        err = s*(a*(r//p)+b*p)-(a*r+b*s*s)
                        assert err*err*m**3<=16*r*s*s
                        summary['local_tangent_bounds']+=1
    synthetic=Counter()
    for r,z,vs in ((105,1,[4,6,8]),(49,1,[8,15])):
        g=residual_product(r,z,vs,synthetic)
        assert 1<g<r and r%g==0
    for n in (1009*1013,43*73,109*139,1009*1031):
        center=isqrt(n)
        top=isqrt(2*n-1)
        entries=[j for j in range(center+1,top+1) if isqrt(j*j-n)**2==j*j-n]
        cutoffs=range(center,top+1) if top-center<=1000 else sorted({center,top,*entries,*(j-1 for j in entries)})
        for j in cutoffs:
            l=j-isqrt(j*j-n) if j*j>=n else center+1
            ds=interval_divisors(n,l,center,stats)
            assert sorted((d+n//d)//2 for d in ds)==[x for x in entries if x<=j]
            summary['complete_alias_lists']+=1
    print(json.dumps(dict(summary=summary,reference_branches=stats,sweep_branches=branches,
                          first_branch_fixtures=example,synthetic=synthetic),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
