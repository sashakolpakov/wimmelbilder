from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from random import Random
import json

from sampler import draw, norm_squared, row_squares, values, lower_amplitude

SMALL=((3,5),(5,7),(7,11),(11,13),(17,19))


def grade(p,q,stats):
    n=p*q
    out={}
    for original in range(1,n):
        # The new start for a complemented interval merely permutes all sites.
        h=min(original,n-original)
        alpha=Q(h,n)
        variance=alpha*(1-alpha)
        row=[0]*p
        column=[0]*q
        for a in range(h):
            row[a%p]+=1
            column[a%q]+=1
        amplitudes=[int(a<h)-Q(row[a%p],q)-Q(column[a%q],p)+alpha for a in range(n)]
        energy=sum((s*s for s in amplitudes),Q(0))/n
        assert energy==norm_squared(n,p,q,h) and h*Q(1,5*n)<=energy<=variance
        actual=[s*s/(n*energy) for s in amplitudes]
        assert sum(actual)==1
        envelope=[]
        for x,v in enumerate(amplitudes):
            w,upper=values(n,p,q,h,x)
            assert w==v and v*v<=upper
            envelope.append(upper)
        env_total=4*Q(h*n+p*row_squares(h,p)+q*row_squares(h,q)+h*h,n)
        assert sum(envelope)==env_total and env_total<=16*h
        baseline=[int(x<h)-alpha for x in range(n)]
        lower=[Q(0)]*n
        r=2
        while r<p:
            next_lower=[]
            for x in range(n):
                assert abs(amplitudes[x]-baseline[x])<=Q(2,r)
                m=lower_amplitude(baseline[x],r)**2/(n*variance)
                assert lower[x]<=m<=actual[x]
                next_lower.append(m)
            lower=next_lower
            assert 1-sum(lower)<=Q(8,r)
            stats['clearance_site_grades']+=n
            r*=2
        rho=1-sum(lower)
        assert rho>0
        repaired=[(a-b)/rho for a,b in zip(actual,lower)]
        assert sum(repaired)==1
        assert all(l+rho*v==a for l,v,a in zip(lower,repaired,actual))
        accept=[]
        for x,e in enumerate(envelope):
            m=lower_amplitude(baseline[x],r//2)**2
            threshold=(amplitudes[x]**2-energy*m/variance)/e
            assert 0<=threshold<=1
            probability=e*threshold/env_total
            accept.append(probability)
        accepted=sum(accept)
        assert all(a/accepted==f for a,f in zip(accept,repaired))
        stats['exact_lengths']+=1
        stats['direct_site_grades']+=n
        stats['residual_site_grades']+=n
    signals=[]
    for b in range(1,n.bit_length()):
        short,wide=n//2**(b+1),n//2**b
        bit=lambda x:(x>>b)&1
        f=[2*(1<=x<=short)-(1<=x<=wide)+bit(n)*(x==n-1) for x in range(n)]
        assert f[0]==sum(f)==0 and max(map(abs,f))<=1
        F0=-Q(sum(f[::p]),q)-Q(sum(f[::q]),p)
        z=p*bit(q)+q*bit(p)
        assert F0*n==z
        signals.append(z)
        stats['dyadic_addresses']+=1
    assert p in signals or q in signals
    out['centered_dyadic_outputs']=signals
    return out


def main():
    stats=Counter()
    fixtures=[]
    for p,q in SMALL:
        fixtures.append(dict(n=p*q,**grade(p,q,stats)))
    rng=Random(367013)
    branches=Counter()
    large=Counter()
    digest=sha256()
    max_proposals=max_trial=0
    for p,q in SMALL+((1009,1013),):
        n=p*q
        big=p==1009
        lengths=(1,31,n//3,n-17) if big else sorted(set((1,n//3,n//2,n-2,n-1)))
        for h in lengths:
            for stride in ((5,) if big else (1,2)):
                offset=n//7 if big else n-3
                for _ in range(32 if big else 24):
                    x,c=draw(n,h,stride,offset,rng)
                    i=((x-offset)*pow(stride,-1,n))%n
                    a,_=values(n,p,q,h,i)
                    assert a!=0
                    if c['path']=='residual':
                        assert n%c['last_trial']==0 and c['proposals']>=1
                    else:
                        assert c['last_trial']<p and c['proposals']==0
                    digest.update((json.dumps([n,h,stride,offset,x,c],sort_keys=True)+'\n').encode())
                    branches[c['path']]+=1
                    if big:large[c['path']]+=1
                    max_trial=max(max_trial,c['last_trial'])
                    max_proposals=max(max_proposals,c['proposals'])
    print(json.dumps({'scope':'exact rational law and supplied-interval production; fixed-seed draws',
                      'exact':dict(stats),'fixtures':fixtures,'all_draws':dict(branches),
                      'larger_draws':dict(large),'largest_trial':max_trial,
                      'largest_residual_proposals':max_proposals,
                      'draws_sha256':digest.hexdigest()},sort_keys=True,indent=2))


if __name__=='__main__':
    main()
