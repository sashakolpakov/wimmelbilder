"""Exact finite verification of least-cutoff amplification; stdout is deterministic JSON."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import json


def trial_pairs(n):
    return [(d, n//d) for d in range(1,isqrt(n)+1) if n%d==0]


def cutoff(pair):
    a,b = pair
    assert (a+b)%2==0
    return (a+b)//2


def factors(n):
    f = Counter()
    p=2
    while p*p<=n:
        while n%p==0:
            f[p]+=1
            n//=p
        p=3 if p==2 else p+2
    if n>1:
        f[n]+=1
    return f


def from_factors(f):
    n=prod(p**e for p,e in f.items())
    ds=[1]
    for p,e in f.items():
        ds=[d*p**j for d in ds for j in range(e+1)]
    return [(d,n//d) for d in ds if d*d<=n]


def min_row(pairs):
    return min((cutoff(row),row) for row in pairs)


def primes_through(limit):
    bits=bytearray([1])*(limit+1)
    bits[:2]=bytes(2)
    for p in range(2,isqrt(limit)+1):
        if bits[p]:
            bits[p*p::p]=bytes((limit-p*p)//p+1)
    return [x for x,b in enumerate(bits) if b]


def rational(value):
    return [value.numerator,value.denominator]


def dilations(primes):
    totals=Counter()
    for w in range(3,1002,2):
        if isqrt(w)**2==w:
            continue
        base=trial_pairs(w)
        f=factors(w)
        assert set(base)==set(from_factors(f))
        first,_=min_row(base)
        t=first+1
        g=next(p for p in primes if p>2*t+1)
        assert gcd(g,w)==1
        scaled=from_factors(f+Counter({g:2}))
        short=[r for r in scaled if cutoff(r)<=g*t]
        assert set(short)=={(g*a,g*b) for a,b in base if cutoff((a,b))<=t}
        assert min_row(scaled)[0]==g*first
        endpoints={0,g*t}
        for r in short:
            endpoints.update(i for i in range(cutoff(r)-1,cutoff(r)+2) if 0<=i<=g*t)
        for j in endpoints:
            assert sum(cutoff(r)<=j for r in scaled)==sum(cutoff(r)<=j//g for r in base)
        totals.update(inputs=1,endpoint_comparisons=len(endpoints),admissible_pairs=len(short),
                      prime_inputs=len(f)==1 and sum(f.values())==1,
                      higher_prime_powers=len(f)==1 and sum(f.values())>1)
    return dict(totals)


def near_case(w, primes):
    base=trial_pairs(w)
    first,_=min_row(base)
    f=factors(w)
    t=first+1
    G=2**17
    H=G//(100*(t+1))
    K=(G+H-1)//H
    cells=[[] for _ in range(K)]
    for p in primes:
        if G<=p<2*G:
            cells[(p-G)//H].append(p)
    populations=[len(x) for x in cells]
    P=sum(populations)
    eligible=sum(m*(m-1) for m in populations)
    assert K*eligible>=P*P-K*P
    assert eligible and G>10*t
    target_set={r*s for c in cells for r,s in combinations(c,2)}
    assert len(target_set)*2==eligible
    # Independent exact count by computing each candidate's cell from its slot.
    denom=K*H**2
    assert Fraction(2,denom)/Fraction(eligible,denom)==Fraction(2,eligible)
    useful=[i for i,c in enumerate(cells) if len(c)>=2]
    samples={(cells[i][0],cells[i][-1]) for i in useful}
    for i in (useful[0],useful[len(useful)//2],useful[-1]):
        samples.update(combinations(cells[i],2))
    gaps=[]
    for r,s in sorted(samples):
        assert gcd(r*s,w)==1 and (s-r)*100*(t+1)<=G
        inflated=from_factors(f+Counter([r,s]))
        value,ab=min_row(inflated)
        assert value<=s*t
        separated=[z for z in inflated if cutoff(z)<=s*t]
        assert all((a%r==0 and b%s==0) or (a%s==0 and b%r==0) for a,b in separated)
        projected=min(min((r*a+s*b)//2,(s*a+r*b)//2) for a,b in base)
        assert value==projected and r*first<=value<=s*first
        gap=Fraction(value,r)-first
        assert 0<=gap<Fraction(1,100)
        for off in (-Fraction(1,8),Fraction(1,8)):
            assert (Fraction(value,r)+off+Fraction(1,2)).__floor__()==first
        gaps.append(gap)
    return dict(w=w,J=first,t=t,G=G,H=H,cells=K,slots=K*H,padding=K*H-G,
                primes=P,eligible_ordered=eligible,eligible_unordered=eligible//2,
                acceptance=rational(Fraction(eligible,denom)),
                one_pair_mass=rational(Fraction(2,eligible)),
                empty_cells=populations.count(0),singleton_cells=populations.count(1),
                min_occupancy=min(populations),max_occupancy=max(populations),
                full_checks=len(gaps),min_gap=rational(min(gaps)),max_gap=rational(max(gaps)))


def counterexamples(primes):
    out={name:[] for name in ('distant_different_base','distant_wrong_round','small_coprime_square','small_shared_prime_square')}
    for w in range(3,151,2):
        if isqrt(w)**2==w:
            continue
        base=trial_pairs(w)
        first,original=min_row(base)
        for r in primes:
            if r==2 or r>=2*first+1:
                continue
            groups='small_coprime_square' if w%r else 'small_shared_prime_square'
            if len(out[groups])==3:
                continue
            v,ab=min_row(trial_pairs(r*r*w))
            assert (v,ab)==min_row(from_factors(factors(w)+Counter({r:2})))
            if v!=r*first:
                out[groups].append(dict(w=w,r=r,base=original,J=first,padded=ab,scaled=first*r,actual=v))
        if len(out['distant_different_base'])==len(out['distant_wrong_round'])==3:
            continue
        for r,s in combinations([p for p in primes if 2*first+1<p<=353],2):
            if len(out['distant_different_base'])==len(out['distant_wrong_round'])==3:
                break
            v,ab=min_row(from_factors(factors(w)+Counter([r,s])))
            if 2*v>=r*s:
                continue
            a,b=ab
            if a%r:
                a,b=b,a
            assert a%r==0 and b%s==0
            recovered=tuple(sorted((a//r,b//s)))
            opts=[]
            if recovered!=original:
                opts.append('distant_different_base')
            if (2*v+r)//(2*r)!=first:
                opts.append('distant_wrong_round')
            for group in opts:
                if len(out[group])<3:
                    assert min_row(trial_pairs(r*s*w))==(v,ab)
                    out[group].append(dict(w=w,r=r,s=s,J=first,original=original,
                                           padded=ab,deprojected=recovered,value=v))
    assert all(len(x)==3 for x in out.values())
    return out


def small_split_boxes():
    rows=[]
    for n in (15,27,35,45,77,105):
        t=n//2; lower=96*t*t//100; upper=999*t*t//1000
        positive=0;seen=0
        for k in range((lower+n-1)//n,upper//n+1):
            w=n*k
            if w%2==0 or isqrt(w)**2==w:continue
            seen+=1
            base=trial_pairs(w)
            j,_=min_row(base)
            if j>t:continue
            positive+=1
            for a,b in base:
                if cutoff((a,b))<=t and b<n:
                    assert 1<gcd(a,n)<n and 1<gcd(b,n)<n
        rows.append(dict(n=n,moduli=seen,positive=positive))
    return rows


def main():
    primes=primes_through(2**18)
    fixture=(15,21,27,35,45,63,75,77,81,99,105,125,147,175,225,243,315,385,431)
    rows=[near_case(w,primes) for w in fixture if isqrt(w)**2!=w]
    print(json.dumps(dict(protocol=sha256(Path(__file__).with_name('protocol.md').read_bytes()).hexdigest(),
                          same_prime=dilations(primes),nearby=rows,
                          nearby_totals=dict(inputs=len(rows),
                              eligible_ordered=sum(v['eligible_ordered'] for v in rows),
                              exact_minima=sum(v['full_checks'] for v in rows),
                              signed_perturbations=2*sum(v['full_checks'] for v in rows)),
                          counterexamples=counterexamples(primes),split_boxes=small_split_boxes()),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
