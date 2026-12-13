"""Integer controls for disjoint difference columns and their physical products."""
from itertools import combinations
from math import gcd, prod, isqrt
from fractions import Fraction as Q
from random import Random
import json


def factors(n):
    out = []
    d = 2
    while d*d <= n:
        if n%d==0:
            out.append(d)
            while n%d==0:
                n//=d
        d+=1
    return out+([n] if n>1 else [])


def prime_power_base(n):
    """Finite-protocol recognizer. Production complexity uses polynomial-time primality/root tests."""
    if n < 2:
        return None
    # The registered fixtures are small; avoid giving their factors to the sampler.
    def prime(z):
        return z>=2 and all(z%d for d in range(2,isqrt(z)+1))
    if prime(n):
        return n
    for e in range(2,n.bit_length()):
        lo,hi=2,1<<((n.bit_length()+e-1)//e)
        while lo<=hi:
            m=(lo+hi)//2
            t=m**e
            if t==n:
                if prime(m):
                    return m
                break
            if t<n:
                lo=m+1
            else:
                hi=m-1
    return None


def exact_column(n,a,b,rng):
    rem=n
    known=[]
    start=2
    L=n.bit_length()+1
    top=2
    # Common uniform ticket; dyadic interval extended only when necessary.
    ticket=0
    denom=1
    def below(cut):
        nonlocal ticket,denom
        while Q(ticket,denom)<cut<Q(ticket+1,denom):
            ticket=2*ticket+rng.getrandbits(1)
            denom*=2
        return Q(ticket+1,denom)<=cut

    while True:
        for t in range(start,min(top,rem)+1):
            if rem%t==0:
                known.append(t)
                while rem%t==0:
                    rem//=t
            if rem==1:
                break
        last=prime_power_base(rem)
        if last:
            known.append(last)
            rem=1
        if rem==1:
            total=sum(known)
            if not below(Q(total,n)):
                return rng.choice((a,b)),"factor-anchor"
            while True:
                t=rng.randrange(total)
                for r in known:
                    if t<r:
                        break
                    t-=r
                hit=rng.choice((a,b))
                x=(hit+r*rng.randrange(n//r))%n
                if x in (a,b):
                    continue
                ds=[k*(int((x-a)%k==0)-int((x-b)%k==0)) for k in known]
                if rng.randrange(len(known)*sum(t*t for t in ds)) < sum(ds)**2:
                    return x,"off-anchor"
        if not below(min(Q(1),Q(L,top))):
            return rng.choice((a,b)),"clear"
        start=top+1
        top*=2


def recover_even(n, observations):
    code=0
    for parity in observations:
        code=2*code+parity
    z=(code*n+(1<<len(observations))-1)//(1<<len(observations))
    assert z%2==0 and z*z%n==1 and 1<gcd(z-1,n)<n
    return z


def grades(n, sites):
    primes=factors(n)
    assert all(p>=sites for p in primes)
    s=sum(primes)
    rows=[]
    for a in range(0,sites,2):
        f=[int(x==a)-int(x==a+1) for x in range(n)]
        col=[n*v for v in f]
        for p in primes:
            counts=[sum(f[t::p]) for t in range(p)]
            col=[z-p*counts[x%p] for x,z in enumerate(col)]
        assert sum(z*z for z in col)==2*n*(n-s)
        assert col[a]==n-s and col[a+1]==-(n-s)
        if a==0:
            total_accept=Q(0)
            for x,z in enumerate(col):
                if x<2:
                    continue
                ds=[p*((x%p==0)-(x%p==1)) for p in primes]
                squares=sum(v*v for v in ds)
                if squares:
                    proposal=Q(squares,2*n*s)
                    accepted=proposal*Q(sum(ds)**2,len(primes)*squares)
                    total_accept+=accepted
                    assert accepted==Q(z*z,2*n*s*len(primes))
                else:
                    assert z==0
            assert total_accept==Q(n-s,n*len(primes))
        rows.append(col)
    for k in range(2,len(rows)+1):
        table=[prod(row[x] for row in rows[:k]) for x in range(n)]
        ek=sum(prod(c) for c in combinations(primes,k))
        from math import factorial
        assert sum(z*z for z in table)==n*factorial(k)*ek*2**k
        for x,z in enumerate(table):
            if z:
                assert x>=2*k
                assert any(1<gcd(x-a,n)<n for a in range(2*k))
        if k==2 and len(primes)==2 and prod(primes)==n:
            support={x for x,z in enumerate(table) if z}
            assert len(support)==8 and all(abs(table[x])==n for x in support)
            words=[]
            for x in support:
                e=x*(x-1)*(7-2*x)*pow(6,-1,n)%n
                w=(2*e-1)%n
                parities=[(w%2)^(((1<<j)*w%n)%2) for j in range(1,n.bit_length()+1)]
                words.append(w)
                assert recover_even(n,parities)==(w if w%2==0 else n-w)
            assert len(set(words))==2
            assert all(words.count(t)==4 for t in set(words))


def check_intervals(p,q,h):
    n=p*q
    tally=[0]*6
    I=range(h)
    J=range(h,2*h)
    def column(x,T):
        return n*(x in T)-p*int(x%p in T)-q*int(x%q in T)+h
    for x in range(n):
        rp=x%p
        rq=x%q
        if x<2*h: cat=0
        elif (rp in I and rq in I) or (rp in J and rq in J): cat=1
        elif (rp in I and rq in J) or (rp in J and rq in I): cat=2
        elif rp<2*h: cat=3
        elif rq<2*h:cat=4
        else: cat=5
        tally[cat]+=(column(x,I)*column(x,J))**2
    expected=[2*h**3*(n-p-q+h)**2,2*h**3*(h-1)*(p+q-h)**2,
              2*h*h*(p-h)**2*(q-h)**2,2*h**3*(q-2*h)*(p-h)**2,
              2*h**3*(p-2*h)*(q-h)**2,(p-2*h)*(q-2*h)*h**4]
    assert tally==expected
    tot=sum(tally)
    assert Q(tally[0],tot)>=Q(h,h+8) and Q(tally[2],tot)>=Q(1,32*h)


basic=(35,55,77,91,143,187,221,323,437,899,1147,1763,2021)
three=(7*11*13,7*13*17,11*13*17)
repeat=(5*5*7,5*7*7,7*7*11*13,11*11,13*13)
for n in basic+three+repeat:
    grades(n,6 if min(factors(n))>=7 else 4)
interval_inputs=[(p,q,h) for p,q in ((5,7),(11,13),(17,23),(31,47),(67,71)) for h in range(1,p//4+1)]
for args in interval_inputs:
    check_intervals(*args)
rng=Random(20261213)
ops=[]
for n in (35,385,1225,1009*1013):
    counts={}
    for _ in range(512):
        x,path=exact_column(n,0,1,rng)
        assert x in (0,1) or 1<gcd(n,x)<n or 1<gcd(n,x-1)<n
        counts[path]=counts.get(path,0)+1
    ops.append(dict(n=n,counts=counts))
print(json.dumps(dict(native_moduli=len(basic+three+repeat),graded_sites=sum(basic+three+repeat),
        interval_cases=len(interval_inputs),interval_sites=sum(a*b for a,b,h in interval_inputs),
        replay=ops),indent=2,sort_keys=True))
