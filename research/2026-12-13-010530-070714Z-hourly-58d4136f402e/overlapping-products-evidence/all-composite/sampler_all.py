"""All-odd-composite finite extension; public proposal is the frozen base code."""
from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from sampler import Interval, PublicProfile, Ticket, coin


def is_prime(n):
    assert n < 2**64
    if n < 2:
        return False
    for p in [2,3,5,7,11,13,17,19,23,29,31,37]:
        if n%p == 0:
            return n == p
    d,s=n-1,0
    while d%2==0:
        d//=2;s+=1
    for a in [2,325,9375,28178,450775,9780504,1795265022]:
        a%=n
        if not a:
            continue
        x=pow(a,d,n)
        if x in (1,n-1):
            continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:
                break
        else:
            return False
    return True


def iroot(n,e):
    lo,hi=1,(1<<((n.bit_length()+e-1)//e))+1
    while hi-lo>1:
        m=(lo+hi)//2
        if m**e<=n:lo=m
        else:hi=m
    return lo


class FullSearch:
    def __init__(self,n):
        assert n%2 and 1<n<2**64
        self.n,self.remaining,self.next,self.examined=n,n,2,1
        self.factors={};self.reason=None
        self.check_complete()

    def check_complete(self):
        m=self.remaining
        if m==1:
            self.reason=self.reason or 'stripped-to-one';return True
        if is_prime(m):
            self.factors[m]=self.factors.get(m,0)+1
            self.remaining=1;self.reason='prime-remainder';return True
        for e in range(2,m.bit_length()+1):
            r=iroot(m,e)
            if r**e==m and is_prime(r):
                self.factors[r]=self.factors.get(r,0)+e
                self.remaining=1;self.reason='prime-power-remainder';return True
        return False

    def through(self,R):
        if self.remaining==1:return True
        for d in range(self.next,R+1):
            self.examined=d
            if self.remaining%d==0:
                e=0
                while self.remaining%d==0:
                    self.remaining//=d;e+=1
                self.factors[d]=self.factors.get(d,0)+e
                if self.check_complete():return True
        self.next=R+1
        return self.check_complete()


def projected_numerator(I,x,primes):
    return I.n*int(I.has(x))-sum(p*I.row_count(x,p) for p in primes)+(len(primes)-1)*I.length


class FullTerminal:
    def __init__(self,profile,factors):
        assert prod(p**e for p,e in factors.items())==profile.n
        self.profile=profile;self.weights=[];self.signs=[];self.cdf=[];self.total=0
        primes=sorted(factors)
        for x in range(profile.n):
            f=projected_numerator(profile.I,x,primes)
            g=projected_numerator(profile.J,x,primes)
            z=f*g;w=z*z
            self.total+=w;self.weights.append(w);self.signs.append((z>0)-(z<0));self.cdf.append(self.total)

    def draw(self,rng,last_R=None):
        if not self.total:return None,0
        attempts=0
        while True:
            attempts+=1
            x=bisect_right(self.cdf,rng.randrange(self.total))
            if last_R is None or coin(rng,1-self.profile.lower(x,last_R)/F(self.weights[x],self.total)):
                return x,attempts


def sample_all(n,I,J,rng,cache=None):
    profile=PublicProfile(n,I,J)
    search=FullSearch(n)
    R=2
    while R<4*profile.k0:R*=2
    complete=search.through(R)
    last_R=None;q_attempts=0
    if not complete:
        x,q_attempts=profile.draw_q(rng);ticket=Ticket(rng)
        while True:
            if ticket.below(profile.lower(x,R)/profile.q(x)):
                b=profile.b_num(x)
                return {'x':x,'sign':(b>0)-(b<0),'branch':'clear','R':R,
                        'known_primes':sorted(search.factors),'unresolved':search.remaining,
                        'trial':search.examined,'q_attempts':q_attempts,
                        'residual_attempts':0,'completion':None,'ticket_bits':ticket.bits}
            last_R=R;R*=2
            if search.through(R):break
    if cache is None:cache={}
    key=(I,J,tuple(sorted(search.factors.items())))
    if key not in cache:cache[key]=FullTerminal(profile,search.factors)
    terminal=cache[key];x,attempts=terminal.draw(rng,last_R)
    return {'x':x,'sign':0 if x is None else terminal.signs[x],
            'branch':'zero' if x is None else ('direct' if last_R is None else 'residual'),
            'R':R,'known_primes':sorted(search.factors),'unresolved':search.remaining,
            'trial':search.examined,'q_attempts':q_attempts,'residual_attempts':attempts,
            'completion':search.reason,'ticket_bits':0 if last_R is None else ticket.bits}
