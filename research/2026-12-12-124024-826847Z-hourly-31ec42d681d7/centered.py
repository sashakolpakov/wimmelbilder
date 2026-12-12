"""Supplement on centered quadrature, with FLINT only to certify example primes."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
import json
from flint import fmpz
from check import divided, ephase, points, tau_small


def floors(num,mod,a,b):
    answer=0
    while True:
        top,a=divmod(a,mod)
        start,b=divmod(b,mod)
        answer+=top*num*(num-1)//2+start*num
        h=a*num+b
        if h<mod:
            return answer
        num,b=divmod(h,mod)
        mod,a=a,mod


def general(I,K,A,B):
    g=gcd(A,B)
    l,r=divided(I,g)
    bot,top=divided(K,g)
    if r<l or top<bot:
        return 0
    a,b=A//g,B//g
    q=a*b
    c=1 if b==1 else 1+a*((-2*pow(a,-1,b))%b)
    def upper(t):
        return floors(r-l+1,q,-c,t-c*l)
    return upper(top)-upper(bot-1)


def exclude(I,K,p,e,n):
    def term(A,B):
        return (general(I,K,A,B)-general(I,K,A*n,B)-general(I,K,A,B*n)
                +general(I,K,A*n,B*n))
    count=term(p**e,1)
    for a in range(e):
        count+=term(p**a,p**(e-a))-term(p**(a+1),p**(e-a))
    return count


def large(k):
    b=1
    n=1009*1013
    while n.bit_length()-1<4*k*(32*k+50):
        n*=1009*1013
        b+=1
    assert n.bit_length()-1<4*(k+1)*(32*(k+1)+50)
    t=8*k+10
    B=3**t
    x=4*B
    primes=[]
    for i in range(1,k+1):
        x=isqrt(B*x)
        p=x
        while not fmpz(p).is_prime():
            p-=1
        # True centers are <2 above x, and p> B; bound |-log ratio| by gap / B.
        assert (x-p+2)*64*k*2**k<=B
        primes.append(p)
    for i,p in enumerate(primes):
        tail=primes[i+1:]
        assert p*B**len(tail)>B*prod(tail)
    assert all(gcd(p,n*3)==1 for p in primes) and prod(primes)<4*B**k
    S=1
    while 3**S<3*n:
        S+=2
    exponent=S+t*k
    P=3**exponent
    w=n*P*prod(primes)
    assert 27*w>P**2 and w<=4*P**2
    den=4**(k-1)
    j=isqrt(w*(den+1)//den)
    g=3**((exponent+1)//2)
    lo,hi=divided((isqrt(w-1)+1,j),g)
    X=hi-lo+1
    Y=isqrt(j*j-w)//g
    lower=Y*(X-2*((X+n-1)//n))-(b+1)**2*(exponent+1)*2**k
    assert lower>0 and P<=g*g<=3*P
    return dict(k=k,b=b,native_bits=n.bit_length(),grid_bits=P.bit_length(),
                modulus_bits=w.bit_length(),complex_variance_lower_bits=lower.bit_length())


def run():
    intervals=[(-11,-3),(-5,5),(0,0),(2,13),(7,25)]
    rect=0
    for p,e in [(3,1),(3,2),(5,2),(3,3)]:
        P=p**e
        for n in (5,7,11,15,35):
            if gcd(n,p)>1:
                continue
            for I in intervals:
                for K in intervals:
                    count=sum(1 for i in points(I) for z in points(K)
                              if (i*i-z*z)%P==0 and (i-z)%n and (i+z)%n)
                    assert count==exclude(I,K,p,e,n)
                    rect+=1
    tests=0
    max_err=0.0
    for m in (45,63,75,99,189,225,315,675,1125):
        P=3**tau_small(m)[3]
        for j in range(isqrt(m-1)+1,isqrt((3*m-1)//2)+1):
            delta=j*j-m
            I=range(isqrt(m-1)+1,j+1)
            K=range(1,isqrt(delta)+1)
            L=delta//P+1
            for n in [1]+[x for x in range(2,isqrt(m)+1) if m%(x*x)==0 and gcd(x,P)==1]:
                freqs=Counter(i*i-z*z for i in I for z in K if n==1 or i%n or z%n)
                # Literal L groups of P consecutive-in-frequency shifts, including the demodulator.
                actual=sum(ephase(-m,b,P*L)*sum(
                        sum((-1 if s%2 else 1)*v*ephase(s,b+r*L,P*L) for s,v in freqs.items())
                        for r in range(P))/P for b in range(L))/L
                max_err=max(max_err,abs(actual+freqs[m]))
                tests+=1
    assert max_err<1e-9
    print(json.dumps(dict(small_lattice_cases=rect,centered_grid_cases=tests,
                          maximum_floating_discrepancy=format(max_err,'.3g'),
                          single_modulus_pads=[large(k) for k in (3,4,6)]),indent=2,sort_keys=True))


if __name__=='__main__':
    run()
