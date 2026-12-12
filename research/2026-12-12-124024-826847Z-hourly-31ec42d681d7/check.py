"""Exact rectangle contractor and finite Fourier controls. Python 3.9+."""
import cmath
import json
from collections import Counter
from math import gcd,isqrt,pi,prod


def divided(I,g):
    l,r=I
    return (-(-l//g),r//g)


def residue_tails(I,q):
    l,r=I
    whole,extra=divmod(max(0,r-l+1),q)
    start=l%q
    stop=start+extra
    parts=[(start,min(q,stop))]
    if stop>q:
        parts.append((0,stop-q))
    return whole,extra,parts


def equal_residue_pairs(I,K,q):
    a,b,C=residue_tails(I,q)
    d,e,D=residue_tails(K,q)
    tail=sum(max(0,min(r,v)-max(l,u)) for l,r in C for u,v in D)
    return q*a*d+a*e+d*b+tail


def both(I,K,A,B):
    g=min(A,B)
    I,K=divided(I,g),divided(K,g)
    if B>A:
        K=(-K[1],-K[0])
    return equal_residue_pairs(I,K,max(A,B)//g)


def hits(I,K,p,e):
    powers=[p**a for a in range(e+1)]
    total=both(I,K,powers[e],1)
    for a in range(e):
        total+=both(I,K,powers[a],powers[e-a])-both(I,K,powers[a+1],powers[e-a])
    return total


def ephase(s,x,d):
    return cmath.exp(2j*pi*((s*x)%d)/d)


def points(I):
    return range(I[0],I[1]+1)


def tau_small(n):
    factors=Counter()
    a=2
    while a*a<=n:
        while n%a==0:
            factors[a]+=1
            n//=a
        a+=1
    if n>1:
        factors[n]+=1
    return factors


def finite():
    data=Counter()
    intervals=[(-11,-3),(-5,5),(0,0),(2,13),(7,25)]
    for p in (3,5,7):
        for e in (1,2,3):
            P=p**e
            for I in intervals:
                for K in intervals:
                    direct=sum((i*i-k*k)%P==0 for i in points(I) for k in points(K))
                    assert direct==hits(I,K,p,e)
                    data['exact_rectangles']+=1
    worst=0.0
    for p,e in [(3,1),(3,2),(5,2),(3,3)]:
        P=p**e
        for I,K in [((-5,5),(-5,5)),((2,13),(-11,-3)),((-5,5),(7,25))]:
            for a,b in [(0,1),(1,2*P),(2,17),(1,23)]:
                actual=sum(sum((-1 if i%2 else 1)*ephase(i*i,a*P+r*b,b*P) for i in points(I))*
                           sum((-1 if k%2 else 1)*ephase(k*k,a*P+r*b,b*P) for k in points(K)).conjugate()
                           for r in range(P))/P
                projected=sum((-1 if (i-k)%2 else 1)*ephase(i*i-k*k,a,b)
                              for i in points(I) for k in points(K) if (i*i-k*k)%P==0)
                worst=max(worst,abs(actual-projected))
                if a==1 and b==2*P:
                    assert abs(actual-hits(I,K,p,e))<1e-10
                data['grid_packets']+=1
    assert worst<1e-10
    other_error=0.0
    for m in (45,63,75,99,189,225,315,675,1125):
        e=tau_small(m)[3]
        P=3**e
        R=m//P
        for j in range(isqrt(m-1)+1,isqrt((3*m-1)//2)+1):
            delta=j*j-m
            I,K=(isqrt(m-1)+1,j),(1,isqrt(delta))
            for n in [1]+[x for x in range(2,isqrt(m)+1) if m%(x*x)==0 and gcd(x,P)==1]:
                def keep(i,k):
                    return n==1 or i%n or k%n
                freqs=Counter(i*i-k*k for i in points(I) for k in points(K)
                              if keep(i,k) and (i*i-k*k)%P==0)
                truth=(-1 if m%2 else 1)*freqs[m]
                variance=sum(c*c for d,c in freqs.items() if d!=m)
                nh=hits(I,K,3,e)
                if n>1:
                    nh-=hits(divided(I,n),divided(K,n),3,e)
                assert nh==sum(freqs.values())
                phases=[]
                for t in range(R):
                    value=sum(sum((-1 if (i-k)%2 else 1)*ephase(i*i-k*k,t+r*R,m)
                                  for i in points(I) for k in points(K) if keep(i,k))
                              for r in range(P))/P
                    phases.append(value)
                mean=sum(phases)/R
                cv=sum(abs(x-mean)**2 for x in phases)/R
                rv=sum((x.real-mean.real)**2 for x in phases)/R
                other_error=max(other_error,abs(mean-truth),abs(cv-variance),max(0,variance/2-rv))
                assert other_error<1e-7
                data['grid_moments']+=1
                data['temporal_grid_sites']+=m
                if n>1:
                    data['scaled_baseline_cases']+=1
    return dict(data),worst,other_error


def large(b):
    n=(1009*1013)**b
    k,M=0,1
    fact=Counter()
    while True:
        a,c=2**(k+1)+1,2**(k+1)+3
        U=M*(a*c)**2
        if U**4>n:
            break
        k+=1
        M=U
        for x in (a,a,c,c):
            fact.update(tau_small(x))
    assert gcd(M,n)==1
    S=1
    while 3**S<3*n:
        S+=2
    P=3**S
    w=n*n*P*M
    fact[3]+=S
    fact[1009]+=2*b
    fact[1013]+=2*b
    assert prod(q**a for q,a in fact.items())==w
    tau=prod(a+1 for a in fact.values())
    den=4**(k-1)
    j=isqrt(w*(den+1)//den)
    I=(isqrt(w-1)+1,j)
    K=(1,isqrt(j*j-w))
    all_count=hits(I,K,3,S)
    residual=all_count-hits(divided(I,n),divided(K,n),3,S)
    lower=(K[1]-K[1]//n)*((I[1]-I[0]+1)//P)
    assert tau<lower<=residual<=all_count
    return dict(b=b,n_bits=n.bit_length(),w_bits=w.bit_length(),P_bits=P.bit_length(),k=k,S=S,
                exact_residual_count=str(residual),certified_variance_lower_bits=(lower-tau).bit_length(),
                discarded_pairs=str(all_count-residual))


if __name__=='__main__':
    counts,grid,moments=finite()
    # The two maxima are floating-point controls, not error certificates.
    print(json.dumps(dict(counts=counts,maximum_grid_discrepancy=format(grid,".3g"),
                          maximum_moment_discrepancy=format(moments,".3g"),grid_absolute_discrepancy_below_1e_minus_10=grid<1e-10,
                          moment_absolute_discrepancy_below_1e_minus_7=moments<1e-7,
                          large=[large(b) for b in (10,20,40,80)]),sort_keys=True,indent=2))
