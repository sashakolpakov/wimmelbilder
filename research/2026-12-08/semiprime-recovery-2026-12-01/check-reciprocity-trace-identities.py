from functools import lru_cache
from math import gcd, comb, isqrt

def factor(n):
    f={}
    p=2
    while p*p<=n:
        while n%p==0:
            f[p]=f.get(p,0)+1;n//=p
        p+=1
    if n>1:f[n]=f.get(n,0)+1
    return f

def jacobi_unit(a, odd):
    r=1
    for p,e in factor(odd).items():
        v=pow(a%p,(p-1)//2,p)
        r*=(-1 if v==p-1 else v)**e
    return r

def mobius(n):
    f=factor(n)
    return 0 if any(e>1 for e in f.values()) else (-1)**len(f)

def chi(n,u):
    if gcd(n,4*u)>1:return 0
    return jacobi_unit(u,n)

def phi(n):
    r=n
    for p in factor(n):r=r//p*(p-1)
    return r

def quot_buckets(x, start=1):
    i=start
    while i<=x:
        q=x//i;j=x//q
        yield i,j,q
        i=j+1

all_bits=0
subs=0
for N in [9,15,45,63,81,105,225]:
    for u in range(1, N):
        if gcd(u,N)!=1:continue
        D=[d for d in range(1,N+1) if N%d==0]
        S=sum(phi(d)*chi(d,u) for d in D)
        c8=S*pow(N,-1,8)%8
        expected=sum((e+1)//2 for p,e in factor(N).items()
                     if p%4==3 and chi(p,u)==-1)
        assert c8==(1+4*expected)%8
        L=G=0
        for a in range(1,(N+1)//2):
            upper=(2*u*a//N)-2*(u*a//N)
            L+=upper
            G+=upper*gcd(a,N)
        assert S%8==chi(N,u)*(N-2*G+4*comb(L,2))%8
        all_bits+=1
        if subs>=7 and u>4:continue
        f0=[0];f1=[0]
        for n in range(1,N+1):
            s=chi(n,u)
            f0.append(f0[-1]+s);f1.append(f1[-1]+n*s)
        Y=max(1,isqrt(N))
        small=[0];hs=[0]
        for x in range(1,Y+1):
            small.append(small[-1]+mobius(x)*chi(x,u))
            hs.append(sum(a*chi(a,u)*(x//a) for a in range(1,x+1)))
        @lru_cache(None)
        def M(x):
            if x<=Y:return small[x]
            return 1-sum((f0[j]-f0[i-1])*M(q) for i,j,q in quot_buckets(x,2))
        def H(x):
            if x<=Y:return hs[x]
            return sum(q*(f1[j]-f1[i-1]) for i,j,q in quot_buckets(x))
        def C(x):
            return sum((M(j)-M(i-1))*H(q) for i,j,q in quot_buckets(x))
        assert C(N)-C(N-1)==S
        subs+=1
print("checked",all_bits,"local/floor dyadic cases and",subs,"summatory recurrence cases")
