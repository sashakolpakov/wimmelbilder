from math import gcd,comb

def jacobi(a,n):
    sign=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): sign=-sign
        a,n=n,a
        if a%4==n%4==3: sign=-sign
        a%=n
    return sign if n==1 else 0

def phi(n):
    return sum(gcd(x,n)==1 for x in range(n))

checks=0
for n in (9,15,21,35,45,75,81,105):
    kval=8
    ds=[d for d in range(1,n+1) if n%d==0]
    phis={d:phi(d) for d in ds}
    for u in range(1,n):
        if gcd(u,n)>1:continue
        U=[j for j in range(1,(n+1)//2) if 2*(u*j%n)>n]
        counts={d:sum(j%d==0 for j in U) for d in ds}
        target=sum(phis[d]*jacobi(u%d,d) for d in ds)
        result=jacobi(u,n)*sum((-2)**a*sum(phis[d]*comb(counts[d],a) for d in ds)
                              for a in range(kval))
        assert (target-result)%(1<<kval)==0
        for d in ds:
            m=n//d
            assert counts[d]==sum(2*(u*j%m)>m for j in range(1,(m+1)//2))
        checks+=1
print(checks,"exact full precision product divisor checks")
