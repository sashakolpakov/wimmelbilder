"""Exact Jacobi-sign words on a powered gcd idempotent shell, without native factors."""
from math import gcd


def jacobi(a,n):
    if n<1 or n%2==0:
        raise ValueError("positive odd denominator required")
    sign=1
    a%=n
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                sign=-sign
        a,n=n,a
        if a%4==3 and n%4==3:
            sign=-sign
        a%=n
    return sign if n==1 else 0


def exponent(n):
    k,m=0,1
    while m<n**3:
        k+=1;m*=4
    return k


def centers(n,g,features):
    if jacobi(g,n)!=-1:
        raise ValueError("public Jacobi-negative tag required")
    result=[]
    for e,s in features:
        if gcd(s,n)!=1:
            raise ValueError("square witness must be a unit")
        t=pow(g,e,n)*s*s%n
        a=pow(1-t,-1,n)
        result.append((a,e%2,jacobi(-a,n)))
    return result


def template(features,bit):
    return tuple(s*(bit if odd else 1) for _,odd,s in features)


def trueword(n,features,x,rng):
    out=[]
    for a,_,_ in features:
        j=jacobi(x-a,n)
        out.append(j if j else 1-2*rng.randrange(2))
    return tuple(out)


def totals(n,k,trim):
    roots=bad=0
    power=2*k
    for x in range(2 if trim else 0,n):
        v=gcd(x*(x-1),n)
        if v==n:
            roots+=1
        else:
            bad+=v**power
    total=roots*n**power+bad
    return roots,bad,total


def correction(n,features,k,trim,rng):
    roots,bad,total=totals(n,k,trim)
    if not roots:
        raise ValueError("deleted-anchor use requires at least two prime bases")
    assert n*n*bad<=total
    if rng.randrange(total)>=n*n*bad:
        return template(features,1-2*rng.randrange(2)),"corrected_corner"
    ticket=rng.randrange(bad)
    for x in range(2 if trim else 0,n):
        v=gcd(x*(x-1),n)
        if v==n:continue
        w=v**(2*k)
        if ticket<w:
            return trueword(n,features,x,rng),"off_shell"
        ticket-=w
    raise AssertionError("off-shell selection failed")


def draw(n,g,feats,trim,rng):
    fs=centers(n,g,feats)
    if rng.randrange(n*n):
        return template(fs,1-2*rng.randrange(2)),"public"
    return correction(n,fs,exponent(n),trim,rng)
