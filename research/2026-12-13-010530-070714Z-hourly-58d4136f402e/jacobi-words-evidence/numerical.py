"""Numerical observations of one shared label: CRT from the complete local defect record."""
from math import gcd
from defects import components
from word import jacobi


def join(resi):
    x,m=0,1
    for a,d in resi:
        if d>1:
            x+=m*((a-x)*pow(m,-1,d)%d);m*=d
    return x


def collapsed(n,bad,functions):
    shadow=n
    for p,e,x in bad:shadow//=p**e
    result=[]
    for f in functions:
        c=f(0,n)
        if c%n!=f(1,n)%n:raise ValueError("distinct anchor values")
        result.append(join([(c,shadow)]+[(f(x,p**e),p**e) for p,e,x in bad]))
    return tuple(result)


def reciprocal(n,a,bad):
    shadow=n;c=a*(a-1);rows=[];D=1
    for p,e,x in bad:
        d=p**e;shadow//=d;y=x-a
        rows.append(((y+c*pow(y,-1,d))%d if y%p else 0,d))
        D*=d//gcd(x*(x-1),d)
    return join([(1-2*a,shadow)]+rows),D


def public_reciprocal(n,a,x):
    y=x-a;c=a*(a-1)
    g=gcd(n,y)
    while True:
        h=gcd(n,g*g)
        if h==g:break
        g=h
    other=n//g
    return join([(0,g),((y+c*pow(y,-1,other))%other if other>1 else 0,other)])


def ramanujan_components(n,rng):
    from defects import activated_primes
    bad=[];gate=gcd(n,rng.randrange(n))
    for p in activated_primes(gate):
        if n%(p*p)==0:raise ValueError("requires squarefree n")
        if rng.randrange(2*p-3)<p-2:
            bad.append((p,1,2+rng.randrange(p-2)))
    return bad,gate


def draw(n,a,functions,k,rng,geometry="gcd",mode="collapsed"):
    if geometry=="gcd":bad,_=components(n,k,rng)
    elif geometry=="ramanujan":bad,_=ramanujan_components(n,rng)
    else:raise ValueError("unknown geometry")
    if mode=="collapsed":return collapsed(n,bad,functions)
    if mode=="reciprocal":
        if jacobi(a*(a-1),n)!=-1:raise ValueError("requires a negative tag")
        num,D=reciprocal(n,a,bad)
        return num,D,1-2*rng.randrange(2)
    raise ValueError("unknown observation")
