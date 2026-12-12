"""Exact localized physical marks. Precondition: the supplied pad preserves p and is coprime to n."""
from bisect import bisect_right
from math import gcd, isqrt
from random import SystemRandom


def least_factor_trial(n):
    for d in range(5, isqrt(n)+1):
        if n % d == 0:
            return d
    raise ValueError("expected a composite input")


def draw(n,m,t,k,center,cuts,*,rng=None,least_factor=least_factor_trial):
    """Return actual A mod t, full independently dithered B, sharp B bin, and audit labels."""
    if n<25 or gcd(n,6)!=1 or gcd(n,m)!=1 or t<1 or m%t or k<1:
        raise ValueError("invalid parameters")
    cuts=tuple(cuts)
    if cuts!=tuple(sorted(set(cuts))) or any(not 0<c<m for c in cuts):
        raise ValueError("cuts must be increasing internal residues")
    rng=rng or SystemRandom()
    width=(2*m+t*isqrt(n)-1)//(t*isqrt(n))
    first=[rng.randrange(t) for _ in range(k)]
    output_first=(center+sum(first))%t
    p=None
    exceptional=False
    if rng.getrandbits(k)==0:
        p=least_factor(n)
        q=n//p
        length=q*t*width
        rem=length%m
        exceptional=rng.randrange(length**k)<(2*rem)**k
    if not exceptional:
        noisy=rng.randrange(m)
        span=k*(n*t-1)
        if not cuts or all((noisy-cut)%m>span for cut in (0,*cuts)):
            return output_first,noisy,bisect_right(cuts,noisy),"clear"
        if p is None:
            p=least_factor(n)
    q=n//p
    s=(p-1)//2
    w=rng.randrange(s-1)-rng.randrange(s)
    step=q*t
    length=step*width
    complete=length-length%m
    shifts=[rng.randrange(p) for _ in range(k)]
    offset=q*(center+sum(first)-2*w)+step*sum(shifts)
    if exceptional:
        coordinates=[rng.randrange(complete,length) for _ in range(k)]
        noisy=(offset+sum(coordinates))%m
        branch="all_residual"
    else:
        # Flags have their original independent law conditioned on at least one full circuit.
        while True:
            full=[rng.randrange(length)<complete for _ in range(k)]
            if any(full):
                break
        pivot=full.index(True)
        coordinates=[0]*k
        for j,is_full in enumerate(full):
            if j!=pivot:
                lo,hi=(0,complete) if is_full else (complete,length)
                coordinates[j]=rng.randrange(lo,hi)
        residue=(noisy-offset-sum(coordinates))%m
        coordinates[pivot]=residue+m*rng.randrange(complete//m)
        branch="boundary"
    physical=(noisy-sum(step*j+c%step for j,c in zip(shifts,coordinates)))%m
    return output_first,noisy,bisect_right(cuts,physical),branch


def jacobi(a,n):
    if n<=0 or n%2==0:
        raise ValueError("expected a positive odd modulus")
    sign=1
    a%=n
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):
                sign=-sign
        if a%4==3 and n%4==3:
            sign=-sign
        a,n=n%a,a
    return sign if n==1 else 0


def comb(n,T,radius,*,rng=None,jacobi_sign=False):
    """Output offset, first tooth gcd, optional first Jacobi tag, full second tooth."""
    if gcd(n,T)!=1 or radius<0:
        raise ValueError("invalid comb")
    if jacobi_sign and not (T%4==1 and T%n==1):
        raise ValueError("unverified Jacobi-preserving period")
    rng=rng or SystemRandom()
    second=rng.randrange(T)
    offset=rng.randrange(-radius,radius+1)
    return offset,gcd(second,T),jacobi(second,T) if jacobi_sign else None,second
