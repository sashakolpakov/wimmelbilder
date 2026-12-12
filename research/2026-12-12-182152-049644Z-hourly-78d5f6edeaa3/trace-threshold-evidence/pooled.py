"""Certified high-hit threshold test. The numeric cap fails closed."""
from math import comb,gcd,isqrt,prod
from flint import fmpz,fmpz_mat,fmpz_poly


def chi(x,ell):
    v=pow(x%ell,(ell-1)//2,ell)
    return -1 if v==ell-1 else v


def congruences(n,arms,coordinates):
    x,P=0,1
    for ell,c in zip(arms,coordinates,strict=True):
        if ell%4!=3 or gcd(n,ell)!=1:
            raise ValueError("expected distinct coprime primes equal to three modulo four")
        epsilon=-chi(n,ell)
        d=epsilon*n%ell
        if chi(c*c-4*d,ell)!=1:
            raise ValueError("coordinate has empty fiber")
        x+=P*((((c*c-2*epsilon*n)-x)*pow(P,-1,ell))%ell)
        P*=ell
    return x,P


def root_cover(n,x,P,B):
    """All H<=n² with gcd(H-x,P)>=B; extras are allowed before grading."""
    width=n*n
    shift=(-x+P//2)%P-P//2
    for dim in (2,3,4,6,8,12,16):
        for mult in sorted({max(1,dim*B.bit_length()//P.bit_length()),
                            max(1,(dim*B.bit_length()//P.bit_length())-1)}):
            matrix=[]
            for i in range(dim):
                scale=P**max(mult-i,0)
                coeff=[scale*comb(i,j)*shift**(i-j)*width**j for j in range(i+1)]
                matrix.append(coeff+[0]*(dim-i-1))
            short=fmpz_mat(matrix).lll(delta=.99,eta=.51)
            for row in range(min(3,dim)):
                scaled=[int(short[row,col]) for col in range(dim)]
                height=sum(map(abs,scaled))
                if not 0<height<B**mult:
                    continue
                poly=[]
                for j,val in enumerate(scaled):
                    coefficient,rem=divmod(val,width**j)
                    assert rem==0
                    poly.append(coefficient)
                roots=sorted(int(h) for h,_ in fmpz_poly(poly).roots() if 0<=h<=width)
                return roots,dict(dimension=dim,multiplicity=mult,
                                  norm_bits=height.bit_length(),threshold_power_bits=(B**mult).bit_length())
    raise RuntimeError("no certified polynomial within numerical dimension cap")


def threshold(n,arms,coordinates,r,semiprime=False):
    x,P=congruences(n,arms,coordinates)
    protected=min(arms)**r
    roots,cert=root_cover(n,x,P,protected)
    candidates=set()
    for H in roots:
        if H<2*n:
            continue
        s=isqrt(H+2*n); v=isqrt(H-2*n)
        if s*s!=H+2*n or v*v!=H-2*n or (s-v)%2:
            continue
        a,b=(s-v)//2,(s+v)//2
        if not (1<a<=b and a*b==n):
            continue
        # The least prime necessarily lies on the side <= sqrt(n).
        if not fmpz(a).is_prime():
            continue
        hits=sum((a-chi(n,ell)*b+c)%ell==0 for ell,c in zip(arms,coordinates,strict=True))
        if hits>=r:
            candidates.add((a,hits))
    choices=sorted(candidates)
    trial=0
    if not choices:
        canonical=False
    elif semiprime:
        canonical=True
    else:
        # A hit here is already a verified proper divisor (even when not least).
        bound=choices[0][0]
        least=next(d for d in range(2,bound+1) if n%d==0)
        trial=least-1
        canonical=least==bound
    return dict(existential=bool(choices),canonical=canonical,prime_hits=choices,canonical_trial=trial,
                root_count=len(roots),polynomial_roots=roots,certificate=cert,modulus_bits=P.bit_length())
