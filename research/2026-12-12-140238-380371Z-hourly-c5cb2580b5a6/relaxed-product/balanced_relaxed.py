"""Balanced rough witnesses in each of three public residue addresses per band."""
from math import gcd, isqrt, lcm, prod
from random import Random
import json
from literal_wide import front, nextprime, prime


def ceildiv(a,b):
    return -(-a//b)


def construct(n,D,ell,a,m,addr,small_primes,power=4):
    k=D*ell
    b=k//a
    L=n.bit_length()
    S=1<<(L**power-1).bit_length()
    R=2*(S*a//(2*b))+1
    period=lcm(2,m)
    A=addr % period
    if A%2==0:
        A+=m
    B=(n*pow(A,-1,period))%period
    coprime_part=R*S
    while (common:=gcd(period,coprime_part))>1:
        coprime_part//=common
    lower=isqrt(4*R*S*n)+1
    j=lower+(S*A+R*B-lower)%period
    while gcd(j,coprime_part)>1:
        j+=period
    rhs=(j-S*A-R*B)//period
    base=A+period*(rhs*pow(S,-1,R)%R)
    gap=j*j-4*R*S*n
    target=isqrt(gap)+1
    first=base+period*R*ceildiv(j+target-2*S*base,2*S*period*R)
    for step in range(1_000_000):
        u=first+step*period*R
        v=(j-S*u)//R
        assert S*u+R*v==j and u%period==A%period and v%period==B%period
        if gcd(u,v)>1 or any(u%p==0 or v%p==0 for p in small_primes):
            continue
        X,Y=b*u,a*v
        if gcd(X,Y)>1:
            continue
        residual=n-u*v
        assert 0<residual and gcd(u*v,n)==1
        assert n<4*u*u<4*n and n<v*v<4*n
        return dict(modulus=m,address=[A%period,B%period],native=[u,v],
                    actuated=[X,Y],signed_residual=-residual,steps=step+1,
                    below_cube_root=(residual**3<n))
    raise RuntimeError("fixture cap")


def main():
    # Two fixed known primes. Their values are used jointly by the grading loop.
    p,q=(1<<255)-19,(1<<256)-(1<<32)-977
    assert prime(p) and prime(q)
    n=p*q
    ps,split=front(n,Random(202612121404))
    assert split is None
    D=prod(ps)
    ds=[1]
    for r in ps:
        ds += [v*r for v in ds]
    small_primes=[i for i in range(2,4097) if prime(i)]
    rows=[]
    for numerator in (83,165,330):
        ell=nextprime(ceildiv(numerator*n,1000*D))
        assert gcd(n*D,ell)==1
        k=D*ell
        bound=isqrt(16*k)//5
        a=max(z for z in ds if z<=bound)
        assert (130*a)**2 >= (100**2)*k
        # The cutoff here is only a reference for grading completed public pairs.
        actual=min(e*f*ell+n*D//(e*f) for e in ds for f in (1,p,q,n))//2
        for m,addr in ((1,1),(31,7),(128,15)):
            row=construct(n,D,ell,a,m,addr,small_primes)
            undercut=actual-sum(row['actuated'])//2
            row.update(ell=ell, mesh_divisor=a,undercut=undercut,
                       undercut_above_tolerance=(undercut>0 and undercut**4>n**3))
            rows.append(row)
    print(json.dumps(dict(n=n,D=D,base_primes=ps,rough_through=4096,rows=rows),
                     indent=2,sort_keys=True))


if __name__=='__main__':
    main()
