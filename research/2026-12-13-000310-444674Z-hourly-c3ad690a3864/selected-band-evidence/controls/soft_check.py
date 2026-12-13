"""Paid public soft-log diagonal band, with a rigorous uniform approximation bound."""
from fractions import Fraction as F
from math import comb,gcd
import json
from flint import arb,ctx

ctx.prec=256
P=664613997892457936451903530140184963
Q=996920996838686904677855295210326351
N=P*Q
BITS=12


def ar(x):
    return arb(x.numerator)/x.denominator if isinstance(x,F) else arb(x)


def diagonal_t_power(j,r):
    return F(sum(comb(j,l)*(-8)**(j-l)*comb(2*l,l+r)**2
                 for l in range(abs(r),j+1)),9**j)


def diagonal_polynomial(M,constant):
    return [((constant if r==0 else F(0))+
             sum((F((-1)**(j+1),2*j)*diagonal_t_power(j,r)
                  for j in range(max(1,r),M+1)),F(0))) for r in range(M+1)]


def literal_diagonal(M):
    t={(0,0):F(-4,9)}
    for r in (-1,1):
        t[r,0]=t[0,r]=F(2,9)
        for s in (-1,1): t[r,s]=F(1,9)
    power={(0,0):F(1)}
    accum={}
    for j in range(1,M+1):
        next_power={}
        for (u,v),a in power.items():
            for (r,s),b in t.items():
                next_power[u+r,v+s]=next_power.get((u+r,v+s),F(0))+a*b
        power=next_power
        for uv,a in power.items():
            accum[uv]=accum.get(uv,F(0))+F((-1)**(j+1),2*j)*a
    return [accum.get((r,r),F(0)) for r in range(M+1)]


def public_band(n,bits):
    M=1
    rem=lambda m:F(9,2*(m+1))*F(8,9)**(m+1)
    while rem(M)>F(1,2**(bits+3)): M+=1
    for d in range(2,4*M+1):
        g=gcd(n,d)
        if 1<g<n: return {"factor":g}
    scale=2**(bits+12)
    exact_constant=arb(9).log()/2
    lower=int((exact_constant*scale).floor().unique_fmpz())
    constant=F(lower,scale)
    assert 0<exact_constant-ar(constant)<arb(1)/scale
    eps=rem(M)+F(1,scale)
    diagonal=diagonal_polynomial(M,constant)
    sharp=sum((c*c for c in diagonal),F(0))
    triangular=sum(((c*(1-F(abs(2*r-M),2*(M+1))))**2
                    for r,c in enumerate(diagonal)),F(0))
    energy_error=eps*(3+eps)
    assert energy_error<F(1,2**bits)
    return {"degree":M,"frequency_cutoff":2*M,"constant":constant,
            "sup_error":eps,"energy_error":energy_error,
            "sharp":sharp,"triangular":triangular,"diagonal":diagonal}


def main():
    literal_checks=0
    for M in (1,2,3,5):
        actual=diagonal_polynomial(M,F(0))
        expected=literal_diagonal(M)
        assert actual==expected
        literal_checks+=len(actual)
    result=public_band(N,BITS)
    assert "factor" not in result and result["sharp"]>0 and result["triangular"]>0
    M=result["degree"]
    eps=ar(result["sup_error"])

    def grade(x,y):
        w=x.cos_pi()**2*y.cos_pi()**2
        target=(1+16*w).log()/2
        t=(16*w-8)/9
        # Horner evaluation of the exact same rational Taylor polynomial.
        polynomial=arb(F((-1)**(M+1),2*M).numerator)/F((-1)**(M+1),2*M).denominator
        for j in range(M-1,0,-1):
            polynomial=polynomial*t+ar(F((-1)**(j+1),2*j))
        polynomial=polynomial*t+ar(result["constant"])
        assert abs(polynomial-target)<eps

    for x in range(17):
        for y in range(19): grade(arb(2*x)/17,arb(2*y)/19)
    for k in (1,2,3,17,31,N//2,N-1):
        grade(arb(2*(k*pow(Q,-1,P)%P))/P,arb(2*(k*pow(P,-1,Q)%Q))/Q)
    def rat(x): return [x.numerator,x.denominator]
    report={k:rat(v) if isinstance(v,F) else v for k,v in result.items() if k!="diagonal"}
    report["diagonal"]=list(map(rat,result["diagonal"]))
    report.update({"n":N,"requested_energy_bits":BITS,"literal_diagonal_checks":literal_checks,
                   "torus_grid_checks":17*19,"native_known_factor_checks":7,
                   "scope":"actual public short-band prediction; uniform error certified analytically; no band-location claim"})
    print(json.dumps(report,indent=2,sort_keys=True))


if __name__=="__main__": main()
