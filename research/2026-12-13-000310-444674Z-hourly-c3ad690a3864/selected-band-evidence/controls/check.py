"""Independent reference grader for the public selected-band contractor."""
from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt
import json
from band import polynomial,band_or_factor

P0=664613997892457936451903530140184963
Q0=996920996838686904677855295210326351


def crt(x,y,p,q):
    return (x+p*((y-x)*pow(p,-1,q)%q))%(p*q)


def energy(n,p,q,coeff,a,c,W):
    modes={}
    for (u,v),b in coeff.items():
        h=crt(u,v,p,q)
        modes[h]=modes.get(h,F(0))+b
    sharp=F(0)
    triangular=F(0)
    sites=[]
    ai=pow(a,-1,n)
    for h,b in sorted(modes.items()):
        z=(h-c)*ai%n
        if z<W:
            weight=1-F(abs(2*z-(W-1)),2*W)
            sharp+=b*b
            triangular+=(b*weight)**2
            sites.append([h,z])
    return {"sharp":[sharp.numerator,sharp.denominator],
            "triangular":[triangular.numerator,triangular.denominator],"sites":sites}


def main():
    counts=Counter()
    dimensions=Counter()
    reports=[]

    def run(p,q,square,a,c,W,cohort,label):
        n=p*q
        coeff=polynomial(square)
        D=4 if square else 2
        assert min(p,q)>2*D and gcd(a,n)==1
        local=Counter()

        def audit(nn,aa,cc,u,v,lo,hi,roots,cert):
            assert nn==n
            ref=sorted({((crt(x,y,p,q)-cc)*pow(aa,-1,n))%n
                        for x in (u,v) for y in (u,v)})
            ref=[z for z in ref if lo<=z<=hi]
            assert roots==ref
            if cohort=="small":
                brute=[z for z in range(lo,hi+1)
                       if ((cc+aa*z-u)*(cc+aa*z-v))%n==0]
                assert roots==brute
                counts["brute_block_grades"]+=1
            else:
                counts["crt_block_grades"]+=1
            if cert["dimension"]:
                assert cert["l1"]<n**cert["modulus_power"]
                counts["certified_nontrivial_lattices"]+=1
            dimensions[cert["dimension"]]+=1
            counts["root_listings"]+=1
            counts["verified_roots"]+=len(roots)
            local["root_listings"]+=1

        actual=band_or_factor(n,coeff,a,c,W,audit)
        ref=energy(n,p,q,coeff,a,c%n,W)
        counts["cases"]+=1
        counts["cohort_"+cohort]+=1
        if "factor" in actual:
            assert 1<actual["factor"]<n and n%actual["factor"]==0
            counts["factor_exits"]+=1
        else:
            assert actual["sharp"]==ref["sharp"]
            assert actual["triangular"]==ref["triangular"]
            counts["cleared_exact_bands"]+=1
            counts["empty_bands" if not ref["sites"] else "nonempty_cleared_bands"]+=1
        reports.append({"cohort":cohort,"label":label,"n":n,"polynomial_power":2 if square else 1,
                        "step":a,"offset":c%n,"length":W,"actual":actual,"reference":ref})

    for p,q in ((11,13),(13,17),(19,23),(23,29)):
        n=p*q
        for square in (False,True):
            for a in (1,2,5):
                for W in (isqrt(n)//4,min(n,2*isqrt(n)+3)):
                    for c in (0,n//4,n//2,n-1):
                        run(p,q,square,a,c,W,"small","public offset")
    for p,q,cohort in ((1009,1013,"intermediate"),(P0,Q0,"239-bit")):
        n=p*q
        W=isqrt(n)//16
        for a in (1,5):
            for c,label in ((0,"public zero"),(n//7,"public seventh"),
                            ((crt(2,0,p,q)-a*(W//2))%n,"known-factor planted mixed mode")):
                run(p,q,False,a,c,W,cohort,label)
    print(json.dumps({"scope":"exact rational finite approximants; certified public factor-or-band operation",
                      "counts":dict(counts),"lattice_dimensions":dict(dimensions),"cases":reports},
                     indent=2,sort_keys=True))


if __name__=="__main__":
    main()
