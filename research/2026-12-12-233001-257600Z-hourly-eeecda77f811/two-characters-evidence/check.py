"""Exact rational checks on the preregistered quarter turns."""
from collections import Counter
from fractions import Fraction as F
from math import comb
import json

from sampler import EmptyLaw, build_shells, make_plan


def intensity(phase):
    return {F(0):0,F(1,4):2,F(1,2):4,F(3,4):2}[phase%1]


def shell_check(profile,shells):
    recovered=Counter()
    for lo,hi in shells:
        for k in range(lo,hi+1):
            coin=(hi-lo+1)*profile[k]
            assert 0<=coin<=1
            recovered[k]+=coin/F((hi-lo+1)*len(shells))
    denom=sum(recovered.values())
    assert all(recovered[k]/denom==v for k,v in enumerate(profile))
    return len(shells)


def main():
    counts=Counter()
    fractions=(F(0),F(1,8),F(1,2),F(7,8),F(1))
    angles=(F(0),F(1,4),F(1,2),F(3,4))
    for m in range(19):
        for p in (*fractions,F(1,101),F(100,101)):
            f=[comb(m,k)*p**k*(1-p)**(m-k) for k in range(m+1)]
            mu,V=m*p,m*p*(1-p)
            if V:
                g=[x*(k-mu)**2/V for k,x in enumerate(f)]
                assert sum(g)==1
                for square,profile in [(False,f),(True,g)]:
                    counts["individual_shells"]+=shell_check(profile,build_shells(m,p,square))
                    counts["profiles"]+=1
            if p not in fractions:
                continue
            for a in angles:
                for y in angles:
                    w=[intensity(a+y*k) for k in range(m+1)]
                    Z=sum(v*wi for v,wi in zip(f,w))
                    try:
                        q=make_plan(m,p,a,y)
                    except EmptyLaw:
                        assert Z==0
                        counts["empty"]+=1
                        continue
                    assert Z>0
                    target=[x*wi/Z for x,wi in zip(f,w)]
                    counts[q.branch]+=1
                    if q.branch in ("base","point"):
                        assert target==f
                    else:
                        mixture=(q.spread/(q.t**2+q.spread) if q.branch=="narrow" else F(0))
                        proposed=[(1-mixture)*x+mixture*gx for x,gx in zip(f,g)]
                        after=[]
                        for k,pk in enumerate(proposed):
                            E=q.envelope(k)
                            if E==0:
                                assert w[k]==pk==0
                            else:
                                assert 0<=w[k]<=E
                            after.append(pk*w[k]/E if E else F(0))
                        accepted=sum(after)
                        assert accepted>0 and [x/accepted for x in after]==target
                        if q.branch=="narrow":
                            assert accepted==Z/(80*(q.t*q.t+q.spread))
                        else:
                            assert accepted==Z/4
                    for modulus in range(2,11):
                        for c in range(modulus):
                            mass=sum(target[c::modulus])
                            assert mass==sum(f[k]*w[k] for k in range(c,m+1,modulus))/Z
                            if V and q.branch in ("narrow","broad"):
                                maxf=max(f)
                                gleft=max((g[k] for k in range(m+1) if k<mu),default=F(0))
                                gright=max((g[k] for k in range(m+1) if k>mu),default=F(0))
                                if q.branch=="broad":
                                    bound=(F(1,modulus)+maxf)/accepted
                                else:
                                    bound=(F(1,modulus)+(1-mixture)*maxf+mixture*(gleft+gright))/accepted
                                assert mass<=bound
                                counts["residue_envelopes"]+=1
                            counts["class_checks"]+=1
                    # For n=77,a_rad=2 the scalar exponent is 1+5K.
                    # p=7 is split: 6|(1+5K). 11 is inert: 120|(1+5K).
                    for r,M,rhs in [(7,6,1),(11,24,None)]:
                        direct=sum(target[k] for k in range(m+1)
                                   if ((1+5*k)%(r-1)==0 if r==7 else (1+5*k)%(r*r-1)==0))
                        projected=sum(target[rhs::M]) if rhs is not None else F(0)
                        assert direct==projected
                        counts["native_site_grades"]+=1
    print(json.dumps(dict(counts),sort_keys=True,indent=2))


if __name__=="__main__":
    main()
