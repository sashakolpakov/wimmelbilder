"""Certified finite Hall tests and common two-edge output mass at the half-grid cusp."""
import argparse
from fractions import Fraction as F
from itertools import accumulate
from math import comb
from pathlib import Path
import json
from flint import arb,ctx


def compute(ell):
    ctx.prec=192
    n=ell-1
    C=comb(n,3)
    units=range(1,ell)
    ms=[(1-(arb.pi()*(2*a+1)/ell).cos())/(n+(arb.pi()/ell).cos()) for a in units]
    scale=2**96
    low=[int((p*scale).lower().floor().unique_fmpz()) for p in ms]
    high=[int((p*scale).upper().ceil().unique_fmpz()) for p in ms]
    kappa=F(2,5)
    kappahr=F(4,9)*kappa**4 # two-step minorization
    beta=F(1,1800); eta=F(1,200)
    assert eta<=kappahr/2 and 9*beta<=kappahr/(2+kappahr)
    L,hprod=kappa.numerator,kappa.denominator
    assert L*n*sum(sorted(high)[-3:])<=3*hprod*scale
    prefixes=list(accumulate(sorted(low)))
    for k in range(1,n):
        subset=F(prefixes[k-1],scale)
        h=F(comb(k,3),C)
        assert subset*(1-kappa*(1-h*n/k))>=h
    rho=F((n-2)**2,C**2); tar=beta*rho/eta
    ipow=[pow(a,-1,ell) for a in units]
    bsave=[]; minvals=[]; perK={k:[0,0] for k in (8,16,32,64,101,128)}
    pair_overlap=F(0)
    for d in units:
        H=[low[a-1]*low[d*a%ell-1] for a in units]
        pair_overlap+=F(n*min(high[a-1]*high[d*a%ell-1] for a in units),scale**2)
        pref=list(accumulate(sorted(H)))
        # Largest failing cardinality. Every larger subset pays for the complete clique.
        fail=max((k for k in range(2,n+1) if pref[k-1]*tar.denominator<tar.numerator*comb(k,2)*scale**2),default=0)
        for K,tally in perK.items():
            if fail>K: continue
            B=[a for a in units if H[a-1]*tar.denominator < K*tar.numerator*scale**2]
            banned={a*ipow[b-1]%ell for a in B for b in B if a!=b}
            surviving=n-1-len(banned)
            tally[0]+=int(surviving>0); tally[1]+=surviving
        # The same publicly computable minimal K at each d inclusively covers all
        # small subsets. The asymptotic proof also allows the single fixed floor.
        K=max(2,fail)
        B=[a for a in units if H[a-1]*tar.denominator < K*tar.numerator*scale**2]
        banned={a*ipow[b-1]%ell for a in B for b in B if a!=b}
        bsave.append(len(B)); minvals.append(n-1-len(banned))
    def fmt_rate(z): return {'fraction':str(z),'decimal':float(z)}
    def output(z): return beta*rho*F(n*z,2)
    return {'ell':ell,'grid':n,'preset_single_row_lower_kernel_constant':str(kappa),
            'two_step_dominance':str(kappahr),'max_reserved_native_fraction':str(eta),'mass_per_allowed_coincidence':str(beta),
            'full_pair_overlap_upper':fmt_rate(pair_overlap),'folds_with_any_eligible_spacing':sum(t>0 for t in minvals),
            'spacing_count_definition':'ordered (d,relative spacing !=1) on units',
            'allowed_spacings':sum(minvals),'possible_spacings':n*(n-1),'cheap_set_max':max(bsave),
            'guaranteed_ratio_mass':fmt_rate(output(sum(minvals))),
            'fixed_K':{str(k):{'folds':t,'allowed_spacings':s,'guaranteed_ratio_mass':fmt_rate(output(s))} for k,(t,s) in perK.items()}}


if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('ell',type=int);ap.add_argument('--out',required=True);args=ap.parse_args()
    result=compute(args.ell); print(json.dumps(result,indent=2)); Path(args.out).write_text(json.dumps(result,indent=2)+'\n')
