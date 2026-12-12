"""Exact fixed-mixed-word and two-child discovery controls."""
from fractions import Fraction as F
from math import gcd,prod
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from orbit import chi,local,direct_global,stringify


def mixed(p,q,pure):
    other=q if pure==p else p;n=p*q;k=pure.bit_length()
    b=next(b for b in range(1,n) if gcd(b,n)==1 and chi(b,pure)==1 and chi(b,other)==-1)
    words={pure:(1,)*k,other:(-1,)+(1,)*(k-1)}
    got=direct_global(((p,1),(q,1)),k,words)
    prior_generic=prod(local(r,k,words[r])['generic'] for r in (p,q))
    return {'n':n,'pure_prime':pure,'b':b,'k':k,'prior_generic':prior_generic,
            'posterior_generic':got['generic'],'full_vs_generic_tv':1-got['generic'],
            'split':got['split'],'pure_prime_extraction':got['pure_extraction'][pure],
            'simultaneous_short':got['simultaneous_short'],
            'local':{r:local(r,k,words[r]) for r in (p,q)}}


def binary(theta,q1,q2):
    qs=(q1,q2);q=q1+q2-q1*q2
    assert 0<=q1<=theta and 0<=q2<=theta and q<=theta<=1
    mass={(1,0):F(0),(0,1):F(0),(1,1):F(0)}
    for i in (0,1):
        j=1-i
        for other in (0,1):
            pattern=[0,0];pattern[i]=1;pattern[j]=other;pattern=tuple(pattern)
            prob=F(1,2)*(qs[i]/theta)*(qs[j] if other else 1-qs[j])/sum(pattern)
            mass[pattern]+=prob
    indep={(1,0):q1*(1-q2),(0,1):(1-q1)*q2,(1,1):q1*q2}
    assert all(mass[x]==indep[x]/(2*theta) for x in mass)
    success=sum(mass.values(),F(0));assert success==q/(2*theta)
    if q:
        conditional={x:mass[x]/success for x in mass}
        assert all(conditional[x]==indep[x]/q for x in mass)
    else:
        conditional=None
        assert success==0
    return {'theta':theta,'q1':q1,'q2':q2,'q':q,'per_attempt_mass':{str(x):v for x,v in mass.items()},
            'success':success,'expected_attempts':2*theta/q if q else None,
            'conditional':None if conditional is None else {str(x):v for x,v in conditional.items()}}


if __name__=='__main__':
    cases=[(F(1,2),F(0),F(0)),(F(1,2),F(0),F(1,4)),(F(1,2),F(1,4),F(0)),
           (F(1,2),F(1,4),F(1,4)),(F(1),F(1),F(0)),(F(1),F(1),F(1)),
           (F(3,4),F(1,2),F(1,2))]
    out={'fixed_mixed_targets':[mixed(p,q,pure) for p,q in ((7,11),(11,13),(17,19)) for pure in (p,q)],
         'binary_discovery':[binary(*c) for c in cases]}
    print(json.dumps(stringify(out),sort_keys=True,indent=2))
