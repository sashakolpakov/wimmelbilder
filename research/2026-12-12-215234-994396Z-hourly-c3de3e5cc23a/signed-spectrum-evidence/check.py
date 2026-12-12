from collections import Counter
from decimal import Decimal,localcontext
from fractions import Fraction
from itertools import product
from math import gcd,isqrt
from chart import chart_candidates,diagonal_report,sign_chart,smallest_gap
import json


def main():
    counts=Counter()
    stats=Counter()
    for bases in ((1,2),(2,3),(1,2,3),(2,3,5),(3,4,5)):
        tau=(smallest_gap(bases)/2)**len(bases)/64
        for coefficients in product((-2,-1,1,2),repeat=len(bases)):
            c=list(map(Fraction,coefficients))
            bins=sign_chart(bases,c,0,80,0,tau/8,stats)
            chart={k:sign for l,r,sign in bins for k in range(l,r+1)}
            assert len(chart)==81
            _,near=chart_candidates(bases,c,0,80,stats)
            for k,sign in chart.items():
                f=sum(ci*Fraction(b,bases[-1])**k for ci,b in zip(c,bases))
                if sign:
                    assert sign*f>0
                else:
                    assert abs(f)<=tau/8
                if abs(f)<=tau:
                    assert k in near
                if k in near:
                    assert abs(f)<=tau*Fraction(9,8)
                counts['charted integer signs']+=1
                counts['exact zero ties']+= f==0
                counts['ambiguous zero-containing evaluations']+= sign==0
            counts['small spectra']+=1
    examples=[]
    for p,q in ((101,103),(1009,1019)):
        n=p*q
        A=[2,-1]
        branch,factor=diagonal_report(n,A,2**(q+1),stats)
        assert branch=="close" and factor==p
        examples.append(dict(n=n,branch=branch,factor=factor))
        assert diagonal_report(n,[5,-5,1],2,stats)==("constant",1)
    p,q=2**61-1,2**89-1
    n=p*q
    v=2**500
    with localcontext() as ctx:
        ctx.prec=240
        u=int((Decimal(v)*(-Decimal(2).ln()/q).exp()).to_integral_value())
    # Decimal constructs the planted integer data only. The decoder uses dyadic bounds.
    bigstats=Counter()
    tau,large=chart_candidates([u,v],[Fraction(-2),Fraction(1)],isqrt(n),n//3,bigstats)
    assert large==[q]
    result=diagonal_report(n,[-u,-u,v],1,bigstats)
    assert result==("chart",q)
    _,absent=chart_candidates([u,v],[Fraction(-2),Fraction(1)],q+3,q+2**70,bigstats)
    assert not absent
    cycle_row=(1,0,0)
    for m in range(1,19):
        cycle_row=tuple(2*cycle_row[(j-1)%3] for j in range(3))
        assert 3*cycle_row[0]==(3*2**m if m%3==0 else 0)
    for p,q in ((5,7),(7,11)):
        n0=p*q
        z=Fraction(1,(n0+1)**p)+Fraction(1,(n0+1)**q)
        assert z.denominator==(n0+1)**q
        assert z.numerator*pow(z.denominator,-1,n0)%n0==2
    return dict(small_counts=counts,small_evaluations=stats['evaluations'],
                close_fixtures=examples,constant_odd_fixtures=2,
                large_planted=dict(n=str(n),n_bits=n.bit_length(),u=str(u),v=str(v),
                                   candidates=list(map(str,large)),excluded_interval_candidates=absent,
                                   verified_divisor=str(result[1]),evaluations=bigstats['evaluations'],
                                   absolute_small_trace_promised=False),
                rational_contractions=2,complex_periodic_terms=18)

if __name__=="__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
