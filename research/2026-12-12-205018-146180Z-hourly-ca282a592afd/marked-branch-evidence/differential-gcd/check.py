"""Full coefficient comparison in prime fields, including supersingular characteristic 3."""
from collections import Counter
from functools import cache
from itertools import product
import json
from flint import nmod_poly

def polynomials(A,B,M):
    make=lambda s:nmod_poly(s,M)
    x=make([0,1]);f=x**3+A*x+B;four=16*f*f
    @cache
    def h(m):
        if m<=2:return make([m!=0])
        if m==3:return 3*x**4+6*A*x*x+12*B*x-A*A
        if m==4:return 2*(x**6+5*A*x**4+20*B*x**3-5*A*A*x*x-4*A*B*x-8*B*B-A**3)
        a=m//2
        if not m%2:return h(a)*(h(a+2)*h(a-1)**2-h(a-2)*h(a+1)**2)
        u=h(a+2)*h(a)**3;v=h(a-1)*h(a+1)**3
        return u-four*v if a%2 else four*u-v
    def phi(m):
        assert m%2
        return x*h(m)**2-4*f*h(m+1)*h(m-1)
    return h,phi

def transfer(g,p):
    return nmod_poly([int(x)%p for x in g.coeffs()],p)

def main():
    totals=Counter();groups={}
    for n,pair in ((15,(3,5)),(21,(3,7)),(35,(5,7)),(55,(5,11)),(77,(7,11))):
        for r in pair:
            m=n//r;summary=Counter()
            for A,B in product((-1,0,1,2),repeat=2):
                if not(4*A**3+27*B*B)%r:continue
                h,phi=polynomials(A,B,n*r)
                phi0=phi(n);assert phi0.degree()==n*n
                deriv=[int(c) for c in phi0.derivative().coeffs()]
                assert all(c%n==0 for c in deriv)
                normalized=nmod_poly([c//n for c in deriv],r)
                g=transfer(h(n),r).gcd(normalized)
                base,_=polynomials(A,B,r)
                psi=base(m)
                assert int(psi.leading_coefficient())==m%r
                tar=(psi*pow(m,-1,r))**r
                assert g==tar and g.degree()==r*(m*m-1)//2
                trace=r+1-(1+sum((y*y-x**3-A*x-B)%r==0 for x in range(r) for y in range(r)))
                supersingular=trace%r==0
                mult=r*r if supersingular else r
                assert bool(transfer(h(n),r)%(psi**mult)==0)
                assert transfer(h(n),r)%(psi**(mult+1))!=0
                tag='supersingular' if supersingular else 'ordinary'
                totals[tag]+=1;summary[tag]+=1;totals['gcd coefficients compared']+=g.degree()+1
                totals['derivative coefficients checked']+=len(deriv)
                h.cache_clear();base.cache_clear()
            groups[str((n,r))]=dict(summary)
    return dict(totals=totals,native_pairs=groups)
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
