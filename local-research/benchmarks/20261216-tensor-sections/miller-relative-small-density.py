"""Exact one-section density on a prespecified small curve, conditional on the whole chart."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "miller-relative-tensor.py"))
G = run_path(str(HERE / "miller-linked-pole-audit.py"))
ONE = (1, 0)
TESTS = ((1009, 1013), (5003, 5011))


def chart_orders(t):
    for i in range(1, 25):
        j = 69 + 2 * i
        if any(k % t == 0 for k in (j, 2048 * i, j - i)):
            return False
        for h in range(1, 12):
            v = i << h
            if (j - v) % t == 0 or (j + v) % t == 0:
                return False
    return True


def mag(P, i, j, ab, A, par):
    s, alpha, beta, a1, b1 = par
    Pi = R["state_at_point"](G["mul"](i, P, ab, A.n), s, alpha, beta, A)
    Pj = R["state_at_point"](G["mul"](j, P, ab, A.n), s, alpha, beta, A)
    f = R["miller"](Pi, Pj, a1, b1, A)
    return A.mul(f, A.inv(A.conj(f), "quotient"))


def graded(r, a, b, D, e, original):
    a,b,D = a % r,b % r,D % r
    ab = (a,b)
    roots = defaultdict(list)
    for y in range(r):
        roots[y*y % r].append(y)
    points = [(x,y) for x in range(r) for y in roots[(x*(x*x+a*x+b)) % r]]
    N = len(points) + 1
    torsion = {((-a+d) * pow(2,-1,r)) % r for d in roots[D]}
    chi = 1 if torsion else -1
    order = r-chi
    A = R["Algebra"](r, D, [])
    s = (-a * pow(2,-1,r) % r, pow(2,-1,r))
    alpha = A.add(A.scale(3,s), (a,0))
    beta = A.add(A.mul(s,A.add(A.scale(3,s),(2*a,0))),(b,0))
    par=(s,alpha,beta,A.scale(-2,alpha),A.sub(A.mul(alpha,alpha),A.scale(4,beta)))
    divisors=[p for p in range(2,N+1) if N%p==0 and all(p%j for j in range(2,isqrt(p)+1))]
    assert G["mul"](N,original,ab,r) is None
    original_value = mag(original,1,71,ab,A,par)
    eligible_by_order, checked, hits = {}, {}, Counter()
    for P in points:
        t=N
        for k in divisors:
            while t%k==0 and G["mul"](t//k,P,ab,r) is None:
                t//=k
        half_killed=False
        if t%2==0 and torsion:
            mid=G["mul"](t//2,P,ab,r)
            half_killed=mid is not None and mid[0] in torsion
        key=(t,half_killed)
        if key not in eligible_by_order:
            good=t>117 and chart_orders(t) and (not half_killed or chart_orders(t//2))
            # Independently replay the literal chart for a representative of each order/kernel type.
            actual=True
            try:
                if t<=117:
                    # The common-base addition routine must reject this denominator sequence.
                    for index in range(1,118):
                        R["BENCH"].require_unit(G["mul"](index,P,ab,r) is not None,r,[],"base sequence")
                for i in range(1,25):
                    mag(P,i,69+2*i,ab,A,par)
            except R["BENCH"].BadChart:
                actual=False
            except TypeError:
                if t>117:
                    raise
                actual=False
            assert good==actual, (r,key,good,actual)
            eligible_by_order[key]=good
            checked[key]=True
        if eligible_by_order[key]:
            value=mag(P,1,71,ab,A,par)
            assert A.norm(value)==1
            hits[A.power(value,e%order)==ONE]+=1
    exact=Fraction(hits[True],sum(hits.values()))
    cayley=Fraction(gcd(e,order)-1,order-1)
    # Independent exhaustive Cayley census over finite projective parameters.
    counted=0
    hits_cayley=0
    for z in range(r):
        if (z*z-D)%r==0:
            continue
        v=A.mul((z,1),A.inv((z,-1),"finite Cayley"))
        hits_cayley+=A.power(v,e%order)==ONE
        counted+=1
    assert counted==order-1 and Fraction(hits_cayley,counted)==cayley
    return dict(r=r,base_order=N,norm_one_order=order,split=chi==1,native_orders_tested=len(checked),
                chart_points=sum(hits.values()),section_hits=hits[True],section_rate=str(exact),
                cayley_points=counted,cayley_hits=hits_cayley,cayley_rate=str(cayley),
                original_slot=original_value,original_hit=A.power(original_value,e%order)==ONE)


def main():
    for p,q in TESTS:
        n=p*q
        try:
            A,attempt,raw,setup=R["make_bank"](n)
        except ArithmeticError:
            continue
        break
    else:
        raise ArithmeticError("no valid prespecified small chart")
    setup=list(setup)
    A.found=[]
    cayley=R["cayley"](A)
    e=(n+1)*R["S"]
    n_only={}
    for name,vals in (("curves",raw),("torus",cayley)):
        vv=[A.power(v,e) for v in vals]
        proper=[(j+1,gcd(x-1,n)) for j,(x,y) in enumerate(vv) if 1<gcd(x-1,n)<n]
        section=R["search"](vv,A)
        n_only[name]=dict(first_single=proper[0] if proper else None,single_count=len(proper),section=section)
    u,v,a=(R["BENCH"].draw(n,"miller-relative-24-v1",attempt,k) for k in range(3))
    b=(v*v*pow(u,-1,n)-u*u-a*u)%n
    rows=[graded(r,a,b,A.D,e,(u%r,v%r)) for r in (p,q)]
    for row in rows:
        assert tuple(row["original_slot"])==tuple(z%row["r"] for z in raw[0])
    def split_rate(key):
        x,y=(Fraction(row[key]) for row in rows)
        return str(x+y-2*x*y)
    print(json.dumps(dict(n=n,p=p,q=q,attempt=attempt,curve_a=a,curve_b=b,D=A.D,original_P=[u,v],
        e=str(e),setup=setup,cayley_setup=A.found,n_only=n_only,native=rows,
        verified_one_slot_split_rate=split_rate("section_rate"),finite_cayley_split_rate=split_rate("cayley_rate")),
        indent=2))


if __name__=="__main__":
    main()

