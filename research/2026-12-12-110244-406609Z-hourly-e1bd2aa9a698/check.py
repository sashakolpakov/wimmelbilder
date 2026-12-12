"""Finite reference controls. Run with Python 3, no dependencies."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import cos, gcd, pi, prod, sqrt
import json


def add(x, y):
    return (x[0]+y[0], x[1]+y[1])


def scale(a, x):
    return (a*x[0], a*x[1])


def complement(x):
    return (1-x[0], -x[1])


def theta(q, n):
    # (2+sqrt n)/(q+sqrt n) in the basis (1,sqrt n).
    return Q(2*q-n, q*q-n), Q(q-2, q*q-n)


def probs(prob):
    return enumerate((1-prob, prob))


def ticket_check(p, q):
    n = p*q
    zero = (Q(0), Q(0))
    theta_bar = (Q(1, 2), Q(1, n))
    assert scale(Q(1, 2), add(theta(q,n), theta(p,n))) == theta_bar
    types = Counter()
    for a, b in product(range(n), repeat=2):
        types[(a % p == 0, b % p == 0, a % q == 0, b % q == 0)] += 1
    got = defaultdict(lambda: zero)
    ref = defaultdict(lambda: zero)
    for tickets, count in types.items():
        if not any(tickets):
            for z, w in enumerate((complement(theta_bar), theta_bar)):
                got[(tickets, z)] = add(got[(tickets, z)], scale(Q(count, n*n), w))
            continue
        for plus, minus in ((p, q), (q, p)):
            t = theta(minus, n)
            keep = [Q(plus,2*plus-1) if side == plus else Q(1) for side in (p,p,q,q)]
            for choices in product(*(probs(k if flag else Q(0)) for flag,k in zip(tickets, keep))):
                key = tuple(bool(i) for i,_ in choices)
                mass = prod(w for _,w in choices) * Q(count, 2*n*n)
                for z,w in enumerate((complement(t),t)):
                    got[(key,z)] = add(got[(key,z)], scale(mass, w))
    for plus, minus in ((p, q), (q, p)):
        native = [Q(1,2*side-1 if side==plus else side) for side in (p,p,q,q)]
        t = theta(minus,n)
        for choices in product(*(probs(k) for k in native)):
            key = tuple(bool(i) for i,_ in choices)
            mass = prod(w for _,w in choices)/2
            for z,w in enumerate((complement(t),t)):
                ref[(key,z)] = add(ref[(key,z)], scale(mass,w))
    assert got == ref
    return len(ref)


def weights(p):
    # 1+chi counts square roots, including at zero.
    return Counter(x*x % p for x in range(p))


def main():
    pairs = [(3,5),(3,11),(5,7),(7,11)]
    out = Counter()
    maxerr = 0.0
    for p0,q0 in pairs:
        n = p0*q0
        L = (2*n-1).bit_length()
        out["ticket_states"] += n*n
        out["exact_joint_flag_branch_entries"] += ticket_check(p0,q0)
        Acrit = 2+sqrt(n)
        r=1
        while 1.5**r < Acrit:
            r+=1
        ks=[1]*(r-1)+[2*(Acrit/1.5**(r-1)-1)]
        assert 0<=ks[-1]<=1
        maxerr=max(maxerr,abs(prod(1+k/2 for k in ks)-Acrit))
        images = [Counter(), Counter()]
        for g in range(1,n):
            if gcd(g,n)>1:
                continue
            signs = [pow(g,(p-1)//2,p)==1 for p in (p0,q0)]
            if signs[0]!=signs[1]:
                images[int(signs[0])][pow(g,2**L,n)] += 1
                out["jacobi_minus_tags"] += 1
        assert images[0]==images[1]
        for p,q in ((p0,q0),(q0,p0)):
            nu=weights(p)
            max_moments=[]
            for u in range(2,p):
                hist=Counter()
                for a,b in product(range(p),repeat=2):
                    S=(u*u+a*u+b)%p
                    W=(u**4+a*u*u+b)%p
                    diff=(1+a+b-S)%p
                    hist[diff] += nu[S]*nu[W]
                    out["coefficient_cases"]+=1
                shift=((u-1)*(u*u-1))%p
                assert sum(hist.values())==p*p
                assert all(hist[x]==p-1+(p if x==shift else 0) for x in range(p))
                inv=pow(q,-1,p)
                reference=sum(hist[x]*cos(2*pi*((inv*x)%p)/p) for x in range(p))/p**2
                formula=cos(2*pi*((inv*shift)%p)/p)/p
                maxerr=max(maxerr,abs(reference-formula))
                max_moments.append(reference)
                out["generic_parent_histograms"]+=1
            for h,kappas in ((3,(1,0.5,0)),(24*L,ks),(24*L,[1]*(5*L))):
                power=(2-1/p)**h
                alpha=power/(power+p-2)
                beta=(p-2)/(power+p-2)
                A=prod(1+k/2 for k in kappas)
                C=sum(prod(1+k*v/2 for k in kappas) for v in max_moments)/(p-2)
                raw=(alpha*(q-2),alpha*A,beta*(q-2),beta*C)
                normalized=[v/sum(raw) for v in raw]
                ideal=(q-2)/(q-2+A)
                off=(q-2)/(q-2+C)
                e=(raw[2]+raw[3])/sum(raw)
                frommix=[(1-e)*ideal,(1-e)*(1-ideal),e*off,e*(1-off)]
                maxerr=max(maxerr,*(abs(a-b) for a,b in zip(normalized,frommix)))
                if h==24*L:
                    assert e < 1/n
                    gate=1/n
                    residual=[(1-e/gate)*ideal,(1-e/gate)*(1-ideal),e/gate*off,e/gate*(1-off)]
                    recovered=[(1-gate)*v+gate*w for v,w in zip([ideal,1-ideal,0,0],residual)]
                    maxerr=max(maxerr,*(abs(a-b) for a,b in zip(normalized,recovered)))
                    if len(kappas)==5*L:
                        assert sum(normalized[i] for i in (0,2,3)) < 1/n
                out["four_state_profiles"]+=1
    assert maxerr < 1e-12
    return {"counts":dict(sorted(out.items())), "maximum_absolute_float_discrepancy":float("%.4g"%maxerr),
            "pairs":[list(p) for p in pairs],"numeric_tolerance":1e-12}


if __name__=="__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
