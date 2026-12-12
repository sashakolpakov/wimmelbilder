from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, lcm, prod
import json


def differences(weights, depth):
    empty = (0,) * len(weights)
    counts = {empty: 1}
    for _ in range(depth):
        nxt = Counter()
        for v, count in counts.items():
            for i, w in enumerate(weights):
                key = v[:i] + (v[i] + 1,) + v[i+1:]
                nxt[key] += count * w
        counts = nxt
    result = Counter()
    for u, nu in counts.items():
        for v, nv in counts.items():
            result[tuple(a-b for a,b in zip(u,v))] += nu*nv
    return result


def aggregate_test():
    tests = 0
    worst = F(0)
    for w in ((1,1),(1,4),(1,1,1),(1,2,5),(1,1,1,1),(1,2,3,4)):
        for depth in range(9):
            diff = differences(w,depth)
            total = sum(diff.values())
            for r in range(2,14):
                mass = sum(k for d,k in diff.items() if any(d) and gcd(*d)%r==0)
                assert r*mass <= 2*total
                worst = max(worst, F(r*mass,total))
                tests += 1
    return dict(comparisons=tests,max_r_times_probability=str(worst))


def tail_test():
    tests = 0
    worst = F(0)
    for t,u in product(range(13),repeat=2):
        for a,b in ((1,5),(1,2),(4,5)):
            nu = Counter()
            for i,j in product(range(t+1),range(u+1)):
                nu[i-j] += comb(t,i)*comb(u,j)*a**(i+j)*(b-a)**(t+u-i-j)
            den = b**(t+u)
            for B in (2,3):
                for m in (B+1,B+2):
                    for h in range(m):
                        mass = sum(z for k,z in nu.items() if k%m==h and
                                   abs(b*k-a*(t-u))>b*B)
                        assert B*mass <= 4*den
                        worst = max(worst,F(B*mass,den))
                        tests += 1
    return dict(comparisons=tests,max_B_times_probability=str(worst))


def blind_scan(n, A, radius):
    for first in product(range(-radius,radius+1),repeat=len(A)-1):
        e=first+(-sum(first),)
        if abs(e[-1])<=radius:
            h=gcd(n,sum(x*y for x,y in zip(e,A)))
            if 1<h<n:
                return dict(vector=e, factor=h)
    return None


def cyclic_test():
    n,A=10403,(0,1,52)
    assert all(gcd(n,A[i]-A[j])==1 for i in range(3) for j in range(i))
    odds={}
    for depth in (2,3,4,6,8):
        diff=differences((1,2,3),depth)
        mass=0
        for v,k in diff.items():
            value=sum(x*y for x,y in zip(v,A))
            if (value%101==0)!=(value%103==0):
                mass+=k
        odds[depth]=str(F(mass,sum(diff.values())))
    assert blind_scan(n,A,1) is None
    return dict(verified=blind_scan(n,A,2),unilateral_probability=odds)


def native_test():
    comparisons=0
    for mod,dimension in ((5,1),(3,2)):
        elements=tuple(product(range(mod),repeat=dimension))
        order=len(elements)
        for depth in (1,2,3,4):
            diff=differences((1,1,1),depth)
            total=sum(diff.values())
            accum=0
            for v,count in diff.items():
                if not any(v):continue
                hits=sum(all(sum(u[i]*d for u,d in zip(bank,v))%mod==0
                             for i in range(dimension))
                         for bank in product(elements,repeat=3))
                g=gcd(*v)
                assert hits*order==gcd(g,mod)**dimension*order**3
                accum+=count*hits
                comparisons+=1
            avg=sum(F(1,lcm(*(mod//gcd(mod,t) for t in element))) for element in elements)/order
            assert F(accum,order**3*total)<=2*avg
    return dict(nonzero_count_vectors_graded=comparisons)


if __name__=='__main__':
    print(json.dumps(dict(aggregate=aggregate_test(),tail=tail_test(),cyclic=cyclic_test(),
                          haar=native_test()),indent=2,sort_keys=True))
