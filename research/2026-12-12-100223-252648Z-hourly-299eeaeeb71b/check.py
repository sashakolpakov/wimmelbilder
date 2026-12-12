from fractions import Fraction as R
from math import gcd, isqrt, prod
import json
import mpmath as mp


def bases(n):
    active = []
    for d in range(2, n+1):
        if n % d == 0:
            active.append(d)
            while n % d == 0:
                n //= d
    return active


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def height(n):
    return (2*n - 1).bit_length()


def local_f(x, h, one):
    return (x-2)*(1-one/x)**2/((2-one/x)**h+x-2)


def unit_tests():
    cases = 0
    giant = []
    for n in (9,15,25,35,45,77,143,221,303,343,385):
        ps = bases(n)
        for h in (height(n), 2*height(n)):
            ep = {p:local_f(p,h,R(1)) for p in ps}
            expected = 1-prod(1-f for f in ep.values())
            target_var = prod((1-f)**2+(p-2)*f*f for p,f in ep.items())-(1-expected)**2
            values = [1-prod(1-(p-1)*ep[p] for p in ps if (u-1)%p == 0)
                      for u in range(n) if gcd(n,u)==1]
            assert min(values)>=0 and sum(values)==len(values)*expected
            assert sum((v-expected)**2 for v in values)==len(values)*target_var
            cases += 1
            if n == 303:
                giant.append(dict(h=h, low=float(min(values)), high=float(max(values))))
    return dict(cases=cases, example_303=giant)


def two_height(d):
    return (d&-d).bit_length()-1


def dyadic_pmf(t,j):
    if j>t:
        return R(0)
    return R(1 if j==0 else 2**(j-1),2**t)


def boost_tests():
    cases = checks = 0
    for n in (15,35,77,143,221):
        p,q = bases(n)
        for E in (2,4,6,12,48,45*2**127):
            successes = total = 0
            a = two_height(E)
            for u in range(n):
                if gcd(u,n)!=1:
                    continue
                total += 1
                g = gcd(pow(u,E,n)-1,n)
                hit = 1<g<n
                if g==n:
                    v = pow(u,E//2**a,n)
                    for _ in range(a+1):
                        if 1<gcd(v-1,n)<n:
                            hit = True
                            break
                        v = v*v % n
                successes += hit
            dp,dq = gcd(E,p-1),gcd(E,q-1)
            fp,fq = R(dp,p-1),R(dq,q-1)
            tp,tq = two_height(dp),two_height(dq)
            eq = sum(dyadic_pmf(tp,j)*dyadic_pmf(tq,j) for j in range(min(tp,tq)+1))
            likelihood = fp+fq-fp*fq*(1+eq)
            assert R(successes,total)==likelihood
            assert likelihood >= (fp+fq-fp*fq)/2
            cases += 1
            checks += total
    return dict(cases=cases, unit_proposals=checks)


def smooth():
    mp.mp.dps = 90
    one = mp.mpf(1)
    out = []
    for p,q in ((1009,1013),(1009,1103),(1009,1481),(65537,65539),(65537,70001),(65537,99991)):
        if not prime(p) or not prime(q):
            out.append(dict(p=p,q=q,excluded="nonprime"))
            continue
        n = p*q
        X = mp.sqrt(n)
        pi = 1-(1-one/(p-1))*(1-one/(q-1))
        for h in (height(n),2*height(n)):
            ep,eq,ex=(local_f(x,h,one) for x in (p,q,X))
            F=1-(1-ep)*(1-eq)
            F0=1-(1-ex)**2
            correction = F-F0
            ratio = (2**h)*correction*X/(q-p)**2
            yes = F0 + correction/pi
            var = pi*(yes-F)**2+(1-pi)*(F0-F)**2
            assert mp.almosteq(var,(1/pi-1)*correction**2)
            assert ratio>0
            out.append(dict(p=p,q=q,h=h,scaled_correction_ratio=float(ratio),
                            relative_variance=float(var/F**2)))
    return out


print(json.dumps(dict(unit=unit_tests(),boost=boost_tests(),smooth=smooth()),sort_keys=True,indent=2))
