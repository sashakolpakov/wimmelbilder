"""Enumerate actual odd Jacobi denominators and compare exact output probabilities."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, prod
import json

def jac(a, n):
    if n < 1 or n % 2 == 0:
        raise ValueError("odd positive denominator required")
    a %= n
    ans = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                ans = -ans
        if a % 4 == n % 4 == 3:
            ans = -ans
        a, n = n % a, a
    return ans if n == 1 else 0

def v(n, b):
    e = 0
    while n % b == 0:
        e += 1
        n //= b
    return e

def bases_from_small_prime_truth(xs):
    """Group equal primitive valuation columns; powers in block bases are allowed."""
    m = lcm(*xs)
    p = 3
    groups = {}
    while p <= m:
        if m % p == 0:
            col = tuple(v(n, p) for n in xs)
            step = gcd(*col)
            sig = tuple(e // step for e in col)
            groups[sig] = groups.get(sig, 1) * p**step
            m //= p**max(col)
        p += 2
    return sorted(groups.values())

def audit(hs, wanted, modulus, a):
    odds = [h//2**v(h, 2) for h in hs]
    M = 8 * lcm(*odds)
    g = gcd(modulus, M)
    g2 = 2**v(g, 2)
    bases = bases_from_small_prime_truth([*odds, g//g2])
    exps = [[v(n, b) for b in bases] for n in odds]
    assert all(prod(b**e for b,e in zip(bases, row)) == n
               for n,row in zip(odds, exps))
    residues = list(range(1, M, 2))
    residues = [r for r in residues if (r-a)%g == 0]
    if not residues:
        return {"empty_odd_coset": True, "M":M}
    allflags = defaultdict(dict)
    exact = {}
    for r in residues:
        vec = tuple(jac(h,r) for h in hs)
        flag = tuple(gcd(r,b)>1 for b in bases)
        allflags[flag][r] = vec
        exact[r] = prod(F(1+t*s,2) for t,s in zip(wanted, vec))

    ref = tuple(gcd(g,b)>1 and gcd(a,b)>1 for b in bases)
    assert ref in allflags
    class_data = {}
    for flag, words in allflags.items():
        symopts = []
        for b, nonunit in zip(bases, flag):
            if nonunit:
                symopts.append([0])
            elif g % b == 0:
                symopts.append([jac(a,b)])
            elif isqrt(b)**2 == b:
                symopts.append([1])
            else:
                symopts.append([-1,1])
        image = Counter()
        for signs in product(*symopts):
            for r8 in (1,3,5,7):
                if (r8-a)%g2:
                    continue
                vec = []
                for h,o,ee in zip(hs,odds,exps):
                    t = jac(2,r8)**v(h,2) * (-1 if r8%4==o%4==3 else 1)
                    for bsign,e in zip(signs,ee):
                        if e:
                            t *= bsign**e
                    vec.append(t)
                image[tuple(vec)] += 1
        seen = Counter(words.values())
        assert set(image) == set(seen)
        assert all(F(seen[k],len(words)) == F(image[k],sum(image.values())) for k in seen)
        assert len(set(image.values())) == 1
        rank = len(image).bit_length()-1
        assert 2**rank == len(image)
        act = [i for i,c in enumerate(next(iter(image))) if c]
        accepted = [r for r,vec in words.items() if all(vec[i]==wanted[i] for i in act)]
        if accepted:
            assert len(accepted)*2**rank == len(words)
        class_data[flag] = len(act),rank,accepted
    t0,s0,refacc = class_data[ref]
    n = len(residues)
    law={}
    rel={}
    for flag, words in allflags.items():
        t,s,acc = class_data[flag]
        keep = F(2)**(t-s-t0+s0) if acc else F(0)
        assert 0<=keep<=1
        for r in words:
            law[r]=F(0)
        for r in acc:
            law[r]=F(len(words),n)*keep/len(acc)
        rel[flag] = keep
    surv=sum(law.values())
    mass=sum(exact.values(),F(0))/n
    assert mass==surv*F(2)**(t0-s0-len(hs))
    if surv:
        assert all(q/surv==exact[r]/(n*mass) for r,q in law.items())
    if refacc:
        assert surv>=F(len(allflags[ref]),n)
    hard=[r for words in allflags.values() for r,w in words.items() if w==wanted]
    if t0==len(hs) and refacc:
        assert set(hard)==set(refacc)
        assert F(len(hard),n)==F(len(allflags[ref]),n*2**s0)
    else:
        assert not hard
    return {"M":M,"bases":bases,"n":n,"flag_cells":len(allflags),
            "unit_active_rows":t0,"unit_rank":s0,"unit_system_feasible":bool(refacc),
            "soft_mean":str(mass),"rejection_acceptance":str(surv),
            "hard_count":len(hard),"checked_positive_words":sum(x>0 for x in exact.values())}

cases=[
 ("free composite block, 2-adic cut", (15,225,30,7),(1,1,-1,1),4,1),
 ("gcd refines a block", (15,225,30,7),(1,1,1,1),12,3),
 ("partial unit and two-primary coset", (9,3,5,45,2),(1,-1,1,1,-1),12,5),
 ("partially fixed nonunit", (9,3,5,45,2),(1,1,-1,1,1),6,3),
 ("square composite block", (81,2,162),(1,-1,-1),2,1),
 ("squarefree signs at full period", (2,3,5,6),(1,1,1,1),1,0),
 ("opposed equal rows, rare zeros", (101,101),(1,-1),1,0),
 ("incompatible constant signs", (1,9),(-1,1),1,0),
 ("even coset", (2,3),(1,1),8,2),
 ("nontrivial stride gcd", (45,2025,90),(-1,1,1),28,5),
 ("nonsquare block with squared prime", (45,2025,90),(1,1,1),1,0)]
out={c[0]:audit(*c[1:]) for c in cases}
print(json.dumps(out,indent=2,sort_keys=True))
