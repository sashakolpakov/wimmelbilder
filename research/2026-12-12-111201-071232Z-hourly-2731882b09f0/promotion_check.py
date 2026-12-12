"""Enumerate the complete finite transition, for every possible list K."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, prod
import json

from check import CASES, quadratic_sign


def subsets(values):
    return [frozenset(choice) for k in range(len(values)+1)
            for choice in combinations(sorted(values), k)]


def run():
    transitions = entries = 0
    minimum_progress = F(1)
    for n in (15, 45, 105):
        primes = frozenset(p for p, _ in CASES[n])
        radical = prod(primes)
        for g in range(1, radical):
            if gcd(g, radical) != 1:
                continue
            minus = {p for p in primes if quadratic_sign(g, p) == -1}
            for h in range(1, 5):
                def c(p, j):
                    return (2-F(1,p))**h/F((2*p-1)**(j if p in minus else 0))
                target = {(j,S): comb(h,j)*prod(c(p,j) if p in S else p-2 for p in primes)
                          for j in range(h+1) for S in subsets(primes)}
                total_target = sum(target.values())
                for known in subsets(primes):
                    rest = primes-known
                    word = [comb(h,j)*prod(p-2+c(p,j) for p in known) for j in range(h+1)]
                    total_word = sum(word)
                    ordinary = promote = retry = 0
                    accepted = {}
                    for C in subsets(rest):
                        prob_C = prod((c(p,0) if p in C else p-2)/(p-2+c(p,0)) for p in rest)
                        if C:
                            promote += prob_C/ F(2)
                        else:
                            retry += prob_C/ F(2)
                        for j in range(h+1):
                            proposal = prob_C*F(word[j],2*total_word)
                            thinning = F(1,prod((2*p-1)**j for p in C & minus))
                            ordinary += proposal*thinning
                            retry += proposal*(1-thinning)
                            for T in subsets(known):
                                pr_T = prod((c(p,j) if p in T else p-2)/(p-2+c(p,j))
                                            for p in known)
                                accepted[j,T|C] = proposal*thinning*pr_T
                    assert ordinary+promote+retry == 1
                    assert ordinary+promote >= F(1,2)
                    assert all(accepted[key]*total_target == target[key]*ordinary for key in target)
                    minimum_progress = min(minimum_progress,ordinary+promote)
                    entries += len(accepted)
                    transitions += 1
    print(json.dumps(dict(transitions=transitions,joint_entries=entries,
                          minimum_progress=str(minimum_progress)), indent=2, sort_keys=True))


if __name__ == "__main__":
    run()
