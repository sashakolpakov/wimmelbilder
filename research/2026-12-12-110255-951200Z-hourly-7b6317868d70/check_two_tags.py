"""Finite exact controls for two bit-averaged tags on a common parent."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from math import gcd


def polynomial_remainder(coefficients, monic):
    result = list(coefficients)
    quotient = [0] * (len(result) - len(monic) + 1)
    for i in reversed(range(len(quotient))):
        quotient[i] = result[i + len(monic) - 1]
        for j, value in enumerate(monic):
            result[i+j] -= quotient[i] * value
    return quotient, result


def check(p, q):
    n = p*q
    length = (2*n-1).bit_length()
    units = [u for u in range(1, n) if gcd(u, n) == 1]
    squares = {u*u % n for u in units}
    field_squares = {t: {i*i % t for i in range(1, t)} for t in (p, q)}

    @lru_cache(maxsize=None)
    def symbol(a, t):
        return 0 if a % t == 0 else (1 if a % t in field_squares[t] else -1)

    signs = {u: (symbol(u, p), symbol(u, q)) for u in units}
    tags = [next(u for u in units if signs[u] == orientation)
            for orientation in ((1, -1), (-1, 1))]
    decisions = 0
    for g in (u for u in units if signs[u][0] != signs[u][1]):
        for x in (u for u in units if signs[u][0] == signs[u][1]):
            assert (x in squares) == (signs[g] == signs[g*x % n])
            decisions += 1

    top = [0] * (n+2)
    top[0], top[1], top[n], top[-1] = 1, -1, -1, 1
    bottom = [0] * (p+q+1)
    bottom[0], bottom[p], bottom[q], bottom[-1] = 1, -1, -1, 1
    cyclotomic, remainder = polynomial_remainder(top, bottom)
    assert not any(remainder)
    masses = {}
    characters = Counter()
    states = 0
    for tag in tags:
        for u in units:
            hist = [0]*n
            for a in range(n):
                for b in range(n):
                    s = (u*u + a*u + b) % n
                    w = (u**4 + a*u*u + b) % n
                    # Use the same hidden bit at both native sites.
                    first = (1+symbol(s, p))*(1+symbol(s, q))
                    second = ((1+symbol(w,p))*(1+symbol(w,q))
                        + (1+symbol(tag,p)*symbol(w,p))*(1+symbol(tag,q)*symbol(w,q)))
                    hist[(1+a+b-s) % n] += first * second
                    states += 1
            mass = sum(hist)
            predicted = Fraction(2*n*n)
            for t in (p,q):
                if u % t == 1 and symbol(tag,t) == 1:
                    predicted *= 2-Fraction(1,t)
            assert mass == predicted
            masses[tag,u] = mass
            if u == 1:
                assert hist[0] == mass
                characters["coincident_one"] += 1
            elif any(symbol(tag,t) == -1 and u % t != 1 for t in (p,q)):
                assert not any(polynomial_remainder(hist, cyclotomic)[1])
                characters["generic_zero"] += 1

    posteriors = 0
    for m in (1, 3, 512*length):
        for first_tag, next_tag in ((tags[0],tags[0]),tuple(tags)):
            cells = Counter()
            for u in units:
                cells[u % p == 1, u % q == 1] += (masses[first_tag,u]*masses[next_tag,u])**m
            total = sum(cells.values())
            probabilities = {}
            for t in (p,q):
                k = m*sum(symbol(a,t) == 1 for a in (first_tag,next_tag))
                w = (2-Fraction(1,t))**k
                probabilities[t] = w/(w+t-2)
            for pos in (False,True):
                for neg in (False,True):
                    alpha,beta = probabilities[p], probabilities[q]
                    expected = (alpha if pos else 1-alpha)*(beta if neg else 1-beta)
                    assert Fraction(cells[pos,neg],total) == expected
                    posteriors += 1
            if m == 512*length and first_tag != next_tag:
                assert n*n*(total-cells[True,True]) < total
    return {"n":n,"coefficient_parent_tag_states":states,"tag_pair_decisions":decisions,
            "fourier_controls":dict(characters),"posterior_branch_controls":posteriors}


if __name__ == "__main__":
    print(json.dumps([check(*pair) for pair in [(3,5),(3,11),(5,7),(7,11)]],indent=2))
