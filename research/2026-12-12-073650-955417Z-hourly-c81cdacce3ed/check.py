"""Compare direct spatial FFTs with the divisibility expansion for two rows."""
from fractions import Fraction as Q
from itertools import product
from math import prod, ceil
import cmath
import json
import numpy as np

rows = [{3: 2, 5: 1, 13: 1}, {7: 1, 23: 1}]
P = 2 * prod(p for row in rows for p in row)
index = np.arange(P)
spatial_rows = []
for row in rows:
    character = np.ones(P)
    for prime, exponent in row.items():
        residues = np.array([0 if not a else (1 if pow(a, (prime-1)//2, prime) == 1 else -1)
                             for a in range(prime)])
        character *= residues[index % prime] ** exponent
    spatial_rows.append(character)
signs = list(product((-1, 1), repeat=len(rows)))
transforms = {}
for sign in signs:
    w = (index % 2).astype(float)
    for eta, row in zip(sign, spatial_rows):
        w *= (1 + eta * row) / 2
    transforms[sign] = np.fft.fft(w) / P
rho = [prod(Q(p-1, p) for p in row) for row in rows]
norm = prod(1+x for x in rho)
energy = norm / (2 * 4**len(rows))
subsets = list(product((0, 1), repeat=len(rows)))
bands = [(0, P), (0, 1), (P//2, P//2+1), (53, 15151),
         (P-32, P+301), (P//3, P//3), (P-101, P)]
shifts = [-17, 0, 1, 84]

def harmonic_sum(first, stop, step, m, h):
    count = max(0, ceil(Q(stop-first, step)))
    phase = (h*step) % m
    if count == 0:
        return 0
    if phase == 0:
        value = count
    else:
        value = (np.expm1(2j*np.pi*((count*phase) % m)/m) /
                 np.expm1(2j*np.pi*phase/m))
    return value * cmath.exp(2j*np.pi*((h*first) % m)/m)

def conditional(subset, a, b, h):
    primes = {p: v for selected, row in zip(subset, rows) if selected
              for p, v in row.items()}
    m = prod(primes)
    coeff = {1: Q(1)}
    for p, v in primes.items():
        unit, zero = (Q(1,p-1),Q(0)) if v%2 else (Q(1,p*(p-1)),Q(p-1,p))
        coeff = {**{d: c*unit for d, c in coeff.items()},
                 **{d*p: c*(zero-unit) for d, c in coeff.items()}}
    total = 0j
    for parity in (0,1):
        offset = Q(parity,2)
        # Use all integer j in one lifted interval; the integrand is m-periodic.
        lo, hi = (ceil((Q(k,P)-offset)*m) for k in (a,b))
        for d, c in coeff.items():
            first = ceil(Q(lo,d))*d
            total += float(c) * (-1)**(parity*h) * harmonic_sum(first,hi,d,m,h)/2
    return total

max_error, worst_ratio, checks, discrepancy_checks = 0., 0., 0, 0
for a,b in bands:
    k = np.arange(a,b) % P
    for h in shifts:
        conditional_values = {s: conditional(s,a,b,h) for s in subsets}
        integral = ((b-a)/P if h == 0 else
                    np.exp(2j*np.pi*((a*h)%P)/P)*np.expm1(2j*np.pi*(((b-a)*h)%P)/P)/(2j*np.pi*h))
        for s, value in conditional_values.items():
            if any(s):
                private = [p for on, primes in zip(s,[(5,13),(7,23)]) if on for p in primes]
                bound = (1+2*np.pi*abs(h)*(b-a)/P)*2**len(private)/prod(p-1 for p in private)
                worst_ratio = max(worst_ratio,abs(value-integral)/bound)
                discrepancy_checks += 1
        for eta, nu in product(signs, repeat=2):
            direct = np.sum(transforms[eta][k]*np.conj(transforms[nu][k])*
                            np.exp(2j*np.pi*((h*k)%P)/P))/float(energy)
            predicted = sum(value*float(prod(x*e*n for x,e,n,on in zip(rho,eta,nu,s) if on)/norm)
                            for s,value in conditional_values.items())
            max_error = max(max_error,abs(direct-predicted))
            checks += 1
assert max_error < 1.e-10 and worst_ratio < 1.+1.e-10
print(json.dumps(dict(period=P, gram_comparisons=checks, max_absolute_error=max_error,
                      discrepancy_comparisons=discrepancy_checks, max_error_over_bound=worst_ratio),
                 indent=2))
