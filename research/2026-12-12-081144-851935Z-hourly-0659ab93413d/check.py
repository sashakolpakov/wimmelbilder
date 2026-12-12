"""Independent small-input implementation; run using Python with NumPy."""
import json
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm

import numpy as np

INPUTS = (9, 25, 49, 77, 125, 143, 225, 385, 899)

def factors(n):
    result = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            result[d] = result.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        result[n] = 1
    return result

def sf(n):
    result = 1
    for p, v in factors(n).items():
        if v % 2:
            result *= p
    return result

def phi(n):
    for p in factors(n):
        n = n // p * (p - 1)
    return n

def jacobi(a, n):
    assert n > 0 and n % 2
    result = 1
    a %= n
    while a:
        while not a % 2:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        if a % 4 == n % 4 == 3:
            result = -result
        a, n = n % a, a
    return result if n == 1 else 0

def legendre(a, p):
    z = pow(a, (p-1)//2, p)
    return -1 if z == p - 1 else z

def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))

def cells(q, x):
    d = sf(x)
    disc = d if d % 4 == 1 else 4*d
    m = lcm(q, disc)
    units = [u for u in range(1, m, q) if gcd(u, m) == 1]
    assert phi(m) == len(units)*phi(q)
    return [jacobi(d, u) for u in units]

def physical():
    report = []
    for n in INPUTS:
        q = 4*n
        xx = isqrt(n)
        primes = [s for s in range(1 + q*(19999//q+1), 80001, q) if prime(s)]
        assert all(20000 < s <= 80000 for s in primes)
        exact, empirical, endpoints = 0, [], []
        fiber_reads = 0
        full_reads = 0
        least = min(factors(n))
        even_cores = {}
        for x in range(1, xx+1):
            core = sf(x)
            signs = cells(q, x)
            fiber_reads += len(signs)
            native = int(n % core == 0)
            assert sum(signs) == native*len(signs)
            # A canonical primitive-conductor representative may share a square
            # divisor of x. Inflate before testing the literal (x/u) symbol.
            period = lcm(q, core if core % 4 == 1 else 4*core, x)
            units = [u for u in range(1,period,q) if gcd(u,period) == 1]
            assert len(units)*phi(q) == phi(period)
            literal = [jacobi(x,u) for u in units]
            assert literal == [jacobi(core,u) for u in units]
            assert sum(literal)*len(signs) == sum(signs)*len(literal)
            full_reads += len(units)
            if not core % 2:
                even_cores[core] = [int(signs.count(-1)), int(signs.count(1))]
            exact += native
            prefix_count = sum(isqrt(z)**2 != z and n % sf(z) == 0 for z in range(1, x+1))
            assert exact - isqrt(x) == prefix_count
            assert bool(prefix_count) == (x >= least)
            endpoints.append(prefix_count)
            if primes:
                every = [legendre(x,s) for s in primes]
                assert all(legendre(x,s) == jacobi(core,s) for s in primes)
                if native:
                    assert every == [1]*len(primes)
                empirical.append(Fraction(sum(every),len(every)))
        assert cells(8*n,2) == [1]
        maxbias = max((abs(v) for x,v in enumerate(empirical,1) if n % sf(x)), default=None)
        report.append({'n':n, 'x_max':xx, 'exact_lift_addresses':fiber_reads,'literal_full_lift_addresses':full_reads,
                       'even_kernel_minus_plus':even_cores, 'native_corrected_prefix':endpoints,
                       'pilot_prime_count':len(primes), 'pilot_signed_means':list(map(str,empirical)),
                       'pilot_max_abs_external_bias':str(maxbias)})
    return report

def fourier():
    comparisons = Counter()
    errors = Counter()
    low_signs = Counter()
    fixtures = []
    for n in (9,25,77,143):
        q = 4*n
        t = max(1, 39//q+1)
        found = []
        while len(found)<2:
            s = 1+t*q
            if prime(s):
                found.append(s)
            t += 1
        for s in found:
            k = np.arange(s)
            physical_row = -np.ones(s)
            physical_row[0] = 0
            for u in range(1,s):
                physical_row[u*u % s] = 1
            actual_hat = np.fft.fft(physical_row)/s
            assert sum(physical_row) == 0
            ideal_hat = np.array([legendre(int(j),s)/np.sqrt(s) for j in k])
            errors['all_frequencies'] = max(errors['all_frequencies'], float(np.max(np.abs(actual_hat-ideal_hat))))
            comparisons['all_frequencies'] += s
            f = 2j*np.pi*k[1:]/s
            endpoints = sorted(set(range(isqrt(n)+1)) | {s//2,s-1,s})
            for y in endpoints:
                direct = float(physical_row[1:y+1].sum())
                kernel = np.concatenate(([y], np.exp(f)*np.expm1(y*f)/np.expm1(f)))
                total = np.dot(ideal_hat,kernel)
                errors['prefix'] = max(errors['prefix'], abs(complex(total)-direct))
                comparisons['prefix'] += 1
                for j in {1,2,(s-1)//2,s-1}:
                    # Compute residues before exponentiation to avoid large argument-reduction noise.
                    summands = [np.exp(2j*np.pi*((j*x) % s)/s) for x in range(1,y+1)]
                    errors['complex_kernel'] = max(errors['complex_kernel'], abs(complex(kernel[j])-sum(summands)))
                    comparisons['complex_kernel'] += 1
                for aperture in (4,8,16):
                    if 4*aperture > s:
                        continue
                    stopping = s//aperture
                    low = float(np.dot(ideal_hat[1:stopping+1], kernel[1:stopping+1]).real)
                    other = float(np.dot(ideal_hat[stopping+1:(s+1)//2], kernel[stopping+1:(s+1)//2]).real)
                    low_signs['+' if low>1e-9 else '-' if low < -1e-9 else '0'] += 1
                    errors['paired_bands'] = max(errors['paired_bands'], abs(2*(low+other)-direct))
                    comparisons['paired_bands'] += 1
            fixtures.append([n,s,len(endpoints)])
    assert max(errors.values()) < 2e-8
    return {'fixtures_N_s_endpoint_counts':fixtures,'comparisons':dict(comparisons),
            'errors':dict(errors),'one_sided_low_signs_1e_minus_9':dict(low_signs)}

if __name__ == '__main__':
    print(json.dumps({'lifts_and_prime_pilots':physical(), 'fourier':fourier()},indent=2,sort_keys=True))
