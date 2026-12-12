from math import gcd, isqrt, prod
from random import Random
import json
from local_sampler import factored_progression, local_positive_attempt


def factors(n):
    out = []
    for d in range(2, isqrt(n)+1):
        while n % d == 0:
            n //= d
            out.append(d)
    return out + ([n] if n > 1 else [])


def witnesses(n, t):
    return [d for d in range(1, isqrt(n)+1)
            if n % d == 0 and d < n//d and d + n//d <= 2*t]


rng = Random(20261212)
result = {"AP_draws": [], "positive_draws": [], "boundary": []}
for start, width, mod, res in [(2048,2048,1,0),(4096,4096,3,1),(16384,16384,7,3),(200,100,8,5)]:
    for _ in range(16):
        value, fs = factored_progression(start, width, mod, res, rng)
        assert start <= value <= start + width and value % mod == res
        assert fs == factors(value) and prod(fs) == value
        result["AP_draws"].append([mod, value, fs])
try:
    factored_progression(5,1,7,2,rng)
except ValueError as e:
    assert str(e) == "Empty arithmetic progression"
else:
    raise AssertionError("Expected an empty arithmetic progression")
for mod, res in [(1,0),(3,1),(5,2),(8,3)]:
    t, width = 600, 2700
    start = t*t - 5400
    accepted = 0
    tries = 0
    while accepted < 6:
        tries += 1
        row = local_positive_attempt(t, start, width, mod, res, rng)
        if row is None:
            continue
        val, fs, d = row
        assert start <= val <= start + width and val % mod == res and val % 2
        assert isqrt(val)**2 != val and fs == factors(val) and d in witnesses(val,t)
        accepted += 1
        result["positive_draws"].append([mod, val, d, fs, tries])
for t, b in [(600,15),(600,21),(840,21),(840,35),(1152,9)]:
    if t % b:
        continue
    h = t*t//128
    width = h//2
    low = t*t-h
    observed = {n for n in range(low,low+width+1)
                if n % 2 and n % b == b-1 and isqrt(n)**2 != n
                and len(witnesses(n,t)) - len(witnesses(n,t-1)) == 1}
    predicted = {t*t-k*k for k in range(1,isqrt(h)+1,2)
                 if k*k >= h-width and k*k % b == 1}
    assert predicted == observed
    result["boundary"].append([t,b, len(predicted)])
print(json.dumps(result,sort_keys=True,indent=2))
