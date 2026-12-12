"""Independent end-to-end unit-bit receiver tests for the fixed rational elliptic sequence.

Usage: python3 code/check_fixed_elliptic_central_binomial_search.py > results.json.
Requires PARI/GP on PATH.
The testing oracle uses direct p-adic point coordinates, never the carry/order law;
small H are cross-checked against the actual full positive rational products.
The receiver sees N, a unit-bit callback and the public point only.
"""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod
import json
import shutil
import subprocess

if not __debug__:
    raise RuntimeError("Run Python without -O so all verification assertions execute.")

GP = shutil.which('gp')
assert GP, 'PARI/GP required'
PRIMES = (19, 23, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107)
REMOVED = (2, 3, 5, 7, 11, 13, 17, 29)
MAX_INDEX = 8192
DIRECT = 48
PREC = 128
POINT = '[(144/145)^2,36*24*143*17/145^3]'
CURVE = '[0,-37,0,36,0]'


def gp(program):
    proc = subprocess.run([GP, '-q', '-f', '-s', '320000000'], input=program + '\nquit(0)\n', text=True, capture_output=True, check=True)
    assert '***' not in proc.stderr, proc.stderr
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def precompute():
    """Obtain p-adic denominator valuations from point coordinates; orders are for checks only."""
    gp_lines = gp(f"""
P = {POINT}; EC = {CURVE}; ps = {list(PRIMES)};
M = {MAX_INDEX}; prec = {PREC};
inspect_prime(p) = {{
    my(ep = ellinit(EC, O(p^prec)), ef = ellinit(EC, p));
    my(point = [P[1]+O(p^prec), P[2]+O(p^prec)]);
    my(h = ellorder(ef, [Mod(P[1],p), Mod(P[2],p)]));
    my(vv = vector(M));
    for(j=1, M,
        my(R = ellmul(ep, point, j), w);
        if(#R != 2, error(Str("ambiguous infinity p=",p," j=",j)));
        w = valuation(R[1], p);
        if(padicprec(R[1],p) <= min(w,0), error("insufficient precision"));
        if(w < 0 && w%2, error("odd denominator valuation"));
        vv[j] = max(0,-w/2)
    );
    print([p,h,vv]);
}}
for(i=1, #ps, inspect_prime(ps[i]));
""")
    prefix = {}
    orders = {}
    e = {}
    for line in gp_lines:
        p, h, vals = json.loads(line)
        assert len(vals) == MAX_INDEX and any(vals)
        pre = [0]
        for v in vals:
            assert isinstance(v, int)
            pre.append(pre[-1] + v)
        prefix[p] = pre
        orders[p] = h
        e[p] = vals[h - 1]
        assert all((pre[2 * k] - 2 * pre[k] >= 0 for k in range(1, MAX_INDEX // 2 + 1)))
    assert set(prefix) == set(PRIMES)
    return (prefix, orders, e)


@cache
def psi_at(mod):
    """Independent arithmetic for individual division polynomials modulo a composite."""
    a = Fraction(144, 145) ** 2
    b = Fraction(36 * 24 * 143 * 17, 145 ** 3)
    x = a.numerator * pow(a.denominator, -1, mod) % mod
    y = b.numerator * pow(b.denominator, -1, mod) % mod
    b2 = -148
    b4 = 72
    b6 = 0
    b8 = -36 ** 2
    inv = pow(2 * y, -1, mod)

    @cache
    def val(k):
        if k == 0:
            return 0
        if k == 1:
            return 1
        if k == 2:
            return 2 * y % mod
        if k == 3:
            return (3 * x ** 4 + b2 * x ** 3 + 3 * b4 * x ** 2 + 3 * b6 * x + b8) % mod
        if k == 4:
            return 2 * y * (2 * x ** 6 + b2 * x ** 5 + 5 * b4 * x ** 4 + 10 * b6 * x ** 3 + 10 * b8 * x ** 2 + (b2 * b8 - b4 * b6) * x + (b4 * b8 - b6 * b6)) % mod
        m = k // 2
        if k % 2:
            return (val(m + 2) * val(m) ** 3 - val(m - 1) * val(m + 1) ** 3) % mod
        return val(m) * inv * (val(m + 2) * val(m - 1) ** 2 - val(m - 2) * val(m + 1) ** 2) % mod
    return val


def first_hit(read):
    lo = 0
    hi = 1
    while not read(hi):
        lo, hi = (hi, max(hi + 1, 3 * hi // 2))
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if read(mid):
            hi = mid
        else:
            lo = mid
    return hi


def split(n, bit):
    """Receiver independent of test-case factors/orders; record every oracle query."""
    calls = []

    def ask(h):
        ans = bit(n, h)
        calls.append((h, ans))
        return ans
    first = first_hit(ask)
    individual = []
    h = None
    for j in [2 * first - 1, 2 * first]:
        d = gcd(psi_at(n)(j), n)
        individual.append((j, d))
        if 1 < d < n:
            return dict(factor=d, kind='individual', calls=calls, first=first, gcds=individual)
        if d == n:
            h = j
    assert h is not None
    k = first_hit(lambda k: ask(h * k))
    d = 2 * k - 1
    assert 1 < d < n and n % d == 0
    return dict(factor=d, kind='common-order', calls=calls, first=first, gcds=individual, h=h, k=k)


def prime(n):
    return n >= 2 and all((n % j for j in range(2, isqrt(n) + 1)))


def run():
    pref, orders, e = precompute()
    full_mod = prod(PRIMES + REMOVED)
    lines = gp(f"""
E = ellinit({CURVE}); P = {POINT}; s = {DIRECT}; ds = vector(2*s);
build_products() = {{
    for(j=1, 2*s,
        my(R = ellmul(E,P,j), dd = denominator(R[1]), dj = sqrtint(dd));
        if(dj^2 != dd, error("nonsquare denominator"));
        ds[j] = dj
    );
    for(j=1, s,
        my(B = prod(i=j+1,2*j,ds[i]) / prod(i=1,j,ds[i]));
        if(denominator(B) != 1, error("nonintegral elliptic binomial"));
        print([j, B%{full_mod}, logint(B,2)+1])
    );
}}
build_products();
""")
    full = {}
    maxbits = 0
    for line in lines:
        h, rem, bits = json.loads(line)
        full[h] = rem
        maxbits = max(maxbits, bits)
        for p in PRIMES:
            assert (rem % p == 0) == (pref[p][2 * h] - 2 * pref[p][h] > 0)
    assert len(full) == DIRECT

    def bit(n, h):
        """The exact nonunit indicator; the test oracle knows the possible prime factors."""
        assert 1 <= h <= MAX_INDEX // 2
        if h in full:
            return int(gcd(full[h], n) > 1)
        return int(any((n % p == 0 and pref[p][2 * h] - 2 * pref[p][h] > 0 for p in PRIMES)))
    # Exercise both one-prime and multi-prime inputs, including repeated factors.
    seed_numbers = set()
    for p, q in combinations(PRIMES, 2):
        for a, b in [(1, 1), (1, 2), (2, 1), (2, 2)]:
            seed_numbers.add(p ** a * q ** b)
    for p in PRIMES:
        for a in (2, 3, 4):
            seed_numbers.add(p ** a)
    for p, q, r in [(19, 43, 47), (37, 41, 67), (43, 47, 59), (79, 83, 89), (71, 73, 97), (19, 43, 101)]:
        seed_numbers.update((p * q * r, p ** 2 * q * r ** 2))
    selected = [19 * 23, 37 * 41, 43 ** 2 * 47 ** 2, 19 ** 3 * 43, 19 ** 2 * 43, 71 * 73, 101 ** 2 * 103, 19 ** 3, 43 * 47 * 59, 37 * 41 * 67, 19 * 43 * 101]
    seed_numbers.update(selected)
    stats = Counter()
    examples = {}
    maxcalls = 0
    maxidx = 0
    indexratio = 0.0

    def verified_split(n):
        """Verify the search only after its unknown-factor callback has returned."""
        nonlocal maxcalls, maxidx, indexratio
        res = split(n, bit)
        ps = [p for p in PRIMES if n % p == 0]
        assert len(ps) > 0
        smallest = min(ps)
        small_h = min((orders[p] for p in ps))
        assert res['first'] == (small_h + 1) // 2
        if res['kind'] == 'common-order':
            assert all((orders[p] == res['h'] for p in ps)) and res['factor'] == smallest
        stats[res['kind']] += 1
        maxcalls = max(maxcalls, len(res['calls']))
        idx = max((h for h, ans in res['calls']))
        maxidx = max(maxidx, idx)
        assert idx <= small_h * smallest
        indexratio = max(indexratio, idx / (smallest * smallest))
        if n in selected:
            examples[n] = dict(prime_orders=[[p, orders[p], e[p]] for p in ps], **res)
        return res['factor']

    def recurse(n):
        if prime(n):
            return [n]
        d = verified_split(n)
        assert 1 < d < n and n % d == 0
        return sorted(recurse(d) + recurse(n // d))
    for n in sorted(seed_numbers):
        fac = recurse(n)
        assert prod(fac) == n and all((p in PRIMES and prime(p) for p in fac))
    return dict(
        test_inputs=len(seed_numbers),
        distinct_group_orders=sorted(set(orders.values())),
        exact_rational_products=dict(H_from=1, H_to=DIRECT, max_bits=maxbits),
        direct_native_coordinates=dict(
            primes=list(PRIMES),
            multiple_indices=MAX_INDEX,
            absolute_padic_input_precision=PREC,
            local_first_valuations=e,
            local_orders=orders,
        ),
        split_calls=stats,
        largest_index=maxidx,
        max_bit_queries_per_split=maxcalls,
        max_index_over_least_prime_squared=indexratio,
        examples=examples,
    )

if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
