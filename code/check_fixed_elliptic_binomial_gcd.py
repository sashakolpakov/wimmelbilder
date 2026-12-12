"""Check the gcd evaluator against independent rational and p-adic elliptic arithmetic.

Run python3 code/check_fixed_elliptic_binomial_gcd.py > results.json with
PARI/GP on PATH and python-flint installed. The evaluator itself only needs
python-flint. Range bounds below are numerical and pertain to this finite test.
"""
import json
import os
from math import factorial, gcd, prod
from pathlib import Path
import subprocess
import sys

from check_fixed_elliptic_central_binomial_search import CURVE, POINT, gp
from fixed_elliptic_binomial_gcd import binomial_gcd, factorial_nonunit, order_at_most

EXCEPTIONAL = (2, 3, 5, 7, 11, 13, 17, 29)
ORDINARY = (19, 23, 31, 37, 41, 43, 53, 61, 71, 73, 79, 89, 101, 107)
PRIMES = EXCEPTIONAL + ORDINARY
DIRECT_LIMIT = 48
NATIVE_LIMIT = 1024
PRECISION = 256
COMMON_MODULUS = prod(p**9 for p in PRIMES)


def exact_products():
    lines = gp(f"""
E = ellinit({CURVE}); P = {POINT}; s = {DIRECT_LIMIT}; ds = vector(2*s);
reference() = {{
    for(j=1, 2*s,
        my(R = ellmul(E,P,j), dd = denominator(R[1]), dj = sqrtint(dd));
        if(dj^2 != dd, error("coordinate denominator is not a square"));
        ds[j] = dj
    );
    for(h=1, s,
        my(B = prod(j=h+1,2*h,ds[j]) / prod(j=1,h,ds[j]));
        if(denominator(B) != 1, error("central quotient is not integral"));
        print([B%{COMMON_MODULUS}, logint(B,2)+1])
    );
}}
reference();
""")
    values = [json.loads(row) for row in lines]
    assert len(values) == DIRECT_LIMIT
    return [row[0] for row in values], max(row[1] for row in values)


def native_reference():
    lines = gp(f"""
P = {POINT}; ps = {list(PRIMES)}; prec = {PRECISION}; M = {2*NATIVE_LIMIT};
one_prime(p) = {{
    my(E = ellinit({CURVE}, O(p^prec)));
    my(point = [P[1]+O(p^prec), P[2]+O(p^prec)], v = vector(M));
    for(j=1, M,
        my(R = ellmul(E,point,j), w);
        if(#R != 2, error(Str("ambiguous infinity at ",p," index ",j)));
        w = valuation(R[1],p);
        if(padicprec(R[1],p) <= min(w,0), error(Str("valuation not certified p=",p," j=",j)));
        if(w < 0 && w%2, error("odd coordinate denominator valuation"));
        v[j] = max(0,-w/2)
    );
    print([p,v]);
}}
for(i=1, #ps, one_prime(ps[i]));
""")
    valuations = {}
    first_depth = {}
    for row in lines:
        p, values = json.loads(row)
        assert len(values) == 2 * NATIVE_LIMIT
        first_depth[p] = next(j for j, v in enumerate(values, 1) if v > 0)
        prefix = [0]
        for v in values:
            assert isinstance(v, int)
            prefix.append(prefix[-1] + v)
        valuations[p] = [prefix[2*h] - 2*prefix[h] for h in range(NATIVE_LIMIT+1)]
        assert min(valuations[p]) >= 0
    assert set(valuations) == set(PRIMES)
    return valuations, first_depth


def run_cli(arguments, *, expected=None):
    # Using the absolute Python path preserves the environment's python-flint
    # installation. Empty PATH makes PARI/GP and external commands unavailable.
    path = Path(__file__).with_name("fixed_elliptic_binomial_gcd.py")
    result = subprocess.run(
        [sys.executable, "-B", "-O", str(path), *map(str, arguments)],
        env={**os.environ, "PATH": ""}, capture_output=True, text=True,
    )
    if expected is None:
        assert result.returncode == 2 and "error:" in result.stderr
        assert "Traceback" not in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == str(expected)


def main():
    residues, largest_bits = exact_products()
    valuations, first_depth = native_reference()
    moduli = set(range(2, 110))
    moduli.update(p**power for p in PRIMES for power in (2, 3, 5, 9))
    mixed_moduli = [
        19*23, 19**4*23**3, 19**4*61**2*101**3, 37**3*41**4*73**2,
        2**9*3**7*5**5*7**6, 11**8*13**5*17**4*29**5,
        2**7*19**4*23**4*29**3, prod(p**2 for p in PRIMES), COMMON_MODULUS,
    ]
    moduli.update(mixed_moduli)
    direct_comparisons = 0
    # Every tested modulus divides the common one, so its residue is sufficient
    # to check the full gcd, including all repeated prime powers.
    for n in sorted(moduli):
        if COMMON_MODULUS % n:
            continue
        for h, residue in enumerate(residues, 1):
            assert binomial_gcd(n, h) == gcd(n, residue), (n, h)
            direct_comparisons += 1

    native_indices = sorted({
        *range(1, 97), *range(97, NATIVE_LIMIT+1, 29),
        *[2**i + j for i in range(3, 11) for j in (-1, 0, 1)
          if 1 <= 2**i + j <= NATIVE_LIMIT],
        *[p*j + e for p in ORDINARY for j in (1, 2, 5) for e in (-1, 0, 1)
          if 1 <= p*j + e <= NATIVE_LIMIT],
    })
    native_comparisons = 0
    for h in native_indices:
        # Truncation at nine is exact for gcd with any divisor of COMMON_MODULUS.
        global_gcd = prod(p**min(9, valuations[p][h]) for p in PRIMES)
        if h <= DIRECT_LIMIT:
            assert gcd(COMMON_MODULUS, residues[h-1]) == global_gcd
        for n in mixed_moduli:
            assert binomial_gcd(n, h) == gcd(n, global_gcd), (n, h)
            native_comparisons += 1

    order_thresholds = 0
    factorial_thresholds = 0
    for n in (61**3, 79**2*107**2, 19**3*23*41**4, 101**5*107**2, 37*41):
        native_primes = [p for p in ORDINARY if n % p == 0]
        min_order = min(first_depth[p] for p in native_primes)
        for bound in range(221):
            assert order_at_most(n, bound) == (bound >= min_order), (n, bound)
            assert factorial_nonunit(n, bound) == (gcd(n, factorial(bound)) > 1)
            order_thresholds += 1
            factorial_thresholds += 1

    examples = []
    for n, h in [(437,60), (19**4*23**3,3), (19**4*23**3,60),
                 (2**9*3**7*5**5*7**6,1), (COMMON_MODULUS,1024)]:
        expected = gcd(n, prod(p**min(9, valuations[p][h]) for p in PRIMES))
        run_cli((n,h), expected=expected)
        examples.append({"N": n, "H": h, "gcd": expected})
    # For a positive power-of-two index H>=2, only the level with period 2H
    # contributes at 2 for this curve. This also tests a large binary CLI index.
    run_cli((2**200, 2**300), expected=2)
    # At order six, H=6k removes the initial valuation. Taking k=p^100-1
    # gives 100 base-p carries in k+k at p=19.
    run_cli((19**9, 6*(19**100-1)), expected=19**9)
    for invalid in (("0", "1"), ("1", "0"), ("11", "-2"), ("oops", "3")):
        run_cli(invalid)
    return {
        "full_rational_products_through_H": DIRECT_LIMIT,
        "largest_full_product_bits": largest_bits,
        "full_rational_gcd_comparisons": direct_comparisons,
        "coordinate_valuation_primes": list(PRIMES),
        "maximum_elliptic_multiple_index": 2*NATIVE_LIMIT,
        "p_adic_input_precision": PRECISION,
        "distinct_native_indices": len(native_indices),
        "native_gcd_comparisons": native_comparisons,
        "order_threshold_tests": order_thresholds,
        "factorial_threshold_tests": factorial_thresholds,
        "no_gp_cli_valid_cases": len(examples)+2,
        "no_gp_cli_invalid_cases": 4,
        "no_gp_cli_examples": examples,
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
