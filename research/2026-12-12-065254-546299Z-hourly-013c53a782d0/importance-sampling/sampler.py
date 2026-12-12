#!/usr/bin/env python3
"""Factor-free importance sampling of the original odd-law covariance.

Public mathematical premise: N odd, 0<=A<U<2*least_prime_divisor(N).
No test of this premise, factorization of N/r, or factorization table is used.
Use estimate_covariance(N,A,U,draws,seed) or certified_draws(N,A,U,eps,eta).

Kalai exactness: the decreasing uniform chain has independent geometric
prime multiplicities, giving each product v<=B probability c_B/v, where
c_B=prod_{p<=B}(1-1/p). Accept with exact probability v/B. Conditional on
acceptance v is uniform on 1,...,B, with its factorization generated, not
computed. Rejection to [2^j,2^(j+1)-1] is another exact conditioning step.
Expected chain/rejection work is polynomial in log B with primality testing.
All exact rational acceptance coins use randrange, never floating thresholds.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import random
import time
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import flint
from flint import fmpz

ROOT = Path(__file__).resolve().parent
PLAN_SHA = "1fd14e8cfcd560b26aa236edffe40fa135a106f854925d718f92e7dd585a9b0f"
CASES_SHA = "70fc73f73d7f0d3b4e168a2ed358ff5a47e6b03d045b0a656c96b0b03a7ffc96"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


@lru_cache(maxsize=100000)
def proved_prime(n):
    """Only primality is cached. FLINT's is_prime, not is_probable_prime."""
    return bool(fmpz(n).is_prime())


class FactoredUniform:
    def __init__(self, rng):
        self.rng = rng
        self.counts = Counter()

    def up_to(self, bound):
        if bound < 1:
            raise ValueError("positive bound required")
        if bound == 1:
            return 1, ()
        while True:
            self.counts["kalai_attempts"] += 1
            current, product, primes = bound, 1, []
            while True:
                current = self.rng.randrange(1, current + 1)
                self.counts["chain_draws"] += 1
                if current == 1:
                    break
                self.counts["primality_requests"] += 1
                if proved_prime(current):
                    product *= current
                    primes.append(current)
                    if product > bound:
                        self.counts["product_overflow_rejections"] += 1
                        break
            if product > bound:
                continue
            self.counts["acceptance_coins"] += 1
            if self.rng.randrange(bound) < product:
                self.counts["accepted_up_to"] += 1
                assert math.prod(primes) == product
                return product, tuple(primes)
            self.counts["acceptance_rejections"] += 1

    def dyadic(self, j):
        lo, hi = 1 << j, (1 << (j + 1)) - 1
        while True:
            value, primes = self.up_to(hi)
            if value >= lo:
                self.counts["accepted_stratum"] += 1
                return value, primes
            self.counts["below_stratum_rejections"] += 1


def odd_interval(first, last):
    first = max(1, first)
    first += (first + 1) % 2
    return first, max(0, (last - first) // 2 + 1)


def multipliers(A, U, d):
    """First odd h and count for A<d*h*h<=U; endpoints exact."""
    if U <= A or U < d:
        return 1, 0
    return odd_interval(math.isqrt(A // d) + 1, math.isqrt(U // d))


def multiplier_upper(A, U, d_lo):
    """Uniform count bound for every d>=d_lo, without scanning d."""
    if U <= A or U < d_lo:
        return 0
    prefix = (math.isqrt(U // d_lo) + 1) // 2
    if A == 0:
        return prefix
    # Count <=1+(sqrt(U/d)-sqrt(A/d))/2
    #       <=1+(U-A)/(4 sqrt(A*d)).
    den = 4 * math.isqrt(A * d_lo)
    return min(prefix, 1 + (U - A) // den)


def pick_odd(rng, first, count):
    return first + 2 * rng.randrange(count)


def distinct_odds(rng, first, count):
    i = rng.randrange(count)
    j = rng.randrange(count - 1)
    j += j >= i
    return first + 2 * i, first + 2 * j


def gcd_coin(rng, modulus):
    return int(math.gcd(rng.randrange(modulus), modulus) == 1)


class IntegerStats:
    def __init__(self):
        self.n = self.total = self.total_square = self.maximum = 0

    def add(self, x):
        assert isinstance(x, int) and x >= 0
        self.n += 1
        self.total += x
        self.total_square += x * x
        self.maximum = max(self.maximum, x)

    def summary(self, scale):
        mean = Fraction(self.total, self.n)
        variance = (Fraction(self.total_square, self.n) - mean * mean)
        variance *= Fraction(self.n, self.n - 1) if self.n > 1 else 0
        return {
            "mean": packed(mean),
            "mean_over_W": float(mean / scale),
            "empirical_se_over_W": (math.sqrt(float(variance / self.n / scale**2))
                                   if self.n > 1 else None),
            "maximum_sample_over_W": self.maximum / scale,
        }


def packed(q):
    q = Fraction(q)
    return {"numerator": str(q.numerator), "denominator": str(q.denominator),
            "decimal": float(q)}


def unpack(q):
    return Fraction(int(q["numerator"]), int(q["denominator"]))


class CovarianceSampler:
    def __init__(self, N, A, U, seed=None):
        if N < 3 or N % 2 != 1 or not 0 <= A < U:
            raise ValueError("require odd N>=3 and 0<=A<U")
        self.N, self.A, self.U, self.W = N, A, U, U - A
        self.intervals = ((A, U), (A // 4, U // 4))
        self.rng = random.SystemRandom() if seed is None else random.Random(seed)
        self.factored = FactoredUniform(self.rng)
        self.narrow = 2 * self.W < U
        self.D = min(U, (8 * self.W**2 + U - 1) // U) if self.narrow else U
        # j=0 contains only d=1 and contributes nothing. Full last stratum
        # is retained; d>D returns zero rather than conditioning/reweighting.
        self.J = max(0, self.D.bit_length() - 1) if self.D >= 3 else 0
        self.counts = Counter()
        self.bounds = self._bounds()

    def _bounds(self):
        off = [0, 0, 0]
        for j in range(1, self.J + 1):
            dlo = 1 << j
            na, nb = (multiplier_upper(A, U, dlo) for A, U in self.intervals)
            pairs = (na * (na - 1), nb * (nb - 1), na * nb) if self.narrow else (
                na * na, nb * nb, na * nb)
            for i, p in enumerate(pairs):
                off[i] = max(off[i], self.J * dlo * p)
        if self.narrow:
            for i, (A, U) in enumerate(self.intervals):
                off[i] += odd_interval(A + 1, U)[1]
        return off

    def diagonal(self, A, U):
        first, count = odd_interval(A + 1, U)
        if not count:
            return 0
        r = pick_odd(self.rng, first, count)
        self.counts["diagonal_candidates"] += 1
        if math.isqrt(r)**2 == r or math.gcd(r, self.N) != 1:
            return 0
        self.counts["gcd_coins"] += 1
        return count * gcd_coin(self.rng, r)

    def core_terms(self):
        if not self.J:
            return [0, 0, 0]
        j = self.rng.randrange(1, self.J + 1)
        d, primes = self.factored.dyadic(j)
        self.counts["core_proposals"] += 1
        if (d > self.D or d <= 1 or d % 2 == 0
                or len(primes) != len(set(primes)) or math.gcd(d, self.N) != 1):
            return [0, 0, 0]
        self.counts["valid_cores"] += 1
        fa, na = multipliers(*self.intervals[0], d)
        fb, nb = multipliers(*self.intervals[1], d)
        base = self.J * (1 << j)
        out = [0, 0, 0]
        for idx, (first, count) in enumerate(((fa, na), (fb, nb))):
            if count < (2 if self.narrow else 1):
                continue
            if self.narrow:
                h, k = distinct_odds(self.rng, first, count)
                multiplicity = count * (count - 1)
            else:
                h = pick_odd(self.rng, first, count)
                k = pick_odd(self.rng, first, count)
                multiplicity = count * count
            self.counts["gcd_coins"] += 1
            out[idx] = base * multiplicity * gcd_coin(self.rng, d * h * k)
        if na and nb:
            h, k = pick_odd(self.rng, fa, na), pick_odd(self.rng, fb, nb)
            self.counts["gcd_coins"] += 1
            out[2] = base * na * nb * gcd_coin(self.rng, d * h * k)
        return out

    def draw(self):
        out = self.core_terms()
        if self.narrow:
            for i, interval in enumerate(self.intervals):
                out[i] += self.diagonal(*interval)
        for x, bound in zip(out, self.bounds):
            assert 0 <= x <= bound, (x, bound, self.N, self.A, self.U)
        return out


def certified_draws(N, A, U, epsilon, failure):
    """Exact-rational conservative Hoeffding count, all entries eps*W.

    Decimal float inputs are interpreted through their printed decimal value.
    ln(6/eta) <= ceil(log2(6/eta)); the latter is computed with integer shifts.
    """
    eps, eta = Fraction(str(epsilon)), Fraction(str(failure))
    if eps <= 0 or not 0 < eta < 1:
        raise ValueError("epsilon>0 and 0<failure<1")
    sampler = CovarianceSampler(N, A, U, 0)
    ratio = Fraction(max(sampler.bounds, default=0), sampler.W)
    q = 6 / eta
    log_upper = max(0, q.numerator.bit_length() - q.denominator.bit_length())
    if q.numerator > (q.denominator << log_upper):
        log_upper += 1
    assert q.numerator <= q.denominator << log_upper
    bound = ratio**2 * log_upper / (2 * eps**2)
    n = max(1, (bound.numerator + bound.denominator - 1) // bound.denominator)
    return {"draws": n, "epsilon": str(eps), "failure": str(eta),
            "log_upper": log_upper, "per_entry_range": sampler.bounds,
            "max_range_over_W": float(ratio),
            "guarantee": "Each covariance entry has additive error <=epsilon*W simultaneously."}


def clipped_lambda(b, c):
    """Minimize a-2*lambda*c+lambda^2*b on [0,2]; take 2 on a flat tie."""
    return min(Fraction(2), max(Fraction(0), c / b)) if b else Fraction(2)


def estimate_covariance(N, A, U, draws, seed=None):
    if not isinstance(draws, int) or draws <= 0:
        raise ValueError("draws must be a positive integer")
    started = time.perf_counter()
    sampler = CovarianceSampler(N, A, U, seed)
    stats = [IntegerStats() for _ in range(3)]
    for _ in range(draws):
        for st, x in zip(stats, sampler.draw()):
            st.add(x)
    entries = [st.summary(sampler.W) for st in stats]
    a, b, c = (Fraction(st.total, st.n) for st in stats)
    lam = clipped_lambda(b, c)
    return {
        "N": N, "A": A, "U": U, "W": sampler.W, "draws": draws, "seed": seed,
        "mode": "narrow_diagonal_split" if sampler.narrow else "macroscopic_all_pairs",
        "core_cap": sampler.D, "strata": sampler.J,
        "entries": dict(zip(("var_raw", "var_child", "cov_raw_child"), entries)),
        "lambda_hat": packed(lam), "estimated_variance_at_lambda_hat": packed(a-2*lam*c+lam*lam*b),
        "per_draw_ranges": sampler.bounds,
        "counters": dict(sampler.counts | sampler.factored.counts),
        "elapsed_seconds": time.perf_counter() - started,
    }


def compare(result, reference):
    a = unpack(reference["raw_variance"])
    vt = unpack(reference["control_variance"])
    arc = unpack(reference["raw_control_covariance"])
    c = (a - arc) / 2
    b = (vt - a + 4*c) / 4
    lam = clipped_lambda(b, c)
    opt = a - 2*lam*c + lam*lam*b
    lamhat = unpack(result["lambda_hat"])
    actual = a - 2*lamhat*c + lamhat*lamhat*b
    comparisons = {}
    for key, exact in zip(("var_raw", "var_child", "cov_raw_child"), (a,b,c)):
        row = result["entries"][key]
        error = float((unpack(row["mean"]) - exact) / result["W"])
        se = row["empirical_se_over_W"]
        comparisons[key] = {"exact": packed(exact), "error_over_W": error,
                            "error_in_empirical_SE": error/se if se else None}
    return {
        "entries": comparisons, "lambda_exact": packed(lam),
        "optimal_variance_exact": packed(opt),
        "variance_fixed_lambda_2_exact": packed(vt),
        "variance_at_lambda_hat_exact": packed(actual),
        "excess_variance_from_lambda_hat_over_W": float((actual-opt)/result["W"]),
    }


def validate_factored_sampler():
    rng = random.Random(20261212999)
    source = FactoredUniform(rng)
    histograms = {}
    for j in range(1, 13):
        hist = Counter()
        for _ in range(256):
            value, primes = source.dyadic(j)
            assert 1 << j <= value < 1 << (j+1)
            assert math.prod(primes) == value
            assert all(proved_prime(p) for p in primes)
            hist[value] += 1
        histograms[str(j)] = {"draws": 256, "distinct_outputs": len(hist),
                              "min": min(hist), "max": max(hist)}
    return {"checks_passed": 3072, "strata": histograms, "counters": dict(source.counts)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--calibrate", action="store_true")
    parser.add_argument("--N", type=int)
    parser.add_argument("--A", type=int)
    parser.add_argument("--U", type=int)
    parser.add_argument("--draws", type=int, default=32768)
    parser.add_argument("--seed", type=int, default=None,
                        help="Omit for SystemRandom; supply for reproducible illustrative runs.")
    args = parser.parse_args()
    if not args.calibrate:
        if None in (args.N,args.A,args.U):
            parser.error("provide --calibrate or --N --A --U")
        print(json.dumps(estimate_covariance(args.N,args.A,args.U,args.draws,args.seed),indent=2))
        return
    assert sha(ROOT/"PLAN.md") == PLAN_SHA
    assert sha(ROOT/"cases.json") == CASES_SHA
    cases = json.loads((ROOT/"cases.json").read_text())
    reference_present = Path(cases["reference_path"]).exists()
    if reference_present:
        assert sha(cases["reference_path"]) == cases["reference_sha256"]
    started = time.perf_counter()
    validation = validate_factored_sampler()
    output = {"source_sha256":sha(__file__), "plan_sha256":PLAN_SHA, "cases_sha256":CASES_SHA,
              "reference_sha256":cases["reference_sha256"],
              "external_reference_present_and_checked":reference_present,
              "revision_sha256":sha(ROOT/"REVISION.md"), "python":platform.python_version(),
              "flint":flint.__version__, "validation":validation, "cases":[]}
    for case in cases["cases"]:
        result = estimate_covariance(case["N"],case["A"],case["U"],case["samples"],case["seed"])
        result["name"] = case["name"]
        result["comparison"] = compare(result,case["reference"])
        result["conservative_certificate_not_run"] = certified_draws(
            case["N"],case["A"],case["U"],0.05,0.05)
        output["cases"].append(result)
        print(json.dumps({"completed":case["name"],"seconds":result["elapsed_seconds"],
              "lambda_hat":result["lambda_hat"]["decimal"],
              "lambda_exact":result["comparison"]["lambda_exact"]["decimal"],
              "errors_over_W":{k:v["error_over_W"] for k,v in result["comparison"]["entries"].items()}}),
              flush=True)
    output["elapsed_seconds"] = time.perf_counter()-started
    output["primality_cache"] = proved_prime.cache_info()._asdict()
    (ROOT/"results.json").write_text(json.dumps(output,indent=2)+"\n")


if __name__ == "__main__":
    main()
