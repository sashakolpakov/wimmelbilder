#!/usr/bin/env python3
"""Precommitted finite Jacobi two-scale check; no manuscript/code imports."""
from __future__ import annotations

import hashlib
import json
import math
import platform
import random
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIXTURES_HASH = "aeadd288ded9b45af5a3e4f65042e52b9eacd117aef582096d0d212f95ffda63"
PLAN_HASH = "c840c11ca274339b50489248bca10c08f0eb12fc1fbbe1342223b3275464b682"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def is_prime(n):
    if n < 2:
        return False
    return all(n % d for d in range(2, math.isqrt(n) + 1))


def factors(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def jacobi(a, n):
    """Independent Euclidean algorithm, with no factorization of n."""
    assert n > 0 and n % 2 == 1
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        a, n = n, a
        if a % 4 == n % 4 == 3:
            sign = -sign
        a %= n
    return sign if n == 1 else 0


def candidates(lo, hi, scale=1):
    return [r for r in range(max(1, (lo + scale - 1) // scale), hi // scale + 1)
            if r % 2 and math.isqrt(r) ** 2 != r]


def packed(q):
    q = Fraction(q)
    return {"numerator": str(q.numerator), "denominator": str(q.denominator),
            "decimal": float(q)}


def window_list(X, tiny=None):
    if tiny is not None:
        return tiny
    lo = 7 * X // 8
    return [{"name": "wide", "lo": (X + 1) // 2, "hi": X},
            {"name": "lower", "lo": (X + 1) // 2, "hi": 3 * X // 4},
            {"name": "upper_narrow", "lo": lo,
             "hi": min(X, lo + max(8, X // 32) - 1)}]


def prepare(fixture, tiny=False):
    p, q = fixture["p"], fixture["q"]
    assert is_prime(p) and is_prime(q) and p < q <= 2 * p
    N, X = p * q, math.isqrt(p * q)
    windows = window_list(X, fixture["windows"] if tiny else None)
    all_r = set()
    for w in windows:
        assert (X + 1) // 2 <= w["lo"] <= w["hi"] <= X
        w["raw_candidates"] = candidates(w["lo"], w["hi"])
        w["child_candidates"] = candidates(w["lo"], w["hi"], 4)
        all_r.update(w["raw_candidates"])
        all_r.update(w["child_candidates"])
    all_r = sorted(all_r)
    meta = {}
    period = 1
    for r in all_r:
        ext = {v: e for v, e in factors(r).items() if N % v != 0}
        rad = math.prod(ext)
        core = math.prod(v for v, e in ext.items() if e % 2)
        mean = Fraction(math.prod(v - 1 for v in ext), rad) if core == 1 else Fraction(0)
        meta[r] = {"rad": rad, "core": core, "primes": set(ext), "mean": mean}
        period = math.lcm(period, rad)
    return N, X, windows, all_r, meta, period


def exact_moments(w, meta, N):
    raw, child = set(w["raw_candidates"]), set(w["child_candidates"])
    weights = {r: (int(r in raw), int(r in raw) - 2 * int(r in child))
               for r in sorted(raw | child)}
    means = [sum((Fraction(weights[r][i]) * meta[r]["mean"] for r in weights), Fraction())
             for i in range(2)]
    groups = defaultdict(list)
    for r in weights:
        groups[meta[r]["core"]].append(r)
    second = [[Fraction(0) for _ in range(2)] for _ in range(2)]
    cache = {}
    nonzero_pairs = 0
    for group in groups.values():
        for ri, r in enumerate(group):
            for s in group[ri:]:
                # Explicit gcd/LCM pair formula; repeated prime powers affect only core parity.
                ar, az = meta[r]["rad"], meta[s]["rad"]
                lcm = ar * az // math.gcd(ar, az)
                if lcm not in cache:
                    phi = lcm
                    for prime in meta[r]["primes"] | meta[s]["primes"]:
                        phi = phi // prime * (prime - 1)
                    cache[lcm] = Fraction(phi, lcm)
                pair = cache[lcm]
                nonzero_pairs += 1
                for i in range(2):
                    for j in range(2):
                        coeff = weights[r][i] * weights[s][j]
                        if r != s:
                            coeff += weights[s][i] * weights[r][j]
                        second[i][j] += coeff * pair
    native = sum(w["lo"] <= v <= w["hi"] for v in factors(N))
    assert means == [Fraction(native), Fraction(native)]
    assert not any(w["lo"] <= 4 * v <= w["hi"] for v in factors(N))
    var = [second[i][i] - means[i] ** 2 for i in range(2)]
    width = w["hi"] - w["lo"] + 1
    record = {"raw_mean": packed(means[0]), "control_mean": packed(means[1]),
              "raw_second": packed(second[0][0]), "control_second": packed(second[1][1]),
              "raw_control_product": packed(second[0][1]),
              "raw_variance": packed(var[0]), "control_variance": packed(var[1]),
              "raw_control_covariance": packed(second[0][1] - means[0] * means[1]),
              "native_prime_count": native, "nonzero_unordered_pairs": nonzero_pairs,
              "width": width, "raw_variance_over_width": float(var[0] / width),
              "control_variance_over_width": float(var[1] / width),
              "control_over_raw_variance": float(var[1] / var[0]) if var[0] else None}
    return record, means, second, var


def sample_summary(hist, size, exact_mean, exact_var):
    out = {}
    for i, name in enumerate(("raw", "control")):
        sums = [sum(count * pair[i] ** power for pair, count in hist.items())
                for power in range(1, 5)]
        mean = Fraction(sums[0], size)
        second = Fraction(sums[1], size)
        variance = (second - mean * mean) * Fraction(size, size - 1)
        central4 = (Fraction(sums[3], size) - 4 * mean * Fraction(sums[2], size)
                    + 6 * mean * mean * second - 3 * mean ** 4)
        se_mean = math.sqrt(float(exact_var[i]) / size)
        se_variance = math.sqrt(max(0.0, float(central4 - variance ** 2) / size))
        out[name] = {"mean": packed(mean), "unbiased_variance": packed(variance),
                     "sample_central_fourth": packed(central4),
                     "mean_z_diagnostic": float(mean - exact_mean[i]) / se_mean if se_mean else None,
                     "variance_se_diagnostic": se_variance,
                     "variance_difference_in_empirical_se": float(variance - exact_var[i]) / se_variance
                     if se_variance else None}
    out["paired_histogram"] = [{"raw": a, "control": c, "count": count}
                               for (a, c), count in sorted(hist.items())]
    return out


def run_fixture(fixture, tiny=False):
    started = time.perf_counter()
    N, X, windows, all_r, meta, period = prepare(fixture, tiny)
    exact = [exact_moments(w, meta, N) for w in windows]
    histograms = [Counter() for _ in windows]
    rng = random.Random(fixture.get("seed", 0))
    size = period if tiny else fixture["samples"]
    native_checks = 0
    for draw in range(size):
        k = draw if tiny else rng.randrange(period)
        H = 1 + N * k
        readings = {r: jacobi(H, r) for r in all_r}
        assert jacobi(H, fixture["p"]) == jacobi(H, fixture["q"]) == 1
        native_checks += 2
        for w, hist in zip(windows, histograms):
            raw = sum(readings[r] for r in w["raw_candidates"])
            child = sum(readings[r] for r in w["child_candidates"])
            hist[(raw, raw - 2 * child)] += 1
    for w, hist, (record, means, second, var) in zip(windows, histograms, exact):
        w["exact"] = record
        w["direct"] = sample_summary(hist, size, means, var)
        if tiny:
            for i in range(2):
                assert Fraction(sum(v[i] * n for v, n in hist.items()), size) == means[i]
                for j in range(2):
                    assert Fraction(sum(v[i] * v[j] * n for v, n in hist.items()), size) == second[i][j]
            w["exhaustive_exact_agreement"] = True
    result = {"name": fixture["name"], "N": N, "p": fixture["p"], "q": fixture["q"],
              "X": X, "period": str(period), "period_bits": period.bit_length(),
              "samples_or_exhaustive_count": size, "seed": None if tiny else fixture["seed"],
              "exhaustive": tiny, "native_unit_checks_passed": native_checks,
              "windows": windows, "elapsed_seconds": time.perf_counter() - started}
    print(json.dumps({"completed": fixture["name"], "N": N, "period_bits": period.bit_length(),
                      "draws": size, "seconds": result["elapsed_seconds"],
                      "variance_pairs": [[w["name"], w["exact"]["raw_variance"]["decimal"],
                                          w["exact"]["control_variance"]["decimal"]]
                                         for w in windows]}), flush=True)
    return result


def main():
    assert sha(ROOT / "fixtures.json") == FIXTURES_HASH
    assert sha(ROOT / "PLAN.md") == PLAN_HASH
    assert not any((ROOT / name).exists() for name in ("results.json", "receipt.md", "hashes.json"))
    fixture = json.loads((ROOT / "fixtures.json").read_text())
    started = time.perf_counter()
    results = {"schema_version": 1, "python": sys.version, "platform": platform.platform(),
               "source_sha256": sha(Path(__file__)), "fixtures_sha256": FIXTURES_HASH,
               "plan_sha256": PLAN_HASH,
               "tiny": run_fixture(fixture["tiny_exhaustive"], tiny=True),
               "fixtures": [run_fixture(f) for f in fixture["semiprimes"]]}
    results["elapsed_seconds"] = time.perf_counter() - started
    with (ROOT / "results.json").open("x") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    rows = []
    for f in [results["tiny"]] + results["fixtures"]:
        for w in f["windows"]:
            e, d = w["exact"], w["direct"]
            rows.append(f'| {f["name"]} | {w["name"]} [{w["lo"]},{w["hi"]}] | '
                        f'{e["raw_mean"]["decimal"]:.0f} | {e["raw_variance"]["decimal"]:.6f} | '
                        f'{e["control_variance"]["decimal"]:.6f} | '
                        f'{d["raw"]["unbiased_variance"]["decimal"]:.6f} | '
                        f'{d["control"]["unbiased_variance"]["decimal"]:.6f} |')
    receipt = ('# Finite Jacobi two-scale check receipt\n\n'
               'All precommitted fixtures completed. Native unit readings and exact means passed. '
               'The tiny complete-period enumeration agreed exactly with every first, second and mixed moment. '
               'The three larger fixtures used only the frozen seeds and draw counts.\n\n'
               '| Fixture | Inclusive I | Exact mean (both) | Exact raw variance | Exact control variance | '
               'Direct raw variance | Direct control variance |\n'
               '|---|---|---:|---:|---:|---:|---:|\n' + '\n'.join(rows) + '\n\n'
               'Direct variances are unbiased sample estimates for the larger fixtures. For the exhaustive '
               'tiny fixture that displayed estimator has the usual finite-population n/(n-1) factor; '
               'the exact population moments were separately asserted equal as rational numbers. '
               'Full fractions, sample histograms, periods, diagnostic z-scores and metadata are in results.json.\n\n'
               'This checks finite instances only. It does not establish an asymptotic variance bound or a '
               'target-time arithmetic supplier. No performance extrapolation or manuscript change was made.\n\n'
               'Reproduction: python3 /tmp/jacobi-two-scale-review/check.py, after copying the three input '
               'files to a fresh directory (outputs are exclusive and cannot be overwritten).\n')
    with (ROOT / "receipt.md").open("x") as f:
        f.write(receipt)
    hashes = {p.name: {"bytes": p.stat().st_size, "sha256": sha(p)}
              for p in sorted(ROOT.iterdir()) if p.is_file()}
    with (ROOT / "hashes.json").open("x") as f:
        json.dump(hashes, f, indent=2)
        f.write("\n")
    print(json.dumps({"complete": True, "total_seconds": results["elapsed_seconds"],
                      "results_sha256": sha(ROOT / "results.json"),
                      "receipt_sha256": sha(ROOT / "receipt.md")}), flush=True)


if __name__ == "__main__":
    main()
