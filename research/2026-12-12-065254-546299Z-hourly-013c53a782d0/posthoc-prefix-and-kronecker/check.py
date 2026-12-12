#!/usr/bin/env python3
"""Explicitly post-hoc exact prefix/Kronecker extension; original run untouched."""
import hashlib
import json
import math
import platform
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PINS = {"fixtures.json": "bbb64be7cd824b88cd8efd529f31e0fb02a83d2634f96c817667b9b4e3187868",
        "PLAN.md": "57178a9adddcd42e55ce69fde44849702d87fe4429f93745de2ad064d5c176fa"}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def factors(n):
    out, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def jacobi(a, n):
    assert n > 0 and n % 2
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


def kronecker_odd_numerator(H, r):
    assert H % 2 and r > 0
    sign = 1
    while r % 2 == 0:
        if H % 8 in (3, 5):
            sign = -sign
        r //= 2
    return sign * jacobi(H, r)


def pack(x):
    x = Fraction(x)
    return {"numerator": str(x.numerator), "denominator": str(x.denominator), "decimal": float(x)}


def cand(lo, hi, all_denominators, scale=1):
    return [r for r in range(max(1, (lo + scale - 1) // scale), hi // scale + 1)
            if (all_denominators or r % 2) and math.isqrt(r) ** 2 != r]


def windows(X):
    lo = 7 * X // 8
    return [("wide", (X + 1) // 2, X),
            ("lower", (X + 1) // 2, 3 * X // 4),
            ("upper_narrow", lo, min(X, lo + max(8, X // 32) - 1))]


def make_case(name, lo, hi, all_denominators):
    raw = set(cand(lo, hi, all_denominators))
    child = set(cand(lo, hi, all_denominators, 4))
    coeff = {r: [int(r in raw), int(r in raw) - 2 * int(r in child)]
             for r in sorted(raw | child)}
    if all_denominators:
        assert {4 * r for r in child} == {r for r in raw if r % 4 == 0}
        for r, v in coeff.items():
            v.append((1 - 2 * int(r % 4 == 0)) if r in raw else 0)
    return {"name": name, "lo": lo, "hi": hi, "raw": sorted(raw),
            "child": sorted(child), "coeff": coeff, "all_denominators": all_denominators}


def metadata(N, candidates, all_denominators):
    out, period = {}, 1
    for r in candidates:
        fs = factors(r)
        two = fs.pop(2, 0)
        assert all_denominators or two == 0
        ext = {p: e for p, e in fs.items() if N % p}
        rad = math.prod(ext)
        key = (two % 2 if all_denominators else 0,
               math.prod(p for p, e in ext.items() if e % 2))
        mu = Fraction(math.prod(p - 1 for p in ext), rad) if key == (0, 1) else Fraction()
        out[r] = (rad, key, set(ext), mu)
        period = math.lcm(period, rad)
    if all_denominators:
        period = math.lcm(period, 4)
    return out, period


def exact(case, meta, phi_cache):
    coeff = case["coeff"]
    d = 3 if case["all_denominators"] else 2
    mu = [sum((v[i] * meta[r][3] for r, v in coeff.items()), Fraction()) for i in range(d)]
    second = [[Fraction() for _ in range(d)] for _ in range(d)]
    groups = defaultdict(list)
    for r in coeff:
        groups[meta[r][1]].append(r)
    for group in groups.values():
        for idx, r in enumerate(group):
            ar, _, primes_r, _ = meta[r]
            for s in group[idx:]:
                az, _, primes_s, _ = meta[s]
                mod = ar * az // math.gcd(ar, az)
                if mod not in phi_cache:
                    phi = mod
                    for p in primes_r | primes_s:
                        phi = phi // p * (p - 1)
                    phi_cache[mod] = Fraction(phi, mod)
                pair = phi_cache[mod]
                for i in range(d):
                    for j in range(i, d):
                        weight = coeff[r][i] * coeff[s][j]
                        if r != s:
                            weight += coeff[s][i] * coeff[r][j]
                        if weight:
                            second[i][j] += weight * pair
    for i in range(d):
        for j in range(i):
            second[i][j] = second[j][i]
    variance = [second[i][i] - mu[i] ** 2 for i in range(d)]
    if case["all_denominators"]:
        assert mu[1] == mu[2] and second[1][1] == second[2][2]
        assert second[0][1] == second[0][2] and second[1][2] == second[1][1]
    return mu, second, variance


def moment_record(mu, second, variance):
    return {"means": [pack(v) for v in mu],
            "second_moments": [[pack(v) for v in row] for row in second],
            "variances": [pack(v) for v in variance],
            "control_minus_raw_variance": pack(variance[1] - variance[0])}


def histogram_moments(hist, K):
    d = len(next(iter(hist)))
    mu = [Fraction(sum(n * v[i] for v, n in hist.items()), K) for i in range(d)]
    second = [[Fraction(sum(n * v[i] * v[j] for v, n in hist.items()), K)
               for j in range(d)] for i in range(d)]
    variance = [second[i][i] - mu[i] ** 2 for i in range(d)]
    return mu, second, variance


def run_large(f):
    started = time.perf_counter()
    p, q = f["p"], f["q"]
    assert factors(p) == {p: 1} and factors(q) == {q: 1} and p < q <= 2 * p
    N, X = p * q, math.isqrt(p * q)
    out = {"name": f["name"], "N": N, "X": X, "laws": {}}
    for law, all_den in (("odd_prefix", False), ("kronecker", True)):
        cases = []
        for name, lo, hi in windows(X):
            if all_den:
                cases.append(make_case(name, lo, hi, True))
            cases.append(make_case(name + "_prefix", 1, hi, all_den))
        universe = sorted(set().union(*(set(c["coeff"]) for c in cases)))
        meta, period = metadata(N, universe, all_den)
        records, cache = [], {}
        for c in cases:
            mu, second, variance = exact(c, meta, cache)
            native = sum(c["lo"] <= prime <= c["hi"] for prime in (p, q))
            assert mu[0] == mu[1] == native
            assert variance[1] <= variance[0]
            record = {"name": c["name"], "lo": c["lo"], "hi": c["hi"],
                      "raw_candidates": c["raw"], "child_candidates": c["child"],
                      "native_mean": native, "variance_nonincrease": True,
                      "literal_folded_moments_agree": True if all_den else None,
                      "exact": moment_record(mu, second, variance)}
            records.append(record)
        out["laws"][law] = {"period": str(period), "period_bits": period.bit_length(), "cases": records}
    out["elapsed_seconds"] = time.perf_counter() - started
    print(json.dumps({"complete": f["name"], "seconds": out["elapsed_seconds"],
                      "odd_prefix_variances": [[r["name"], *[v["decimal"] for v in r["exact"]["variances"]]]
                                               for r in out["laws"]["odd_prefix"]["cases"]],
                      "kronecker_window_variances": [[r["name"], *[v["decimal"] for v in r["exact"]["variances"][:2]]]
                                                     for r in out["laws"]["kronecker"]["cases"] if not r["name"].endswith("prefix")]}), flush=True)
    return out


def run_tiny(f, finite_K):
    started = time.perf_counter()
    N = f["p"] * f["q"]
    out = {"N": N, "laws": {}}
    for law, all_den in (("odd_prefix", False), ("kronecker", True)):
        cases = [make_case("original_interval", 9, 17, all_den),
                 make_case("upper_prefix", 1, 17, all_den)]
        universe = sorted(set().union(*(set(c["coeff"]) for c in cases)))
        meta, period = metadata(N, universe, all_den)
        exact_rows = [exact(c, meta, {}) for c in cases]
        hist = [Counter() for c in cases]
        finite = []
        chi2sum, identity_checks = 0, 0
        for k in range(period):
            H = 1 + (2 if all_den else 1) * N * k
            readings = {r: kronecker_odd_numerator(H, r) if all_den else jacobi(H, r)
                        for r in universe}
            assert jacobi(H, f["p"]) == jacobi(H, f["q"]) == 1
            if all_den:
                chi2sum += kronecker_odd_numerator(H, 2)
            for c, h in zip(cases, hist):
                if all_den:
                    for r in c["child"]:
                        assert readings[r] == readings[4 * r]
                        identity_checks += 1
                values = tuple(sum(v[i] * readings[r] for r, v in c["coeff"].items())
                               for i in range(3 if all_den else 2))
                if all_den:
                    assert values[1] == values[2]
                h[values] += 1
            K = k + 1
            if K in finite_K:
                finite.append({"K": K, "chi2_mean": pack(Fraction(chi2sum, K)) if all_den else None,
                               "cases": [{"name": c["name"], "moments": moment_record(*histogram_moments(h, K))}
                                         for c, h in zip(cases, hist)]})
        records = []
        for c, h, target in zip(cases, hist, exact_rows):
            observed = histogram_moments(h, period)
            assert observed == target
            if all_den or c["name"] == "upper_prefix":
                assert target[2][1] <= target[2][0]
            records.append({"name": c["name"], "exact": moment_record(*target),
                            "exhaustive_agreement": True,
                            "histogram": [{"readings": list(v), "count": n} for v, n in sorted(h.items())]})
        if all_den:
            assert chi2sum == 0
        out["laws"][law] = {"period": period, "cases": records, "finite_K": finite,
                             "termwise_identity_checks": identity_checks,
                             "full_period_chi2_mean": pack(Fraction(chi2sum, period)) if all_den else None}
        print(json.dumps({"tiny_law": law, "period": period, "exact_agreement": True,
                          "termwise_identity_checks": identity_checks}), flush=True)
    out["elapsed_seconds"] = time.perf_counter() - started
    return out


def main():
    for name, pin in PINS.items():
        assert sha(ROOT / name) == pin
    assert not any((ROOT / n).exists() for n in ("results.json", "receipt.md", "hashes.json"))
    f = json.loads((ROOT / "fixtures.json").read_text())
    started = time.perf_counter()
    results = {"status": f["status"], "source_sha256": sha(Path(__file__)), "input_pins": PINS,
               "python": sys.version, "platform": platform.platform(),
               "fixtures": [run_large(item) for item in f["semiprimes"]],
               "tiny": run_tiny(f["tiny_exhaustive"], f["finite_K"])}
    results["elapsed_seconds"] = time.perf_counter() - started
    with (ROOT / "results.json").open("x") as out:
        json.dump(results, out, indent=2)
        out.write("\n")
    rows = []
    for item in results["fixtures"]:
        for law, data in item["laws"].items():
            for c in data["cases"]:
                v = c["exact"]["variances"]
                rows.append(f'| {item["name"]} | {law} | {c["name"]} [{c["lo"]},{c["hi"]}] | '
                            f'{c["native_mean"]} | {v[0]["decimal"]:.6f} | {v[1]["decimal"]:.6f} |')
    increases = []
    for law, data in results["tiny"]["laws"].items():
        for finite in data["finite_K"]:
            for c in finite["cases"]:
                diff = c["moments"]["control_minus_raw_variance"]["decimal"]
                if diff > 0 and (law == "kronecker" or c["name"] == "upper_prefix"):
                    increases.append(f'{law}, {c["name"]}, K={finite["K"]}: variance increase {diff:.6g}')
    text = ('# POST-HOC exact prefix and Kronecker extension receipt\n\n'
            'This was explicitly planned after the original results. The original directory files were not modified.\n\n'
            'All nine odd-prefix variance comparisons and all eighteen Kronecker window/prefix comparisons passed exactly. '
            'Every exact mean equals the native-prime count. Literal and folded Kronecker moments agreed exactly.\n\n'
            '| Fixture | Law | Interval | Native mean | Raw variance | Control variance |\n'
            '|---|---|---|---:|---:|---:|\n' + '\n'.join(rows) + '\n\n'
            'Tiny N=323: exhaustive period 15015 for the odd law and 60060 for the Kronecker law. '
            'All first, second and mixed moments agreed exactly; the full-period 2-symbol mean was zero. '
            'The termwise identity was checked on every tiny Kronecker draw.\n\n'
            'Short initial k-ranges are a different law. Preselected finite-K cases with larger controlled variance:\n\n'
            + ('\n'.join('- ' + s for s in increases) if increases else '- None in the preselected finite-K cases.')
            + '\n\nAll exact fractions and finite-K mean drift are recorded in results.json. '
            'No asymptotic or performance extrapolation is made. To reproduce, copy PLAN.md, fixtures.json and '
            'check.py into a fresh directory and run that copy of check.py. Outputs are exclusive.\n')
    with (ROOT / "receipt.md").open("x") as out:
        out.write(text)
    hashes = {p.name: {"bytes": p.stat().st_size, "sha256": sha(p)} for p in sorted(ROOT.iterdir()) if p.is_file()}
    with (ROOT / "hashes.json").open("x") as out:
        json.dump(hashes, out, indent=2)
        out.write("\n")
    print(json.dumps({"complete": True, "seconds": results["elapsed_seconds"],
                      "results_sha256": sha(ROOT / "results.json"), "receipt_sha256": sha(ROOT / "receipt.md")}), flush=True)


if __name__ == "__main__":
    main()
