"""Count the native regular preimages of the frozen eight-curve right section."""
import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path
from runpy import run_path

from flint import fmpz, fmpz_mod_poly_ctx

from cm_horizontal_registered_traces import compile_traces


HERE = Path(__file__).resolve().parent
CROSS_SEAL = "c6606b2a75c7ac547932c834991292858a5894736b40263583b55816e570f673"
LEFT_SEAL = "60fb82345d50315891a323cb137ce7799231a60ad69659679073db738e1f16f2"
BASE_SEAL = "979fad574e2eaddd4528d42bfa6f9cc80f17c13749a669f172a3625db940ca1e"
GRADE = run_path(str(HERE / "cm-horizontal-eight-curve-local-grade.py"))
RIGHT = run_path(str(HERE / "cm-horizontal-cross-center.py"))


def sealed(name, digest):
    data = (HERE / name).read_bytes()
    assert sha256(data).hexdigest() == digest
    return data


def linear_roots(poly, x, prime):
    if poly.is_zero():
        raise ValueError("identically zero target equation")
    if poly.degree() == 0:
        return set()
    linear = poly.gcd(x.pow_mod(prime, poly) - x)
    roots = {int(a) for a, multiplicity in linear.roots() if multiplicity == 1}
    assert len(roots) == linear.degree()
    return roots


def native(r, n, row):
    ring = fmpz_mod_poly_ctx(r)
    x = ring.gen()
    comp = compile_traces(r, row["H"], row["neighbor_sum"], row["neighbor_product"])
    j_fixed = linear_roots(comp["H"], x, r)
    targets = set()
    linear_targets = set()
    for j in j_fixed:
        values = [int(f(j)) for f in comp["doubled"]]
        targets.update(sum(choice) % r for choice in combinations(values, 4))
        linear_values = [int(f(j)) for f in comp["original"]]
        linear_targets.update(sum(choice) % r for choice in combinations(linear_values, 4))
    # The sealed degree-1190 left polynomial is squarefree. Frobenius fixes
    # a target only if it fixes that target's labeled anchor and subset.
    assert len(targets) == len(linear_targets) == 70 * len(j_fixed)

    views, guard = RIGHT["right_sections"](ring)
    num, den = views["doubled_eight"]
    offsets = RIGHT["OFFSETS"]
    bad = {(z - c) % r for c in offsets for z in (0, 1728)}
    assert len(bad) == 16 and linear_roots(guard, x, r) == bad
    linear_regular = {(t-sum(offsets))*pow(8,-1,r) % r for t in linear_targets} - bad
    assert den.degree() == num.degree() == 16 and num.gcd(den).degree() == 0
    # Independently reconstruct the rational map from literal point doubling.
    # Twenty checks exceed the degree of the common-denominator difference.
    for u in range(20):
        assert u not in bad
        doubled = 0
        for c in offsets:
            j = (u + c) % r
            k = j * pow(j - 1728, -1, r) % r
            f = (8 - 8*k) % r
            px, py, a = 2*f % r, f*f % r, -3*k*f*f % r
            assert (py**2 - px**3 - a*px + 2*k*f**3) % r == 0
            slope = (3*px**2 + a) * pow(2*py, -1, r) % r
            doubled += slope*slope - 2*px
        assert (int(den(u))*doubled - int(num(u))) % r == 0
    all_good = set()
    rejected = 0
    histogram = Counter()
    for target in targets:
        roots = linear_roots(num - target*den, x, r)
        rejected += len(roots & bad)
        good = roots - bad
        assert all(int(den(z)) and int(num(z)) == target*int(den(z)) % r for z in good)
        assert all_good.isdisjoint(good)
        histogram[len(good)] += 1
        all_good.update(good)
    assert len(all_good) == sum(k*v for k, v in histogram.items())
    centers = [0, isqrt(n)]
    coverage = GRADE["interval_union"](r, all_good, centers)
    assert not any(min((z-c) % r, (c-z) % r) <= 4096 for c in centers for z in all_good)
    return {
        "D_symbol": int(fmpz(row["D"]).jacobi(r)),
        "regular_target_histogram": dict(sorted(histogram.items())),
        "distinct_left_targets": len(targets), "distinct_right_preimages": len(all_good),
        "original_linear_regular_preimages": len(linear_regular),
        "singular_finite_preimages_removed": rejected,
        "exceptional_right_addresses": len(bad), "two_window_covered_translates": coverage,
        "native_prime_bits": r.bit_length()
    }


def grade(row, primes):
    n = int(row["n"])
    assert len(primes) == 2 and primes[0]*primes[1] == n and primes[0] < primes[1]
    assert all(fmpz(r).is_prime() for r in primes)
    axes = [native(r, n, row) for r in primes]
    assert sorted(a["distinct_left_targets"] for a in axes) == [0, 70]
    active = next(i for i, a in enumerate(axes) if a["distinct_left_targets"])
    r, s = primes[active], primes[1-active]
    axis = axes[active]
    other_regular = 1-Fraction(axes[1-active]["exceptional_right_addresses"], s)
    hit = Fraction(axis["distinct_right_preimages"], r)
    pair = Fraction(axis["two_window_covered_translates"], r)
    coarse = GRADE["log_odds"]
    return {"label": row["label"], "native": axes,
            "log2_probabilities_rounded": {
                "single_address_native": coarse(hit),
                "single_address_regular_at_both": coarse(hit*other_regular),
                "two_windows_regular_lower": coarse(pair*other_regular),
                "two_windows_native_upper": coarse(pair)}}


def main():
    cross = json.loads(sealed("cm-horizontal-cross-center.json", CROSS_SEAL))
    assert {v["label"] for v in cross} == {"fresh-24-00","matched-hard-0","hard-0"}
    assert all(len(v["windows"]) == 2 and all("doubled_eight" in w["hits"]
               for w in v["windows"]) for v in cross)
    left = json.loads(sealed("cm-horizontal-eight-curve-window.json", LEFT_SEAL))["rows"]
    raw = sealed("cm-horizontal-orbit-section.jsonl", BASE_SEAL)
    rows = {v["label"]: v for line in raw.splitlines()[1:]
            if (v := json.loads(line))["class_number"] == 17}
    for v in cross:
        assert v["n"] == rows[v["label"]]["n"] == left[v["label"]]["n"]
        for model in ("original", "doubled"):
            distinct = left[v["label"]]["models"][model]["eight_curve"]["distinctness"]
            assert distinct["geometric_roots"] == 1190 and distinct["gcd_degree"] == 0
    # Only after the two complete blind seals and source checksum match.
    known = json.loads((HERE / "six-isogeny-neighbor-generated-keys.json").read_text())
    p0 = GRADE["small_prime"](0)
    control_primes = {"fresh-24-00": sorted((p0, GRADE["small_prime"](1, p0))),
                      "matched-hard-0": sorted(map(int, known["matched-hard-0"]))}
    tests = [grade(rows[label], primes) for label, primes in control_primes.items()]
    print(json.dumps({"blind_sha256": CROSS_SEAL, "known_control_grades": tests,
                      "grader_sha256": sha256(Path(__file__).read_bytes()).hexdigest()},
                     indent=2))


if __name__ == "__main__":
    main()
