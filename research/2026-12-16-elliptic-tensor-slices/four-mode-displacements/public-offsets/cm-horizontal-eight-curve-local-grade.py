"""Count exact rational targets on two controls after the blind window search sealed."""
from fractions import Fraction
from hashlib import sha256, shake_256
from itertools import combinations
from math import isqrt, log2
from pathlib import Path
import json

from flint import fmpz, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx

from cm_horizontal_registered_traces import compile_traces


HERE = Path(__file__).resolve().parent
SEAL = "60fb82345d50315891a323cb137ce7799231a60ad69659679073db738e1f16f2"
WIDTH = 8193


def small_prime(role, excluded=0):
    # Reproduce the grading keys used by torsor-affine-center-menu.py.
    for trial in range(20000):
        key = f"torsor-affine-center-menu-v1/24/0/{role}/{trial}".encode()
        word = int.from_bytes(shake_256(key).digest(3))
        candidate = (word % 2**23) | 2**23 | 1
        if candidate != excluded and fmpz(candidate).is_prime():
            return candidate
    raise ArithmeticError("key generation exhausted")


def local_root_set(r, values, H):
    ring = fmpz_mod_poly_ctx(r)
    scalar_ring = fmpz_mod_ctx(r)
    x = ring.gen()
    linear_union = ring.one()
    for choice in combinations(values, 4):
        value = sum(choice, ring(0))
        rows = []
        for _ in range(H.degree()):
            rows.append([int(value[k]) for k in range(H.degree())])
            value = (value*x) % H
        characteristic = fmpz_mod_mat(rows, scalar_ring).charpoly()
        linear = characteristic.gcd(x.pow_mod(r, characteristic) - x)
        common = linear_union.gcd(linear)
        quotient, remainder = divmod(linear, common)
        assert remainder == 0
        linear_union *= quotient
    roots = [int(z) for z, multiplicity in linear_union.roots() if multiplicity == 1]
    assert len(set(roots)) == linear_union.degree()
    return sorted(roots)


def interval_union(r, roots, centers):
    span = (WIDTH - 1) // 2
    intervals = []
    for target in roots:
        for center in centers:
            lo = (target - center - span) % r
            hi = lo + WIDTH
            intervals.append((lo, min(hi, r)))
            if hi > r:
                intervals.append((0, hi - r))
    length = end = 0
    for lo, hi in sorted(intervals):
        length += max(0, hi - max(lo, end))
        end = max(end, hi)
    return length


def log_odds(prob):
    """Round before public output; an exact fraction can disclose a native prime."""
    return round(log2(prob.numerator) - log2(prob.denominator), 1) if prob else None


def evaluate(row, primes):
    n, h = int(row["n"]), row["class_number"]
    p, q = primes
    assert h == 17 and 1 < p < q and p*q == n
    assert all(fmpz(r).is_prime() for r in primes)
    result = {"label": row["label"], "n": str(n), "D": row["D"], "native": []}
    levels = {}
    for r in primes:
        comp = compile_traces(r, row["H"], row["neighbor_sum"], row["neighbor_product"])
        ring = fmpz_mod_poly_ctx(r)
        x, H = ring.gen(), comp["H"]
        fixed_j = H.gcd(x.pow_mod(r, H) - x).degree()
        axis = {"prime_bits": r.bit_length(), "D_symbol": int(fmpz(row["D"]).jacobi(r)),
                "fixed_j": fixed_j}
        by_view = {}
        for name in ("original", "doubled"):
            by_view[name] = set(local_root_set(r, comp[name], H))
            assert len(by_view[name]) == 70*fixed_j
        axis["shared_targets"] = len(by_view["original"] & by_view["doubled"])
        by_view["either"] = by_view["original"] | by_view["doubled"]
        for name, roots in by_view.items():
            zero_count = interval_union(r, roots, [0])
            pair_count = interval_union(r, roots, [0, isqrt(n)])
            span = (WIDTH-1)//2
            assert not any(min((z-c) % r, (c-z) % r) <= span
                           for z in roots for c in (0, isqrt(n)))
            axis[name] = {"rational_targets": len(roots), "one_window_translates": zero_count,
                          "two_window_translates": pair_count}
            levels[r, name] = len(roots), pair_count
        result["native"].append(axis)
    result["log2_odds_rounded"] = {}
    for name in ("original", "doubled", "either"):
        count_p, hit_p = levels[p, name]
        count_q, hit_q = levels[q, name]
        a, b = Fraction(count_p, p), Fraction(count_q, q)
        u, v = Fraction(hit_p, p), Fraction(hit_q, q)
        # Both current fixtures have one completely silent axis. The union
        # over both coordinate views then also has precisely this proper rate.
        assert not (a and b)
        result["log2_odds_rounded"][name] = {
            "proper_single_scalar": log_odds(a+b-2*a*b),
            "two_window_any_nonunit": log_odds(u+v-u*v),
            "two_window_proper_lower": log_odds(u+v-2*u*v),
            "simple_union_upper": log_odds(min(Fraction(1), 2*WIDTH*(a+b)))}
    return result


def main():
    sealed = (HERE / "cm-horizontal-eight-curve-window.json").read_bytes()
    assert sha256(sealed).hexdigest() == SEAL
    blind = json.loads(sealed)["rows"]
    assert set(blind) == {"fresh-24-00", "matched-hard-0", "hard-0"}
    raw = (HERE / "cm-horizontal-orbit-section.jsonl").read_bytes()
    assert sha256(raw).hexdigest() == "979fad574e2eaddd4528d42bfa6f9cc80f17c13749a669f172a3625db940ca1e"
    rows = {r["label"]: r for line in raw.splitlines()[1:]
            if (r := json.loads(line))["class_number"] == 17}
    generated = json.loads((HERE / "six-isogeny-neighbor-generated-keys.json").read_text())
    first = small_prime(0)
    keys = {"fresh-24-00": sorted((first, small_prime(1, first))),
            "matched-hard-0": sorted(map(int, generated["matched-hard-0"]))}
    census = []
    for label, primes in keys.items():
        record = evaluate(rows[label], primes)
        census.append(record)
        for axis in record["native"]:
            print(label, axis["D_symbol"], axis["fixed_j"],
                  axis["original"]["rational_targets"], axis["doubled"]["rational_targets"],
                  flush=True)
    unknown = blind["hard-0"]
    unique = {}
    for name, model in unknown["models"].items():
        data = model["eight_curve"]["distinctness"]
        unique[name] = data["geometric_roots"] == 1190 and data["gcd_degree"] == 0
    public = {"label": "hard-0", "n": unknown["n"], "degrees": [1190, 1190],
              "squarefree": unique, "source": "blind derivative grade only"}
    result = {"blind_seal": SEAL, "window_width": WIDTH,
              "known_control_grades": census, "unknown_public_only": public}
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
