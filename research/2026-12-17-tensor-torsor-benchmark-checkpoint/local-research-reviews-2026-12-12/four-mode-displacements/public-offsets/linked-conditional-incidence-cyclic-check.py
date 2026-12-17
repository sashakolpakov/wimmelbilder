"""Exhaust a supplied cyclic-group example; no semiprime search."""
from collections import Counter
from math import gcd
import json


def census(width):
    A, B = 2 * width - 1, 2 * width * width + width
    prime, contraction = 1009, 3
    group_order = 2 * prime * contraction
    R, kernel_size = contraction, contraction
    punctures = {1, 3, 5, 7, 11, 17, 25, 101}
    indices = list(range(1, A + 1, 2))
    domain = [q for q in range(1, group_order, 2) if q not in punctures]

    def clear(v):
        return group_order // gcd(group_order, 2 * v) > B

    def target(v):
        return any((a * R - sign * b * v) % group_order == 0
                   for a in indices for b in indices for sign in (-1, 1))

    image = sorted({contraction * q % group_order for q in range(1, group_order, 2)})
    image_clear = [v for v in image if clear(v)]
    hits = {v for v in image_clear if target(v)}
    removed = Counter(contraction * q % group_order for q in punctures)
    numerator = kernel_size * len(hits) - sum(removed[v] for v in hits)
    denominator = kernel_size * len(image_clear) - sum(removed[v] for v in image_clear)
    actual_clear = [q for q in domain if clear(contraction * q % group_order)]
    actual_hits = [q for q in actual_clear if target(contraction * q % group_order)]
    primitive = sum(gcd(a, b) == 1 for a in indices for b in indices)
    assert prime > max(A * A, B)
    assert all(gcd(a, 2 * prime) == 1 for a in indices)
    assert len(hits) == 2 * primitive
    assert (len(actual_hits), len(actual_clear)) == (numerator, denominator)
    return {"width": width, "odd_index_max": A, "self_window": B,
            "group_order": group_order, "coset": "odd residue classes",
            "contraction": contraction, "kernel_size_on_even_subgroup": kernel_size,
            "contracted_doubled_origin_order": prime,
            "primitive_positive_odd_ratios": primitive,
            "distinct_signed_targets": len(hits), "punctures": sorted(punctures),
            "conditional_hit_numerator": len(actual_hits),
            "conditional_domain_denominator": len(actual_clear)}


if __name__ == "__main__":
    print(json.dumps({"cases": [census(w) for w in (1, 2, 3, 4, 8)]}, indent=2))
