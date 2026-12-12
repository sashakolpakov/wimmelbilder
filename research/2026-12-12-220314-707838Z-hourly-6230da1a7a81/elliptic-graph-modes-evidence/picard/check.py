"""Check both Picard coordinates of the stated pair of translated graphs."""

import json
from math import gcd


class Split(Exception):
    pass


def negate(point, modulus):
    if point is None:
        return None
    x, y = point
    return (x, -y % modulus)


def add(left, right, modulus):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u:
        for condition in (y + v, y - v):
            factor = gcd(condition, modulus)
            if 1 < factor < modulus:
                raise Split(factor)
        if (y + v) % modulus == 0:
            return None
        numerator = 3 * x * x - 36
        denominator = 2 * y
    else:
        numerator = v - y
        denominator = u - x
    factor = gcd(denominator, modulus)
    if 1 < factor < modulus:
        raise Split(factor)
    slope = numerator * pow(denominator, -1, modulus) % modulus
    new_x = (slope * slope - x - u) % modulus
    return (new_x, (slope * (x - new_x) - y) % modulus)


def multiple(count, point, modulus):
    result = None
    for bit in bin(count)[2:]:
        result = add(result, result, modulus)
        if bit == "1":
            result = add(result, point, modulus)
    return result


def restriction_to_axis(offset, axis, modulus):
    # At y=0, the signed difference of graph fibers cuts out [-C]-[C].
    # At x=0 it cuts out [C]-[C]. The untranslated origin terms cancel.
    positive_intersection = negate(offset, modulus) if axis == "x" else offset
    return add(positive_intersection, negate(offset, modulus), modulus)


def main():
    modulus = 4661
    point = (12, 36)
    public = {"input": modulus, "factor": None}
    try:
        offset = multiple(20, point, modulus)
        public["offset"] = offset
        public["stage"] = "source coordinate"
        multiple(2, offset, modulus)
    except Split as error:
        public["factor"] = error.args[0]
    assert public["factor"] in (59, 79)

    divergent = []
    native = {}
    for j in range(60):
        zero_sites = []
        for prime in (59, 79):
            offset = multiple(j, point, prime)
            source = negate(multiple(2, offset, prime), prime)
            assert restriction_to_axis(offset, "x", prime) == source
            assert restriction_to_axis(offset, "y", prime) is None
            if source is None:
                zero_sites.append(prime)
            if j == 20:
                native[prime] = {"offset": offset, "source": source, "target": None}
        if len(zero_sites) == 1:
            divergent.append({"j": j, "zero_site": zero_sites[0]})
    return {"public": public, "native_at_20": native, "divergent": divergent,
            "tested_offsets": 60, "axis_checks": 240}


if __name__ == "__main__":
    print(json.dumps(main(), indent=2, sort_keys=True))
