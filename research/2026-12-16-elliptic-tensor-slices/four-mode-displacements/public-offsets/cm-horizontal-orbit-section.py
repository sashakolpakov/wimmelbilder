"""Compile horizontal CM neighbours and test the frozen tensor sections modulo n."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
from time import monotonic
import json

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly


def reduced_form_count(d):
    count = 0
    for a in range(1, isqrt((-d) // 3) + 1):
        for b in range(-a, a + 1):
            c, remainder = divmod(b*b - d, 4*a)
            if remainder or c < a or (b < 0 and (abs(b) == a or c == a)):
                continue
            count += 1
    return count


def discriminants(h):
    for absolute in range(15, 8192, 8):
        if fmpz(absolute).moebius_mu() and reduced_form_count(-absolute) == h:
            yield -absolute


def evaluate(n, h):
    if n < 3 or n % 2 == 0 or h not in (11, 17):
        raise ValueError("expected an odd input and class number 11 or 17")
    t = int.from_bytes(sha256(f"cm-horizontal-orbit-v1|{n}".encode("ascii")).digest()) % n
    report = {"n": str(n), "class_number": h, "scalar": str(t), "proper_divisions": []}

    def record(g, stage):
        if 1 < g < n:
            cofactor, remainder = divmod(n, g)
            assert remainder == 0
            report["proper_divisions"].append([stage, str(g), str(cofactor)])

    for d in discriminants(h):
        g = gcd(-d, n)
        if 1 < g < n:
            record(g, "discriminant choice")
            return {**report, "status": "setup split"}
        if fmpz(d).jacobi(n) == -1:
            break
    else:
        return {**report, "status": "no eligible discriminant"}

    ctx = fmpz_mod_poly_ctx(n)
    x, zero, one = ctx.gen(), ctx(0), ctx(1)
    hilbert_integer = fmpz_poly.hilbert_class_poly(d)
    H = ctx(list(hilbert_integer))
    assert H.degree() == h and H[h] == 1
    report["D"] = d
    report["H"] = [str(int(c)) for c in hilbert_integer]

    def mul(a, b):
        return a.mul_mod(b, H)

    def multiplication_matrix(value):
        # Rows are the coordinates of value*x^i. Transposition preserves
        # determinant and characteristic polynomial.
        rows = []
        for _ in range(h):
            rows.append([int(value[k]) for k in range(h)])
            value = (x*value) % H
        return fmpz_mat(rows)

    def norm_gcd(value):
        return gcd(int(multiplication_matrix(value).det()), n)

    g = norm_gcd(H.derivative())
    report["discriminant_guard"] = str(g)
    if g != 1:
        record(g, "Hilbert discriminant")
        return {**report, "status": "Hilbert discriminant nonunit"}

    # Phi_2(x,Y)=Y^3+c2 Y^2+c1 Y+c0.
    c0 = x**3 - 162000*x**2 + 8748000000*x - 157464000000000
    c1 = 1488*x**2 + 40773375*x + 8748000000
    c2 = -x**2 + 1488*x - 162000
    r0 = r1 = r2 = zero
    for coeff in reversed(list(H)):
        r0, r1, r2 = ctx(int(coeff)) - mul(c0, r2), r0 - mul(c1, r2), r1 - mul(c2, r2)

    characteristic = multiplication_matrix(r2).charpoly()
    constant = int(characteristic[0]) % n
    g = gcd(constant, n)
    report["remainder_lead_guard"] = str(g)
    if g != 1:
        record(g, "quadratic leading norm")
        return {**report, "status": "quadratic leading norm nonunit"}
    inverse = one
    for i in range(h - 1, 0, -1):
        inverse = mul(inverse, r2) + int(characteristic[i]) % n
    inverse *= -pow(constant, -1, n)
    assert mul(inverse, r2) == one
    S, P = -mul(r1, inverse), mul(r0, inverse)
    remaining = c2 + S
    assert P - mul(remaining, S) == c1 and mul(remaining, P) == c0
    assert mul(-S, r2) == r1 and mul(P, r2) == r0
    report["neighbor_sum"] = [str(int(S[k])) for k in range(h)]
    report["neighbor_product"] = [str(int(P[k])) for k in range(h)]

    def extension_mul(left, right):
        a, b = left
        c, e = right
        be = mul(b, e)
        return mul(a, c) - mul(be, P), mul(a, e) + mul(b, c) + mul(be, S)

    def extension_evaluate(coeffs, value):
        acc = (zero, zero)
        for coeff in reversed(coeffs):
            u, v = extension_mul(acc, value)
            acc = (u + int(coeff), v)
        return acc

    cycle = [(x, zero), (zero, one)]
    s_coeffs = list(S)
    for a in range(1, h + 1):
        u, v = extension_evaluate(s_coeffs, cycle[a])
        old_u, old_v = cycle[a - 1]
        cycle.append((u - old_u, v - old_v))
    assert cycle[h:h+2] == cycle[:2]
    assert len({tuple(tuple(map(int, poly)) for poly in pair) for pair in cycle[:h]}) == h
    traces = []
    for a in range(1, (h + 1) // 2):
        u, v = cycle[a]
        assert (u + mul(v, S), -v) == cycle[h-a]
        traces.append(2*u + mul(v, S))
    assert sum(traces, zero) == -x-int(H[h-1])
    report["cycle_length"] = h
    report["trace_digest"] = sha256(json.dumps(
        [[str(int(val[k])) for k in range(h)] for val in traces],
        separators=(",", ":")).encode()).hexdigest()

    def test_product(name, polys):
        product = one
        for poly in polys:
            product = mul(product, poly)
        g = norm_gcd(product)
        result = {"count": len(polys), "gcd": str(g)}
        record(g, name)
        if g != 1:
            result["nonunit_constituents"] = []
            for index, poly in enumerate(polys):
                divisor = norm_gcd(poly)
                if divisor != 1:
                    result["nonunit_constituents"].append([index, str(divisor)])
                    record(divisor, f"{name}[{index}]")
        return result

    width = len(traces) // 2
    sections = [ctx(t) - sum(choice, zero) for choice in combinations(traces, width)]
    report["subset_size"] = width
    report["distinct_sections"] = len({tuple(map(int, value)) for value in sections})
    report["tensor"] = test_product("tensor", sections)
    report["trace_unary"] = test_product("trace unary", [ctx(t) - value for value in traces])
    g = gcd(int(H(t)), n)
    report["j_unary"] = str(g)
    record(g, "j unary")
    return {**report, "status": "compiled"}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("h", type=int, choices=(11, 17))
    args = parser.parse_args()
    begin = monotonic()
    result = evaluate(args.n, args.h)
    result["elapsed_seconds"] = monotonic() - begin
    print(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
