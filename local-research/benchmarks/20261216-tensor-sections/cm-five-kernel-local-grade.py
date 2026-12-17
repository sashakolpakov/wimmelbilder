"""Grade local cyclic kernels of y²=x³−x after the blind search has sealed."""

import json
from math import gcd
from pathlib import Path

from flint import fmpz


HERE = Path(__file__).resolve().parent
ARMS = (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97)


def quadratic_character(value, prime):
    result = pow(value, (prime - 1) // 2, prime)
    return -1 if result == prime - 1 else result


def square_roots(value, prime):
    if quadratic_character(value, prime) != 1:
        return (0,) if value % prime == 0 else ()
    root = int(fmpz(value % prime).sqrtmod(prime))
    return tuple(sorted({root, -root % prime}))


def native_kernels(prime):
    # X² - S X + P, given by the two squared-abscissa equations.
    kernels = { (0, (-1 + 2 * root) * pow(5, -1, prime) % prime)
                for root in square_roots(-1, prime) }
    for root in square_roots(5, prime):
        prod = (2 + root) % prime
        for trace in square_roots(6 * prod - 2, prime):
            if trace:
                kernels.add((trace, prod))
    return sorted(kernels)


def verify_kernel(modulus, trace, prod):
    # Arithmetic modulo X²−trace·X+prod. All divisions in the calculation
    # below are replaced by explicit denominator unit checks.
    def multiply(left, right):
        a, b = left
        c, d = right
        return ((a*c - prod*b*d) % modulus,
                (a*d + b*c + trace*b*d) % modulus)

    def linear_combination(*terms):
        return tuple(sum(coefficient * vector[j] for coefficient, vector in terms) % modulus
                     for j in range(2))

    one, x = (1, 0), (0, 1)
    x2 = multiply(x, x)
    x3 = multiply(x2, x)
    x4 = multiply(x2, x2)
    x6 = multiply(x3, x3)
    rhs = linear_combination((1, x3), (-1, x))
    psi3 = linear_combination((3, x4), (-6, x2), (-1, one))
    psi4_y = linear_combination((1, x6), (-5, x4), (-5, x2), (1, one))
    psi5 = linear_combination((32, multiply(multiply(rhs, rhs), psi4_y)),
                              (-1, multiply(multiply(psi3, psi3), psi3)))
    assert psi5 == (0, 0)
    a = linear_combination((1, x2), (1, one))
    numerator = multiply(a, a)
    denominator = linear_combination((4, rhs))
    other = (trace, -1)
    assert numerator == multiply(other, denominator)
    assert gcd(16 * prod * (prod * prod + 2 * prod + 1 - trace * trace), modulus) == 1
    assert gcd(trace * trace - 4 * prod, modulus) == 1


def crt(a, p, b, q):
    return a + p * ((b - a) * pow(p, -1, q) % q)


def grade_row(label, n, factors):
    assert factors[0] * factors[1] == n and factors[0] != factors[1]
    if n % 4 != 3:
        return {"label": label, "n": str(n), "opposite_mod4": False}
    p, q = sorted(factors, key=lambda r: -(r % 4))
    assert (p % 4, q % 4) == (3, 1)
    eligible = [ell for ell in ARMS if quadratic_character(n, ell) == -1]
    bilateral = [ell for ell in eligible if quadratic_character(p, ell) == 1]
    row = {"label": label, "n": str(n), "opposite_mod4": True,
           "supersingular": str(p), "ordinary": str(q),
           "screened_arms": eligible, "bilateral_arms": bilateral}
    if 5 in eligible:
        lp, lq = native_kernels(p), native_kernels(q)
        assert len(lp) == (2 if 5 in bilateral else 0)
        for prime, kernels in ((p, lp), (q, lq)):
            for trace, prod in kernels:
                verify_kernel(prime, trace, prod)
        words = []
        if lp:
            assert all(trace != 0 for trace, _ in lp)
            assert len(lq) == 2 and all(trace == 0 for trace, _ in lq)
            for s1, v1 in lp:
                for s2, v2 in lq:
                    trace = crt(s1, p, s2, q)
                    prod = crt(v1, p, v2, q)
                    verify_kernel(n, trace, prod)
                    assert gcd(trace, n) == q
                    words.append({"coefficient_x": str(-trace % n), "constant": str(prod),
                                  "coefficient_gcd": str(q)})
        row["five"] = {"supersingular_lines": len(lp), "ordinary_lines": len(lq),
                       "crt_kernels": words}
    return row


def grade_cohort(rows):
    ordered = [r for r in rows if r["opposite_mod4"]]
    by_arm = {str(ell): {
        "written_eligible": sum(ell in r["screened_arms"] for r in ordered),
        "with_bilateral_lines": sum(ell in r["bilateral_arms"] for r in ordered)}
        for ell in ARMS}
    return {"size": len(rows), "opposite_mod4": len(ordered), "by_arm": by_arm,
            "inputs_with_bilateral_line_on_menu": sum(bool(r["bilateral_arms"]) for r in ordered),
            "crt_five_kernel_pairs_verified": sum(len(r.get("five",{}).get("crt_kernels",[]))
                                                  for r in ordered),
            "rows": rows}


def read(name):
    return json.loads((HERE / name).read_bytes())


def main():
    historical = read("bielliptic-horizontal-grading-keys.json")
    matched = read("six-isogeny-neighbor-generated-keys.json")
    solved_rows = [r for r in read("cf-qr-multiplier-panel-inputs.json") if r["cohort"]=="solved"]
    matched_rows = [r for r in read("six-isogeny-neighbor-inputs.json") if r["cohort"]=="matched"]
    ans = {}
    for cohort, rows, keys in (("solved", solved_rows, historical), ("matched", matched_rows, matched)):
        graded = []
        for row in rows:
            key = row["n"] if cohort == "solved" else row["label"]
            graded.append(grade_row(row["label"], int(row["n"]), list(map(int,keys[key]))))
        assert len(graded) == 28
        ans[cohort] = grade_cohort(graded)
    print(json.dumps(ans, indent=2))


if __name__ == "__main__":
    main()
