"""Public short-vector search followed by a separate native-identity grader."""
from collections import Counter
from itertools import product
import json

from binary_check import add, multiply, Factor


def observations(n, bound):
    P = (12, 36)
    Q = multiply(13, P, n)
    for v, w in product(range(-bound, bound + 1), repeat=2):
        e = (-v-w, v, w)
        radius = max(abs(a) for a in e)
        if not 1 <= radius <= bound:
            continue
        try:
            V = multiply(v, P, n)
            W = multiply(w, Q, n)
        except Factor as err:
            yield radius, e, "component scalar", err.args[0]
            continue
        try:
            value = add(V, W, n)
        except Factor as err:
            yield radius, e, "last addition", err.args[0]
            continue
        yield radius, e, "identity" if value is None else "ordinary", None


def main():
    n = 4661
    public = sorted(observations(n, 6))
    assert all(n % g == 0 and 1 < g < n for _, _, _, g in public if g)
    counts = {i: Counter() for i in range(1, 7)}
    first = None
    for radius, e, status, g in public:
        counts[radius][status] += 1
        local = []
        for p in (59,79):
            P = (12 % p, 36 % p)
            Q = multiply(13,P,p)
            local.append(add(multiply(e[1],P,p),multiply(e[2],Q,p),p) is None)
        if local[0] != local[1]:
            assert g is not None
            counts[radius]["graded unilateral terminal relation"] += 1
            if first is None and status == "last addition":
                first = dict(radius=radius,vector=e,divisor=g,native_identity=local)
    assert first is not None
    return dict(n=n,public_13P=multiply(13,(12,36),n),layers=counts,
                first_genuine_last_addition=first)


if __name__=="__main__":
    print(json.dumps(main(),indent=2,sort_keys=True))
