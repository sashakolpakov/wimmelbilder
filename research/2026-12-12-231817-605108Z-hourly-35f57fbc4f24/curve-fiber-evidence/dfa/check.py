"""Exact finite controls. Native factors and arithmetic oracles are absent."""
from itertools import product, combinations
from math import gcd
import json
from flint import fmpz_mat


def hnf(vectors, dim):
    rows = [tuple(map(int, v)) for v in vectors if any(v)]
    if not rows:
        return ()
    a = fmpz_mat(rows).hnf()
    return tuple(tuple(int(a[i, j]) for j in range(dim))
                 for i in range(a.nrows()) if any(a[i, j] for j in range(dim)))


def apply(a, v):
    return tuple(sum(x*y for x, y in zip(row, v)) for row in a)


def identity(d):
    return tuple(tuple(int(i == j) for j in range(d)) for i in range(d))


def step(basis, letters, dim):
    return hnf((apply(a, v) for a in letters for v in basis), dim)


def closure(seed, letters, length, block=1):
    """Exact block iteration; the caller supplies an identity word per block."""
    dim = len(seed)
    basis = hnf([seed], dim)
    q, remainder = divmod(length, block)
    log = [basis]
    stable = None
    iterations = 0
    while iterations < q:
        nxt = basis
        for _ in range(block):
            nxt = step(nxt, letters, dim)
        iterations += 1
        log.append(nxt)
        if nxt == basis:
            stable = iterations - 1
            break
        basis = nxt
    for _ in range(remainder):
        basis = step(basis, letters, dim)
    return basis, {"block": block, "block_updates": iterations,
                   "stable_block_stage": stable, "history": log,
                   "remainder": remainder}


def words(seed, letters, length):
    current = {seed}
    # Sets remove duplicate vectors, never unknown word coefficients.
    for _ in range(length):
        current = {apply(a, v) for a in letters for v in current}
    return sorted(current)


def index2(vectors):
    answer = 0
    for u, v in combinations(vectors, 2):
        answer = gcd(answer, abs(u[0]*v[1]-u[1]*v[0]))
    return answer


def register(a, states, shift):
    d = len(a)
    b = [[0]*(d*states) for _ in range(d*states)]
    for s in range(states):
        dest = (s+shift) % states
        for i in range(d):
            for j in range(d):
                b[dest*d+i][s*d+j] = a[i][j]
    return tuple(map(tuple, b))


def selected(basis, states, accept, d=2):
    # A word has support in one state, so summing selected components is exact.
    return hnf((tuple(sum(v[s*d+i] for s in accept) for i in range(d))
                for v in basis), d)


def quadratic(a):
    (x, y), (z, w) = a
    return ((x*x, x*z, z*z), (2*x*y, x*w+y*z, 2*z*w),
            (y*y, y*w, w*w))


U = ((1, 1), (0, 1))
L = ((1, 0), (1, 1))
UI = ((1, -1), (0, 1))
LI = ((1, 0), (-1, 1))
assert apply(U, apply(L, (1, 0))) != apply(L, apply(U, (1, 0)))
rows = []
literal_counts = 0


def audit(name, seed, letters, lengths, block=1, states=None):
    global literal_counts
    for m in lengths:
        observed, trace = closure(seed, letters, m, block)
        raw = words(seed, letters, m)
        expected = hnf(raw, len(seed))
        assert observed == expected, (name, m, observed, expected)
        rec = {"name": name, "length": m, "basis": observed,
               "distinct_literal_vectors": len(raw), "trace": trace}
        if len(seed) == 2:
            assert index2(raw) == index2(observed)
            rec["index_if_full_rank"] = index2(raw) or None
        if states:
            rec["selected"] = []
            for accept in states[1]:
                got = selected(observed, states[0], accept)
                ref = selected(raw, states[0], accept)
                assert got == ref
                rec["selected"].append({"accept": accept, "basis": got})
        rows.append(rec)
        literal_counts += len(raw)


for seed in ((1, 0), (6, 0), (2, 3), (0, 0)):
    audit("SL2 idle seed="+str(seed), seed, (identity(2), U, L), range(8))
audit("quadratic forms", (1, 3, 2), tuple(map(quadratic, (identity(2), U, L))), range(7))

dfa_letters = (register(identity(2), 3, 0), register(U, 3, 1), register(L, 3, 2))
dfa_seed = (1, 0, 0, 0, 0, 0)
accepts = ((0,), (1,), (0, 2), (0, 1, 2))
audit("three-state score", dfa_seed, dfa_letters, range(7), states=(3, accepts))

unipotents = (U, UI, L, LI)
audit("identity two-letter blocks", (1, 0), unipotents, range(8), block=2)
parity_letters = tuple(register(a, 2, 1) for a in unipotents)
parity_seed = (1, 0, 0, 0)
audit("parity two-letter blocks", parity_seed, parity_letters, range(8),
      block=2, states=(2, ((0,), (1,), (0, 1))))

huge = []
for name, seed, letters, m, block in (
    ("three-state score", dfa_seed, dfa_letters, 2**80+17, 1),
    ("identity blocks", (1, 0), unipotents, 2**80+1, 2),
    ("parity blocks", parity_seed, parity_letters, 2**80+1, 2)):
    basis, trace = closure(seed, letters, m, block)
    assert trace["stable_block_stage"] is not None
    huge.append({"name": name, "length": str(m), "basis": basis, "trace": trace})

swap = ((0, 1), (1, 0))
negative = []
for m in (1, 2, 3, 4):
    exact = hnf(words((1, 0), (swap,), m), 2)
    with_idle, _ = closure((1, 0), (identity(2), swap), m)
    assert exact != with_idle
    negative.append({"length": m, "exact_without_idle": exact,
                     "changed_with_idle": with_idle})

out = {"scope": "exact integer reachable-vector spans; no native arithmetic supplier",
       "comparisons": len(rows), "literal_distinct_vectors_total": literal_counts,
       "failures": [], "small": rows, "binary_length": huge,
       "missing_idle_countercontrols": negative}
print(json.dumps(out, indent=2, sort_keys=True))
