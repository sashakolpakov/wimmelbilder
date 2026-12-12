"""Closed-walk holonomy support. Python 3 and python-flint, exact integer arithmetic."""
from collections import Counter, deque
from itertools import product
from math import gcd, lcm, prod
import json
from flint import fmpz_mat


def paths_from(base, states, edges, backwards=False):
    paths = {base: []}
    pending = deque([base])
    while pending:
        v = pending.popleft()
        for i, (a, b, _) in enumerate(edges):
            src, dst = (b, a) if backwards else (a, b)
            if src == v and dst not in paths:
                paths[dst] = [i] + paths[v] if backwards else paths[v] + [i]
                pending.append(dst)
    assert len(paths) == states
    return paths


def same_length_loops(base, states, edges):
    exits = [[i for i, e in enumerate(edges) if e[0] == v] for v in range(states)]
    branch = next(v for v in range(states) if len(exits[v]) >= 2)
    to_branch = paths_from(branch, states, edges, backwards=True)
    from_branch = paths_from(branch, states, edges)
    first = [[i] + to_branch[edges[i][1]] for i in exits[branch][:2]]
    left, right = first
    loops = [to_branch[base] + middle + from_branch[base]
             for middle in (left + right, right + left)]
    assert loops[0] != loops[1] and len(loops[0]) == len(loops[1]) <= 4 * states
    return loops


def diagonal(moduli):
    return [[m if j == i else 0 for j in range(len(moduli))] for i, m in enumerate(moduli)]


def lattice_basis(moduli, generators):
    reduced = fmpz_mat(diagonal(moduli) + [list(g) for g in generators]).hnf()
    return [[int(reduced[i, j]) for j in range(len(moduli))] for i in range(len(moduli))]


def contains(basis, vector):
    remainder = list(vector)
    for i, row in enumerate(basis):
        multiple, residue = divmod(remainder[i], row[i])
        if residue:
            return False
        for j in range(i, len(row)):
            remainder[j] -= multiple * row[j]
    return True


def index(basis):
    return prod(row[i] for i, row in enumerate(basis))


class Support:
    def __init__(self, base, states, edges, moduli):
        self.moduli = moduli
        self.exponent = lcm(*moduli)
        loops = same_length_loops(base, states, edges)
        self.block = len(loops[0])
        self.period = self.exponent * self.block
        full_moduli = moduli + (self.period,)
        def signature(walk):
            return tuple(sum(edges[i][2][j] for i in walk) % m for j, m in enumerate(moduli)) + (len(walk),)
        assert signature(loops[0]) == signature(loops[1])
        outward = paths_from(base, states, edges)
        inward = paths_from(base, states, edges, backwards=True)
        short = [outward[v] + inward[v] for v in range(states)]
        short += [outward[src] + [i] + inward[dst] for i, (src, dst, _) in enumerate(edges)]
        self.basis = lattice_basis(full_moduli, [signature(w) for w in short])
        self.bound = 2 * states * self.period * (prod(full_moduli) - 1).bit_length()

    def admitted(self, length, label):
        assert length >= self.bound
        return contains(self.basis, tuple(label) + (length % self.period,))

    def affine_count(self, length, origin, subgroup_generators):
        assert length >= self.bound
        moduli = self.moduli + (self.period,)
        mask = lattice_basis(moduli, [tuple(g) + (0,) for g in subgroup_generators])
        joined = lattice_basis(moduli, self.basis + mask)
        if not contains(joined, tuple(origin) + (length % self.period,)):
            return 0
        numerator = prod(moduli) * index(joined)
        denominator = index(self.basis) * index(mask)
        assert numerator % denominator == 0
        return numerator // denominator


def walk_counts(base, edges, moduli, wanted):
    groups = tuple(product(*(range(m) for m in moduli)))
    transitions = {(src, h): [] for src in {e[0] for e in edges} for h in groups}
    for src, dst, g in edges:
        for h in groups:
            transitions[src, h].append((dst, tuple((x+y) % m for x, y, m in zip(g, h, moduli))))
    frontier = Counter({(base, (0,) * len(moduli)): 1})
    result = {}
    for k in range(max(wanted) + 1):
        if k in wanted:
            result[k] = {h: frontier[base, h] for h in groups}
        if k < max(wanted):
            next_frontier = Counter()
            for key, count in frontier.items():
                for target in transitions[key]:
                    next_frontier[target] += count
            frontier = next_frontier
    return result


def small_controls():
    fixtures = [
        (1, (2,), [(0, 0, (0,)), (0, 0, (1,)), (0, 0, (1,))]),
        (1, (4, 2), [(0, 0, (2, 0)), (0, 0, (0, 1))]),
        (2, (3,), [(0, 1, (1,)), (1, 0, (1,)), (1, 0, (0,))]),
        (3, (2, 2), [(0, 1, (1, 0)), (1, 2, (0, 1)), (2, 0, (1, 0)), (2, 2, (0, 1))]),
    ]
    checks = Counter()
    for states, moduli, edges in fixtures:
        elements = tuple(product(*(range(m) for m in moduli)))
        total = {k: Counter() for k in (1, 5, 7, 35)}
        for base in range(states):
            model = Support(base, states, edges, moduli)
            times = list(range(model.bound, model.bound + 2 * model.period + 2))
            direct = walk_counts(base, edges, moduli, set(times) | set(total))
            for k in times:
                floor_log2 = model.exponent * ((k - model.bound) // model.period)
                for h in elements:
                    occupied = model.admitted(k, h)
                    assert occupied == (direct[k][h] != 0)
                    checks["support_bits"] += 1
                    if occupied:
                        assert direct[k][h].bit_length() - 1 >= floor_log2
                        checks["multiplicity_bounds"] += 1
                all_generators = [tuple(int(j == i) for j in range(len(moduli))) for i in range(len(moduli))]
                assert model.affine_count(k, elements[0], all_generators) == sum(v > 0 for v in direct[k].values())
                checks["full_fiber_counts"] += 1
            for k in total:
                total[k].update(direct[k])
        for p, q in ((5, 7), (7, 5)):
            for h in elements:
                lifted = tuple(p * a % m for a, m in zip(h, moduli))
                assert (total[35][lifted] - total[q][h]) % p == 0
                checks["native_congruences"] += 1
        count = lambda k: total[k][elements[0]]
        assert (count(35) + count(1) - count(5) - count(7)) % 35 == 0
        checks["symmetric_zero_label_readouts"] += 1
    return dict(checks)


def binary_fixture():
    rank = 160
    moduli = (2,) * rank
    unit = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
    zero = (0,) * rank
    edges = [(0, 0, h) for h in [zero] + unit]
    model = Support(0, 1, edges, moduli)
    length = 2**145 + 3
    mask_rank = 64
    origin = tuple(int(i < 96) for i in range(rank))
    size = model.affine_count(length, origin, unit[rank-mask_rank:])
    assert size == 2**mask_rank and model.admitted(length, origin)
    return {"length": str(length), "elementary_binary_labels": rank, "period": model.period,
            "certified_threshold": model.bound, "affine_packet_size": str(size),
            "available_labels": str(model.affine_count(length, zero, unit))}


if __name__ == "__main__":
    print(json.dumps({"small": small_controls(), "large": binary_fixture()}, indent=2, sort_keys=True))
