"""Independent finite allocation/physical audits plus a large written batch."""
import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
import batch

BASE = Path(__file__).resolve().parent


def actual_ds(k):
    return [b for b in range(1, k + 1) if k % b == 0]


def polynomial_controls():
    controls = 0
    for a, b, c in product(range(-3, 4), repeat=3):
        poly = (a, b, c)
        for lo in (-3, 0, 2):
            bounds = batch.sign_starts(poly, lo, 8)
            assert bounds[0] == lo and bounds[-1] == 9
            for left, right in zip(bounds, bounds[1:]):
                signs = {batch.sign(a * p**2 + b * p + c) for p in range(left, right)}
                assert len(signs) == 1
            controls += 1
    return controls


def measure_term(term, n, p, ks, physical=False):
    k = ks[term['key']]
    if physical:
        w = n * k
        sums = [a + w // a for a in range(1, isqrt(w) + 1) if w % a == 0]
    else:
        q = Q(n, p)
        # Label each full native assignment. Complementing the two native
        # labels exchanges the operands, so pure and p-labelled assignments suffice.
        sums = [a * t + n * k / Q(a * t) for a in actual_ds(k) for t in (n, p)]
    if term['kind'] == 'count':
        return sum(s <= 2 * term['j'] for s in sums)
    return min(sums)


def direct_transcript(n, p, ks, qs, physical=False):
    return tuple(batch.sign(sum(batch.frac(t.get('weight', 1)) * measure_term(t, n, p, ks, physical)
                                for t in query['terms']) - batch.frac(query.get('threshold', 0)))
                 for query in qs)


def lookup(runs, p):
    return next(s for a, b, s in runs if a <= p <= b)


def term(key, kind='min', weight=1, j=None):
    return {'kind': kind, 'key': key, 'weight': str(weight),
            **({} if j is None else {'j': j})}


def secant(tags, x, keys):
    vals = []
    for (a, b), (i, j), direction in ((tags[:2], keys[:2], 1), (tags[2:], keys[2:], -1)):
        vals.extend([term(i, weight=direction * (b - x) / (b - a)),
                     term(j, weight=direction * (x - a) / (b - a))])
    return {'terms': vals}


def small_input(n):
    ks = {'3': [[3, 1]], '5': [[5, 1]], '7': [[7, 1]], '11': [[11, 1]],
          '61': [[61, 1]], '25': [[5, 2]], '45': [[3, 2], [5, 1]]}
    lo, hi = batch.ceil_sqrt_ratio(n, 2), isqrt(n)
    mid = (lo + hi) // 2
    qs = [secant((3, 5, 7, 11), Q(31, 7), ('3', '5', '7', '11')),
          {'terms': [term('61')], 'threshold': n + 61},
          {'terms': [term('3'), term('3', weight=-1)]},
          {'terms': [term('3')], 'threshold': str(3 * mid + Q(n, mid))}]
    for k in (3, 5, 25, 45):
        for j in (isqrt(n * k), isqrt(n * k) + 1, isqrt(n * k) + 5):
            qs.append({'terms': [term(str(k), 'count', j=j)], 'threshold': 1})
    qs.append({'terms': [term('3', weight=Q(1, 2)), term('45', 'count', Q(-11, 7), isqrt(n * 45) + 5)],
               'threshold': str((3 * mid + Q(n, mid)) / 2)})
    return {'n': n, 'multipliers': ks, 'queries': qs}


def small_controls(p, q):
    n = p * q
    data = small_input(n)
    ks = {key: prod(r**e for r, e in factors) for key, factors in data['multipliers'].items()}
    qs = data['queries']
    runs = batch.compile_batch(n, data['multipliers'], qs)
    lo, hi = runs[0][0], runs[-1][1]
    assert runs[0][0] == batch.ceil_sqrt_ratio(n, 2)
    for candidate in range(lo, hi + 1):
        assert lookup(runs, candidate) == direct_transcript(n, candidate, ks, qs)
    real = direct_transcript(n, p, ks, qs, True)
    assert real == lookup(runs, p)
    # Strictly increasing 3P+n/P in this band. Query all written thresholds
    # on the small domain to get a real, verified reconstruction control.
    unit_q = [{'terms': [term('3')], 'threshold': str(3 * t + Q(n, t))} for t in range(lo, hi + 1)]
    unit_runs = batch.compile_batch(n, {'3': [[3, 1]]}, unit_q)
    found = batch.verified_replay(n, unit_runs, lambda s: (1, n, lo + s.count(1), n + 17))
    assert found == [p]
    first = (lo + hi) // 2
    minority = [t for t in range(lo, hi + 1) if lookup(runs, t)[3] == 0]
    assert minority == [first]
    ambiguous = sorted({lookup(runs, t)[3] for t in range(lo, hi + 1)})
    assert ambiguous == [-1, 0, 1]
    pure = [t for t in range(lo, hi + 1) if lookup(runs, t)[1] == 0]
    return {'n': n, 'query_count': len(qs), 'integer_positions': hi - lo + 1, 'runs': len(runs),
            'transcripts': len({s for _, _, s in runs}), 'verified_factor': found[0],
            'pure_61_minimum_positions': len(pure), 'minority_tie_positions': len(minority),
            'ambiguous_signs': ambiguous, 'ambient_sign_checks': (hi - lo + 1) * len(qs),
            'physical_sign_checks': len(qs), 'native_signs': list(real)}


def literal_control():
    data = json.loads((BASE / 'literal-batch.json').read_text())
    n, qs = data['n'], data['queries']
    runs = batch.compile_batch(n, data['multipliers'], qs)
    pub = json.loads((BASE / 'public-input.json').read_text())
    grading = json.loads((BASE / 'grading-reference.json').read_text())
    p, q = sorted(grading['native_reference_primes']); D = pub['D']
    signs = []
    for (i, j), z in zip(combinations(range(3), 2), data['probes']):
        true = Q(D**2, grading['active_slopes'][i] * grading['active_slopes'][j])
        signs.append(batch.sign(Q(z) - true))
    assert tuple(signs) == lookup(runs, p)
    signatures = sorted({s for _, _, s in runs})
    masks = [sorted({s[i] for s in signatures}) for i in range(3)]
    assert masks == [[-1, 1]] * 3
    return {'n_bits': n.bit_length(), 'runs': len(runs), 'transcripts': len(signatures),
            'native_signs': signs, 'individual_signs': masks,
            'maximal_runs_cover_domain': sum(r - l + 1 for l, r, _ in runs) ==
                                          isqrt(n) - batch.ceil_sqrt_ratio(n, 2) + 1,
            'integer_cells_with_equality': sum(1 for l, r, s in runs if 0 in s)}


def bins_control(step=1):
    data = small_input(3149)
    n = data['n']
    lo, hi = batch.ceil_sqrt_ratio(n, 2), isqrt(n)
    # Equal-width rational bins, including several plateaus in the pure
    # region. None of the bins double-owns an exact edge.
    edges = [Q(n + 61 - (32 if step == 1 else 1560) + step * i, 1) for i in range(41)]
    queries = [{'terms': [term('61')], 'threshold': str(e)} for e in edges]
    runs = batch.compile_batch(n, {'61': [[61, 1]]}, queries)
    counts = [0] * (len(edges) - 1)
    for left, right, signs in runs:
        hit = [i for i in range(len(counts)) if signs[i] >= 0 and signs[i + 1] < 0]
        assert len(hit) <= 1
        if hit:
            counts[hit[0]] += right - left + 1
    expected = [0] * len(counts)
    for t in range(lo, hi + 1):
        v = measure_term(term('61'), n, t, {'61': 61})
        for i in range(len(counts)):
            expected[i] += edges[i] <= v < edges[i + 1]
    assert counts == expected
    assert max(counts) >= 2 and sum(counts) <= hi - lo + 1
    return {'bins': len(counts), 'covered_positions': sum(counts), 'domain': hi - lo + 1,
            'largest_bin': max(counts), 'mean_positions': str(Q(sum(counts), len(counts))),
            'counts': counts}


def integer_seams():
    hits = {'pure_mixed': [], 'mixed_mixed': []}
    for n in (3149, 493, 17473):
        lo, hi = batch.ceil_sqrt_ratio(n, 2), isqrt(n)
        for k in range(1, 402, 2):
            d = actual_ds(k)
            ds = [x for x in d if x * x <= k]
            pure = min(n * x + k // x for x in d)
            pieces = batch.min_pieces(n, k, d, lo, hi)
            for t in range(lo, hi + 1):
                mix = [(k // b) * t**2 + n * b for b in ds]
                minimum = min(min(mix), pure * t)
                poly = next(v for start, v in reversed(pieces) if start <= t)
                assert batch.value(poly, t) == minimum
                if min(mix) == pure * t:
                    hits['pure_mixed'].append((n, k, t))
                if sum(s == minimum for s in mix) >= 2:
                    hits['mixed_mixed'].append((n, k, t))
    return {k: {'hits': len(v), 'examples': v[:3]} for k, v in hits.items()}


def literal_bins():
    data = json.loads((BASE / 'literal-batch.json').read_text())
    public = json.loads((BASE / 'public-input.json').read_text())
    # The endpoints come from the preceding public mesh, prior to grading.
    coarse = json.loads((BASE / 'results.json').read_text())['pairs'][0]['tests']
    first, last = Q(coarse[0]['z']), Q(coarse[-1]['z'])
    delta = (last - first) / 14
    edges = [first + (i - 1) * delta for i in range(17)]
    points = [pair[side] for pair in public['prime_packet'][:2] for side in ('p', 'q')]
    keys = ['0p','0q','1p','1q']
    n, D = data['n'], public['D']
    queries = [secant(points, z * n / D, keys) for z in edges]
    runs = batch.compile_batch(n, {k: data['multipliers'][k] for k in keys}, queries)
    counts = [0] * 16
    for left, right, s in runs:
        # Native sign evaluates sign(edge-crossing). All bins inclusive left,
        # exclusive right except the final finite right endpoint.
        idx = [i for i in range(16) if s[i] <= 0 and (s[i+1] > 0 or (i==15 and s[16]==0))]
        assert len(idx) == 1
        counts[idx[0]] += right-left+1
    domain = isqrt(n) - batch.ceil_sqrt_ratio(n,2) + 1
    assert sum(counts)==domain
    grade=json.loads((BASE/'grading-reference.json').read_text())
    p=min(grade['native_reference_primes'])
    truth=Q(D**2, grade['active_slopes'][0]*grade['active_slopes'][1])
    assert lookup(runs,p)==tuple(batch.sign(e-truth) for e in edges)
    return {'bins':16, 'nonempty':sum(v>0 for v in counts), 'runs':len(runs),
            'domain':domain,'average_positions':str(Q(sum(counts),16)),'counts':counts,
            'native_bin':next(i for i in range(16) if edges[i]<=truth<edges[i+1] or i==15 and truth==edges[i+1])}


if __name__ == '__main__':
    small = [small_controls(p, q) for p, q in ((47, 67), (17, 29), (101, 173))]
    assert 0 < small[0]['pure_61_minimum_positions'] < small[0]['integer_positions']
    result = {'quadratic_partitions': polynomial_controls(), 'small': small, 'half_open_bins': bins_control(),
              'wide_bins': bins_control(40), 'integer_seams':integer_seams(),
              'literal': literal_control(), 'literal_bins': literal_bins()}
    print(json.dumps(result, indent=2, sort_keys=True))
