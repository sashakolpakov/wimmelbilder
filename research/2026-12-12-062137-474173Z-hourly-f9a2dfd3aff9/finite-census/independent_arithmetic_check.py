#!/usr/bin/env python3
"""Independent native-root/weight audit. No import of the study's algorithms.

Run: python3 independent_arithmetic_check.py [directory] > independent-arithmetic.json
This checks stored histograms, not their ideal-principalization derivation.
"""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
import json
import sys


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def nextprime(n):
    n += 1
    while not prime(n):
        n += 1
    return n


def factor(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1
    if n > 1:
        out.append((n, 1))
    return out


def pool(n):
    t = isqrt(n) // 8
    return [a for a in range(t + 1, 2 * t + 1)
            if a % 24 == 5 and gcd(a, 6 * n) == 1 and prime(a)]


def field(n, b):
    matches = [s for s in (2, 6) if pow((-s * n) % b, (b - 1) // 2, b) == 1]
    assert len(matches) == 1
    return matches[0]


def roots_for(n, targets):
    # Literal exhaustive modular roots, independent of CRT and ideal arithmetic.
    out = {a % n: [] for a in targets}
    for x in range(n):
        a = x * x % n
        if a in out:
            out[a].append(x)
    return out


def reduced_counts(k):
    # Primitive reduced positive forms [a,2j,c] of discriminant -4k.
    classes = ambiguous = 0
    for a in range(1, isqrt(4 * k // 3) + 1):
        for j in range(a // 2 + 1):
            v = j * j + k
            if v % a:
                continue
            c = v // a
            if c < a or gcd(gcd(a, 2 * j), c) != 1:
                continue
            boundary = j == 0 or 2 * j == a or c == a
            classes += 1 if boundary else 2
            ambiguous += int(boundary)
    return classes, ambiguous


def raw_denominator(n, s):
    a = isqrt(4 * s * n // 3)
    j = isqrt(a).bit_length()
    ceil_log = (2 * a - 1).bit_length()
    return 8 * j * (2 * a * ceil_log)


def verify_fifth(data):
    expected = []
    for j in range(64):
        p, q = nextprime(1500 + 2 * j), nextprime(1800 + 4 * j)
        n = p * q
        pp = pool(n)
        counts = {str(s): 0 for s in (2, 6)}
        for b in pp:
            for t in pp:
                if b != t and all(pow(b * t % r, (r - 1) // 2, r) == 1 for r in (p, q)):
                    counts[str(field(n, b))] += 1
        expected.append(dict(j=j, p=p, q=q, predicted_pairs=counts))
        if min(counts.values()) > 0:
            break
    assert expected == data['trials']
    assert data['selected']['N'] == expected[-1]['p'] * expected[-1]['q']
    return expected


def main(directory):
    load = lambda name: json.loads((directory / name).read_text())
    baseline, two = load('challenge.json'), load('two-fields.json')
    assert [r['N'] for r in baseline] == [1022117, 1827299, 1865641, 1951039]
    trials = verify_fifth(two)
    cases = baseline + [two['selected']]
    exact = {r['N']: r for r in load('exact-sampler.json')}
    chosen = {r['N']: r for r in load('chosen-radicand.json')}
    assert set(exact) == set(chosen) == {r['N'] for r in cases}
    summaries = []
    tags = literal = quotients = 0
    for case in cases:
        n = case['N']
        fac = factor(n)
        w = len(fac)
        pp = pool(n)
        assert case['T'] == isqrt(n) // 8 and case['pool'] == pp
        m = len(pp)
        targets = [b * t for b in pp for t in pp if b != t]
        a = chosen[n]['A']
        assert a % 24 == 1 and prime(a) and gcd(a, n) == 1
        # Verify the entire prescribed least-prime selection, using factors only
        # as audit truth, never as an acquisition input.
        admissible = [v for v in range(25, a + 1, 24) if prime(v) and gcd(v, n) == 1
                      and all(pow(v % p, (p - 1) // 2, p) == 1 for p, _ in fac)]
        assert admissible[0] == a
        rr = roots_for(n, targets + [a])
        assert rr[a % n] == chosen[n]['roots']
        denominators = {s: raw_denominator(n, s) for s in (2, 6)}
        fs = {s: (1 if s == 2 else 2) * 2 ** w for s in (2, 6)}
        mass_floor = min(Fraction(fs[s], denominators[s]) for s in (2, 6))
        orders = {}
        for s in (2, 6):
            h, f = reduced_counts(s * n)
            stored = case['orders'][str(s)]
            assert (h, f) == (stored['classes'], stored['f'])
            assert f == fs[s] and stored['raw_denominator'] == denominators[s]
            coin = mass_floor / Fraction(f, denominators[s])
            assert Fraction(stored['coin']) == coin
            ha, hb, hc = stored['h']
            assert hb * hb - 4 * ha * hc == -4 * s * n
            assert gcd(gcd(ha, hb), hc) == 1 and abs(hb) <= ha <= hc
            orders[str(s)] = dict(classes=h, two_torsion=f,
                raw_pair_mass=str(Fraction(2 * f, m * denominators[s])),
                coin=str(coin), balanced_pair_mass=str(2 * mass_floor / m))
        records = {(r['b'], r['t']): r for r in case['records']}
        ex = {(r['b'], r['t']): r for r in exact[n]['rows']}
        ch = {(r['b'], r['t']): r for r in chosen[n]['records']}
        pairs = {(b, t) for b in pp for t in pp if b != t}
        assert len(records) == len(case['records']) == len(pairs)
        assert len(ex) == len(exact[n]['rows']) == len(pairs)
        assert len(ch) == len(chosen[n]['records']) == len(pairs)
        assert set(records) == set(ex) == set(ch) == pairs
        eligible = {str(s): 0 for s in (2, 6)}
        total = Fraction(0)
        for (b, t), rec in sorted(records.items()):
            sb, st = field(n, b), field(n, t)
            native = rr[b * t % n]
            assert native == rec['native_roots']
            assert (sb, st) == (rec['s_b'], rec['s_t'])
            e, c = ex[b, t], ch[b, t]
            eh = {int(k): v for k, v in e['roots'].items()}
            qh = {int(k): v for k, v in c['quotients'].items()}
            if native:
                assert sb == st and len(native) == 2 ** w
                f = fs[sb]
                assert rec['tags_checked'] == 4 * f * f
                assert rec['histogram_multiplicity'] == f // (len(native) // 2)
                expected_mass = 2 * mass_floor / m
                assert eh == {r: 4 * f // len(native) for r in native}
                assert qh == {r: 4 * f // len(native) for r in rr[a % n]}
                assert c['answer'] == min(native)
                # Recover every twisted tag and check its square; all quotient
                # multiplicities are retained, including global signs.
                for q, multiplicity in qh.items():
                    assert q * q % n == a % n
                    tag = q * c['answer'] % n
                    assert tag * tag % n == a * b * t % n
                    assert multiplicity > 0
                eligible[str(sb)] += 1
            else:
                expected_mass = Fraction(0)
                assert rec['tags_checked'] == 0 and rec['histogram_multiplicity'] is None
                assert eh == qh == {} and c['answer'] is None
            assert Fraction(rec['pair_mass']) == expected_mass
            assert Fraction(e['raw_mass']) == Fraction(c['pair_mass']) == expected_mass
            total += expected_mass
            tags += rec['tags_checked']
            literal += sum(eh.values())
            quotients += sum(qh.values())
        assert Fraction(case['success_probability']) == total
        summaries.append(dict(N=n, factorization=fac, pool=pp,
            ordered_pairs=len(pairs), eligible_by_field=eligible,
            success_probability=str(total), orders=orders,
            prescribed_A=a, roots_of_A=rr[a % n]))
    names = ['protocol.txt', 'two-field-protocol.txt', 'chosen-radicand-protocol.txt',
             'challenge.json', 'two-fields.json', 'exact-sampler.json', 'chosen-radicand.json']
    pins = {name: sha256((directory / name).read_bytes()).hexdigest() for name in names}
    return dict(status='PASS', method='literal modular roots and independent primitive reduced-form enumeration',
        scope='Checks stored root histograms and weights; does not rerun their ideal principalizations.',
        input_sha256=pins, selection_trials=len(trials), selected_index=trials[-1]['j'],
        cases=summaries, total_ordered_pairs=sum(r['ordered_pairs'] for r in summaries),
        primary_reported_tags_checked=tags, direct_sampler_signed_tickets=literal,
        chosen_radicand_signed_tickets=quotients)


if __name__ == '__main__':
    directory = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    print(json.dumps(main(directory), indent=2, sort_keys=True))
