#!/usr/bin/env python3
"""Exact, registered harmonic-importance controls; no prime-arm enumeration."""
import hashlib
import json
import random
from fractions import Fraction
from math import isqrt
from flint import fmpz, fmpz_poly

LOG_X = 480
TICKETS = 4096
SEED = 202612120481


def ceil_sqrt(n):
    a = isqrt(n)
    return a + (a*a != n)


def probability(k, log_x, feature):
    """Exact mass of the stated mixture, with support |k|<2**log_x."""
    if abs(k) >= 1 << log_x or (not feature and k == 0):
        return Fraction(0)
    if k == 0:
        return Fraction(1, 4) + Fraction(1, 6)
    e = abs(k).bit_length()-1
    broad = Fraction(1, (4 if feature else 2)*log_x*(1 << e))
    low = Fraction(1, 3 if feature else 2) if abs(k) == 1 else Fraction(0)
    return (broad + low)/2


def draw_coordinate(rng, feature):
    if rng.randrange(2):
        return rng.choice((-1, 0, 1) if feature else (-1, 1)), 'low', None
    if feature and rng.randrange(2) == 0:
        return 0, 'broad-zero', None
    e = rng.randrange(LOG_X)
    value = (1 << e) + rng.getrandbits(e)
    if rng.randrange(2):
        value = -value
    return value, 'broad', e


def public_input(n):
    m1 = isqrt(n)
    return n, m1, ceil_sqrt(2*n)-m1


def norm_polynomial(public, ticket):
    _, m1, m2 = public
    h, k1, k2 = ticket
    assert h != 0
    c = k1*m1 + k2*m2
    plus = fmpz_poly([c*c-2*(k1+k2)**2, 2*h*c, h*h])
    minus = fmpz_poly([c*c-2*(k1-k2)**2, 2*h*c, h*h])
    return plus*minus


def exact_integer_roots(public, ticket, rational=False):
    _, m1, m2 = public
    h, k1, k2 = ticket
    if h == 0:
        raise ValueError('the target frequency must be nonzero')
    c = k1*m1 + k2*m2
    if not rational and k1+k2 != 0 and k1-k2 != 0:
        return []
    return [-c//h] if c % h == 0 else []


def independent_flint_roots(poly):
    content, factors = poly.factor()
    assert content != 0
    roots = set()
    for factor, multiplicity in factors:
        if factor.degree() == 1:
            numerator, denominator = -int(factor[0]), int(factor[1])
            if numerator % denominator == 0:
                roots.add(numerator//denominator)
    return sorted(roots)


def extract(public, ticket, rational=False):
    n, m1, m2 = public
    roots = exact_integer_roots(public, ticket, rational)
    poly = (fmpz_poly([ticket[1]*m1+ticket[2]*m2, ticket[0]])
            if rational else norm_polynomial(public, ticket))
    assert poly.degree() == (1 if rational else 4)
    for root in roots:
        assert poly(root) == 0
    factors = [root for root in roots if 1 < root < n and n % root == 0]
    return roots, factors, max(abs(int(c)).bit_length() for c in poly)


def distribution_checks():
    checks = 0
    for feature in (False, True):
        support = range(-15, 16)
        assert sum((probability(k, 4, feature) for k in support), Fraction()) == 1
        for k in support:
            if k == 0 and not feature:
                continue
            denominator = (8 if feature else 4)*4*max(1, abs(k))
            assert probability(k, 4, feature) >= Fraction(1, denominator)
            checks += 1
        for e in range(LOG_X):
            for mag in (1 << e, (1 << (e+1))-1):
                for sign in (-1, 1):
                    k = sign*mag
                    denominator = (8 if feature else 4)*LOG_X*abs(k)
                    assert probability(k, LOG_X, feature) >= Fraction(1, denominator)
                    checks += 1
    # Each broad nonzero bucket has mass 1/LOG_X, split between signs.
    assert sum((2*Fraction(1, 2*LOG_X*(1 << e))*(1 << e)
                for e in range(LOG_X)), Fraction()) == 1
    return checks


def construct_fixtures():
    start = 3*(1 << 117)
    for index in range(100000):
        p = start+1+2*index
        if fmpz(p).is_prime() and fmpz(2*p+1).is_prime():
            q = 2*p+1
            break
    else:
        raise AssertionError('registered fixture-construction cap exhausted')
    structured = ('structured_safe_pair', p, q, index+1)
    negative = ('ordinary_existing_pair',
                664613997892457936451903530140184963,
                996920996838686904677855295210326351, 0)
    for _, p, q, _ in (structured, negative):
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        assert (p*q).bit_length() == 239
    return [structured, negative]


def run_fixture(name, known_p, known_q, construction_tests):
    n = known_p*known_q
    public = public_input(n)
    if name == 'structured_safe_pair':
        assert ceil_sqrt(2*n) == known_q
    rng = random.Random(SEED)
    digest = hashlib.sha256()
    buckets = set()
    branch_counts = {'low': 0, 'broad-zero': 0, 'broad': 0}
    first_tickets, accepted_trace = [], []
    summaries = {kind: {'integer_root_tickets': 0, 'accepted_tickets': 0,
                        'first_success_index': None, 'recovered_factors': set(),
                        'max_coefficient_bits': 0}
                 for kind in ('quadratic', 'rational')}
    factor_checks = 0
    max_frequency_bits = 0
    for index in range(TICKETS):
        drawn = [draw_coordinate(rng, feature) for feature in (False, True, True)]
        ticket = tuple(item[0] for item in drawn)
        assert ticket[0] != 0 and all(abs(k) < 1 << LOG_X for k in ticket)
        max_frequency_bits = max(max_frequency_bits, *(abs(k).bit_length() for k in ticket))
        for _, branch, exponent in drawn:
            branch_counts[branch] += 1
            if exponent is not None:
                buckets.add(exponent)
        digest.update((json.dumps(ticket, separators=(',', ':'))+'\n').encode())
        if index < 16:
            first_tickets.append({'index': index, 'ticket': ticket})
        for kind, rational in (('quadratic', False), ('rational', True)):
            roots, factors, bits = extract(public, ticket, rational)
            summary = summaries[kind]
            summary['integer_root_tickets'] += bool(roots)
            summary['max_coefficient_bits'] = max(summary['max_coefficient_bits'], bits)
            if factors:
                summary['accepted_tickets'] += 1
                summary['recovered_factors'].update(factors)
                if summary['first_success_index'] is None:
                    summary['first_success_index'] = index
                if kind == 'quadratic' and len(accepted_trace) < 16:
                    accepted_trace.append({'index': index, 'ticket': ticket, 'roots': roots})
        if index < 32:
            assert independent_flint_roots(norm_polynomial(public, ticket)) == exact_integer_roots(public, ticket)
            factor_checks += 1
    forced = [(1, 0, 0), (1, 1, -1), (-1, 1, 1), (3, 3, 3),
              ((1 << 300)+1, -((1 << 300)+1), -((1 << 300)+1)),
              (-((1 << 479)+1), (1 << 479)+1, (1 << 479)+1)]
    forced_report = []
    for ticket in forced:
        roots, factors, _ = extract(public, ticket)
        assert independent_flint_roots(norm_polynomial(public, ticket)) == roots
        factor_checks += 1
        forced_report.append({'ticket': ticket, 'roots': roots, 'accepted_factors': factors})
    assert abs(forced[-1][0]) > max(known_p, known_q)
    assert summaries['quadratic']['accepted_tickets'] > 0 if name == 'structured_safe_pair' else True
    for summary in summaries.values():
        summary['recovered_factors'] = sorted(summary['recovered_factors'])
    return {
        'name': name, 'n': n, 'n_bits': n.bit_length(),
        'grading_factors': [known_p, known_q],
        'fixture_candidate_tests': construction_tests,
        'public_m': list(public[1:]),
        'public_polynomials_ascending': [[mi*mi-2, -2*mi, 1] for mi in public[1:]],
        'public_sum_is_factor': n % sum(public[1:]) == 0,
        'ticket_count': TICKETS, 'seed': SEED,
        'ticket_stream_sha256': digest.hexdigest(),
        'branch_counts': branch_counts, 'dyadic_buckets_seen': len(buckets),
        'max_frequency_bits': max_frequency_bits,
        'summaries': summaries, 'independent_flint_root_checks': factor_checks,
        'first_tickets': first_tickets, 'accepted_trace': accepted_trace,
        'forced_root_checks': forced_report,
    }


def main():
    result = {
        'scope': 'Exact arithmetic controls only; no prime arms or model calls; no analytic-bias or all-input claim.',
        'X_bits': LOG_X+1, 'log2_X': LOG_X,
        'distribution_inequalities_checked': distribution_checks(),
        'fixtures': [run_fixture(*fixture) for fixture in construct_fixtures()],
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
