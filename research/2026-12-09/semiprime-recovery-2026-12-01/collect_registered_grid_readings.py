"""Collect first-hit pole records for (grid, cell, four named signs).

Example: python3 collect_registered_grid_readings.py --seed 20261205 --check-demo
The default prints counts. Pass --table for the retained records and their
setup as JSON. In the default table, completeness concerns coverage; the
hidden setup mode governs whether the named signs are correct. With
--certified-positive-only, both reported p signs must be +1. Such entries
are correct in either mode. Only --check-demo uses held-out factors, after
collection, and it never triggers a retry.
"""

import argparse
import json
from dataclasses import asdict, dataclass, field
from math import ceil, gcd, log
from pathlib import Path
from random import Random, SystemRandom
from runpy import run_path

_base = run_path(str(Path(__file__).with_name('three-anchor-fourier-sampler.py')))
ThreeAnchorSampler = _base['ThreeAnchorSampler']
VerifiedFactor = _base['VerifiedFactor']
jacobi = _base['jacobi']

DEMO_MODULUS = 1_000_000_016_000_000_063


class SetupBudget:
    """Bound the native setup's rejection loops without changing its draws."""

    def __init__(self, rng, limit):
        self.rng = rng
        self.limit = limit
        self.calls = 0

    def randrange(self, *args):
        if self.limit is not None:
            if self.calls >= self.limit:
                raise TimeoutError('setup random-draw cap reached')
            self.calls += 1
        return self.rng.randrange(*args)


@dataclass(frozen=True)
class Pole:
    r: int
    t: int
    chart: int
    matrix: tuple
    # In order: p(T/2), q(T/2), p(T-1), q(T-1).
    signs: tuple


@dataclass
class Pool:
    n: int
    grids: tuple
    cap: int
    certified_positive_only: bool = False
    status: str = 'timeout'
    trials: int = 0
    accepted: int = 0
    regular: int = 0
    setup_draws: int = 0
    factor: int | None = None
    setup: dict | None = None
    rows: list = field(default_factory=list)
    entries: dict = field(default_factory=dict)

    @property
    def target(self):
        return (4 if self.certified_positive_only else 16) * sum(self.grids)

    def report(self, full=False):
        result = dict(modulus=self.n, grids=self.grids, status=self.status,
                      certified_positive_only=self.certified_positive_only,
                      raw_cap=self.cap, raw_trials=self.trials, accepted=self.accepted,
                      regular_poles=self.regular, setup_draws=self.setup_draws,
                      retained_rows=len(self.rows), entries=len(self.entries), target=self.target)
        if self.factor is not None:
            result['factor'] = self.factor
        if full:
            result['setup'] = self.setup
            result['rows'] = [asdict(row) for row in self.rows]
            result['entries_by_row'] = [dict(grid=b, cell=v, signs=bits, row=i)
                                        for (b, v, bits), i in sorted(self.entries.items())]
        return result


def collect(n, grids, *, raw_cap=None, eta=0.01, setup_draw_cap=20_000, rng=None,
            certified_positive_only=False):
    """Use one setup and one shared pool; indices in entries refer to rows.

    On the theorem's good-setup, large-balanced-input conditions the per-entry
    hit probability is at least 1/(256*max(grids)). The default raw cap uses
    the corresponding union bound. The separate setup cap has its own status.
    """
    grids = tuple(grids)
    if n < 3 or n % 2 == 0:
        raise ValueError('supply an odd semiprime')
    if not grids or len(set(grids)) != len(grids) or any(b < 1 or 64*b > n for b in grids):
        raise ValueError('supply distinct grid sizes in [1,N/64]')
    if not 0 < eta < 0.5 or setup_draw_cap < 1 or (raw_cap is not None and raw_cap < 1):
        raise ValueError('require positive caps and 0 < eta < 1/2')
    result = Pool(n, grids, 0, certified_positive_only=certified_positive_only)
    if raw_cap is None:
        raw_cap = ceil(256 * max(grids) * (log(result.target) - log(eta)))
    result.cap = raw_cap
    budget = SetupBudget(SystemRandom() if rng is None else rng, setup_draw_cap)
    try:
        for b in grids:
            divisor = gcd(b, n)
            if divisor > 1:
                raise VerifiedFactor(n, divisor)
        try:
            sampler = ThreeAnchorSampler.generate(n, (0, 1, 2), rng=budget, stop_on_factor=True)
        except TimeoutError:
            result.status = 'setup_timeout'
            return result
        finally:
            result.setup_draws = budget.calls
            budget.limit = None
        result.setup = sampler.record()
        for result.trials in range(1, raw_cap + 1):
            try:
                reading = sampler.draw(max_trials=1)
            except TimeoutError:
                continue
            result.accepted += 1
            r = reading.bin
            regular = True
            for offset in (0, 1, 2):
                divisor = gcd(r + offset, n)
                if 1 < divisor < n:
                    raise VerifiedFactor(n, divisor)
                if divisor == n:
                    regular = False
            if not regular:
                continue
            result.regular += 1
            t = 2 * (r+1) * pow(r+2, -1, n) % n
            matrix = reading.signs
            j2 = jacobi(r+2, n)
            bits = (j2 * matrix[1][2], j2 * matrix[2][1],
                    j2 * matrix[0][2], j2 * matrix[2][0])
            # In the bad setup all four masks are squares at the named p,
            # so both true p ratios at regular poles are +1. Their q signs
            # then follow from the public Jacobi products in the record.
            if certified_positive_only and (bits[0] != 1 or bits[2] != 1):
                continue
            keys = [(b, t % b, bits) for b in grids]
            missing = [key for key in keys if key not in result.entries]
            if missing:
                index = len(result.rows)
                result.rows.append(Pole(r, t, reading.chart, matrix, bits))
                for key in missing:
                    result.entries[key] = index
                if len(result.entries) == result.target:
                    result.status = 'complete'
                    break
    except VerifiedFactor as error:
        if error.modulus != n or not (1 < error.factor < n and n % error.factor == 0):
            raise ArithmeticError('invalid factor exit') from error
        result.status = 'factor'
        result.factor = error.factor
    return result


def check_demo(pool):
    """After the pool stops, independently validate every demo entry and row."""
    if pool.n != DEMO_MODULUS:
        raise ValueError('--check-demo only accepts the demonstration modulus')
    if pool.setup is None:
        return dict(mode='unavailable', checked_entries=0)
    p, q = 1_000_000_007, 1_000_000_009
    assert p*q == pool.n

    def legendre(a, prime):
        v = pow(a, (prime-1)//2, prime)
        return -1 if v == prime-1 else v

    if legendre(pool.setup['d'], p) != 1:
        p, q = q, p
    assert legendre(pool.setup['d'], p) == 1 and legendre(pool.setup['d'], q) == -1
    mode = 'good' if legendre(pool.setup['e'], p) == -1 else 'bad'
    assert legendre(pool.setup['e'], p) == legendre(pool.setup['e'], q)
    true_bits = []
    wrong_matrices = 0
    for row in pool.rows:
        assert 0 <= row.t < pool.n and (row.t*(row.r+2) - 2*(row.r+1)) % pool.n == 0
        expected_matrix = tuple(tuple(legendre(row.r+i, p)*legendre(row.r+j, q)
                                      for j in range(3)) for i in range(3))
        wrong_matrices += row.matrix != expected_matrix
        true_bits.append((legendre(row.t*pow(2, -1, p), p), legendre(row.t*pow(2, -1, q), q),
                          legendre(row.t-1, p), legendre(row.t-1, q)))
    wrong_entries = 0
    for (b, v, bits), index in pool.entries.items():
        row = pool.rows[index]
        assert row.t % b == v and row.signs == bits and all(s in (-1, 1) for s in bits)
        assert not pool.certified_positive_only or (bits[0] == 1 and bits[2] == 1)
        wrong_entries += bits != true_bits[index]
    if (mode == 'good' or pool.certified_positive_only) and (wrong_matrices or wrong_entries):
        raise AssertionError('incorrect signs in verified collection')
    return dict(mode=mode, checked_entries=len(pool.entries), wrong_entries=wrong_entries,
                checked_matrices=len(pool.rows), wrong_matrices=wrong_matrices)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('modulus', nargs='?', type=int, default=DEMO_MODULUS)
    parser.add_argument('--grids', type=int, nargs='+', default=[5, 7, 11])
    parser.add_argument('--raw-cap', type=int)
    parser.add_argument('--setup-draw-cap', type=int, default=20_000)
    parser.add_argument('--eta', type=float, default=0.01)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--table', action='store_true')
    parser.add_argument('--certified-positive-only', action='store_true',
                        help='retain only entries with both reported p signs +1')
    parser.add_argument('--check-demo', action='store_true')
    args = parser.parse_args()
    if args.check_demo and args.modulus != DEMO_MODULUS:
        parser.error('--check-demo requires the demonstration modulus')
    try:
        pool = collect(args.modulus, args.grids, raw_cap=args.raw_cap, eta=args.eta,
                       setup_draw_cap=args.setup_draw_cap,
                       certified_positive_only=args.certified_positive_only,
                       rng=None if args.seed is None else Random(args.seed))
    except ValueError as error:
        parser.error(str(error))
    report = pool.report(args.table)
    if args.check_demo:
        report['held_out_check'] = check_demo(pool)
    print(json.dumps(report))


if __name__ == '__main__':
    main()
