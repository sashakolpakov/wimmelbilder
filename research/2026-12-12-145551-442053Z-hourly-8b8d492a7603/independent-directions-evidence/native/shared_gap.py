"""Exact joint angular bins with one hidden integer between consecutive divisors."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import subprocess
import tempfile


class Counter:
    """Count an integral affine image in a finite Cartesian box with LattE."""

    def __init__(self, executable):
        self.executable = str(Path(executable).resolve())
        self.calls = 0

    def image_box(self, matrix, intervals):
        # All matrices used here are square and nonsingular. Half-unit padding
        # preserves all integer sites and gives a bounded full-dimensional box.
        if any(lo > hi for lo, hi in intervals):
            return 0
        rows = []
        for row, (lo, hi) in zip(matrix, intervals):
            rows.append((1 - 2 * lo, *(2 * x for x in row)))
            rows.append((1 + 2 * hi, *(-2 * x for x in row)))
        payload = [f"{len(rows)} {len(matrix) + 1}"]
        payload.extend(" ".join(map(str, row)) for row in rows)
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            (directory / "box.latte").write_text("\n".join(payload) + "\n")
            run = subprocess.run(
                [self.executable, "--count-lattice-points", "box.latte"],
                cwd=directory, capture_output=True, text=True, check=True,
            )
            result = int((directory / "numOfLatticePoints").read_text().strip())
            if result < 0 or run.stdout.strip().split()[-1] != str(result):
                raise ValueError("Inconsistent LattE count")
        self.calls += 1
        return result


def frequency_count(counter, n, multipliers, intervals, dot_interval):
    dim = len(multipliers)
    matrix = [
        [int(i == j) for j in range(dim)] + [0] for i in range(dim)
    ]
    matrix.append([*(a % n for a in multipliers), -n])
    return counter.image_box(matrix, [*intervals, dot_interval])


def orbit_count(counter, n, multipliers, interval, angular_box, offsets=None):
    dim = len(multipliers)
    matrix = [[1] + [0] * dim]
    for i, a in enumerate(multipliers):
        matrix.append([a % n, *(-n * int(j == i) for j in range(dim))])
    if offsets is None:
        offsets = [0] * dim
    shifted = [(lo - b, hi - b) for (lo, hi), b in zip(angular_box, offsets)]
    return counter.image_box(matrix, [interval, *shifted])


def shells(n, include_zero):
    result = [(0, 0, 1)] if include_zero else []
    bottom, top = -(n // 2), (n - 1) // 2
    for sign, limit in [(-1, -bottom), (1, top)]:
        lo = 1
        while lo <= limit:
            hi = min(limit, 2 * lo - 1)
            result.append((lo if sign == 1 else -hi, hi if sign == 1 else -lo, lo))
            lo *= 2
    return result


def majorant(counter, n, multipliers):
    total = Fraction(0)
    for box in product(shells(n, True), repeat=len(multipliers)):
        intervals = [(lo, hi) for lo, hi, _ in box]
        scale = 1
        for _, _, weight in box:
            scale *= weight
        for lo, hi, weight in shells(n, False):
            count = frequency_count(counter, n, multipliers, intervals, (lo, hi))
            total += Fraction(n * count, scale * weight)
    return total


def half_records(counter, n, multipliers, left, stop):
    cut = (n + 1) // 2
    ranges = [(0, cut - 1), (cut, n - 1)]
    records = []
    cumulative = 0
    for label in product(range(2), repeat=len(multipliers)):
        angular_box = [ranges[bit] for bit in label]
        cumulative += orbit_count(
            counter, n, multipliers, (left, stop - 1), angular_box
        )
        records.append((label, Fraction(cumulative, stop - left)))
    if cumulative != stop - left:
        raise ValueError("Angular boxes do not partition the interval")
    return records


class UniformTicket:
    def __init__(self, rng, bits):
        self.rng = rng
        self.bits = bits
        self.prefix = rng.getrandbits(bits)

    def enclosure(self):
        scale = 1 << self.bits
        return Fraction(self.prefix, scale), Fraction(self.prefix + 1, scale)

    def select(self, records):
        while True:
            low, high = self.enclosure()
            previous = Fraction(0)
            for label, edge in records:
                if previous <= low and high <= edge:
                    return label
                previous = edge
            self.prefix = 2 * self.prefix + self.rng.getrandbits(1)
            self.bits += 1


def generate(counter, n, address, rng, rank=2, multipliers=None):
    """Use independent uniform multipliers by default. Return those and the labels."""
    if not 1 <= address < n or rank < 1:
        raise ValueError("Expected positive rank and 1 <= address < n")
    if multipliers is None:
        multipliers = tuple(rng.randrange(n) for _ in range(rank))
    else:
        multipliers = tuple(a % n for a in multipliers)
        if len(multipliers) != rank:
            raise ValueError("Rank differs from multiplier count")
    guard = majorant(counter, n, multipliers) * rank
    complete = half_records(counter, n, multipliers, 0, n)
    ticket = UniformTicket(rng, 3 * n.bit_length() + rank + 8)
    if not guard:
        return multipliers, ticket.select(complete)
    low, high = ticket.enclosure()
    clearance = min(max(low - b, b - high, 0) for _, b in complete[:-1])
    radius = n if not clearance else min(n, 1 + int(guard // clearance))
    left = next((i for i in range(address, max(0, address - radius - 1), -1)
                 if n % i == 0), None)
    if left is not None:
        right = next((i for i in range(address + 1, min(n, address + radius) + 1)
                      if n % i == 0), None)
        if right is not None:
            return multipliers, ticket.select(half_records(counter, n, multipliers, left, right))
    return multipliers, ticket.select(complete)
