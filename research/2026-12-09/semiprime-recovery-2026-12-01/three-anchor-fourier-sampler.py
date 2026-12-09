"""Draw one numerical bin and all nine signed three-anchor Fourier taps.

For distinct odd primes N=pq, d names p by (d|p)=1. A fresh setup has
probability 1/2 of (e|p)=(e|q)=-1. On that common, unobserved event the bin
is uniform modulo N and signs[i][j]=(k+s_i|p)(k+s_j|q), including zeros.
Saving a setup preserves its mode across calls. A caller-selected setup has
no random-mode guarantee. stop_on_factor can preempt a bin with VerifiedFactor.

    python3 three-anchor-fourier-sampler.py 1022117 0 1 2 --draws 3
    python3 three-anchor-fourier-sampler.py 1022117 --reference-gap 5
    python3 three-anchor-fourier-sampler.py --self-test
"""

import argparse
import json
from collections import Counter
from dataclasses import asdict, dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from pathlib import Path
from random import Random, SystemRandom
from runpy import run_path

_spatial = run_path(str(Path(__file__).with_name("certified-spatial-pairs.py")))
SpatialPairSampler = _spatial["SpatialPairSampler"]
Tower = _spatial["_Tower"]
VerifiedFactor = _spatial["VerifiedFactor"]
jacobi = _spatial["_jacobi"]


def geometry(n, anchors):
    if n < 3 or n % 2 == 0:
        raise ValueError("Supply an odd semiprime.")
    shifts = tuple(s % n for s in anchors)
    if len(shifts) != 3:
        raise ValueError("Supply three anchors.")
    s0, s1, s2 = shifts
    coeff = tuple(x % n for x in (s2-s1, s0-s2, s1-s0))
    for value in coeff:
        g = gcd(value, n)
        if g == n:
            raise ValueError("Two anchors coincide modulo N.")
        if g > 1:
            raise VerifiedFactor(n, g)
    return shifts, coeff


def base_point(coeff, u, v, n):
    """Second intersection with the line through (1,1,1) in direction (u,v)."""
    a, b, _ = coeff
    z = (a*u*u + b*v*v) % n
    linear = 2*(a*u + b*v)
    return [(z-linear*u) % n, (z-linear*v) % n, z]


@dataclass(frozen=True)
class Twist:
    left: int
    right: int
    other: int
    r: int
    upper: int
    lower: int
    other_scale: int

    def apply(self, xyz, n):
        x, y = xyz[self.left], xyz[self.right]
        xyz[self.left] = (self.r*x + self.upper*y) % n
        xyz[self.right] = (self.lower*x + self.r*y) % n
        xyz[self.other] = self.other_scale * xyz[self.other] % n


@dataclass(frozen=True)
class Reading:
    bin: int
    chart: int
    signs: tuple


@dataclass(frozen=True)
class ReferencePair:
    bin: int
    shifted_bin: int
    branch: int
    shifted_branch: int
    naming_unit: int


def bounded_score_estimate(n, anchors, d, score, *, rng=None, stop_on_factor=False):
    """One unbiased estimate of the uniform-bin mean of score(k, signs), in [-7,7].

    Supply any naming unit of Jacobi sign -1; no auxiliary e is used. The
    callback receives a numeric bin and a 3-by-3 tuple. Its values must lie in
    [-1,1]. Integers, fractions, decimals and finite floats are accumulated
    as exact Fractions of the callback's returned values. The full expectation
    describes the continuing calculation; an optional factor exit preempts it.
    """
    anchors, _ = geometry(n, anchors)
    if jacobi(d, n) != -1:
        raise ValueError("The naming unit must have Jacobi sign -1.")
    rng = SystemRandom() if rng is None else rng
    pairs = tuple(combinations(range(3), 2))

    def checked_gcd(x):
        g = gcd(x, n)
        if stop_on_factor and 1 < g < n:
            raise VerifiedFactor(n, g)
        return g

    def value(k, signs):
        result = Fraction(score(k, signs))
        if not -1 <= result <= 1:
            raise ValueError("The score must be in [-1,1].")
        return result

    def coefficients(k):
        sites = [(k+s) % n for s in anchors]
        weights = dict.fromkeys(pairs, 0)
        for site in sites:
            g = checked_gcd(site)
            if 1 < g < n:
                p = g if jacobi(d, g) == 1 else n//g
                signs = tuple(tuple(jacobi(x,p)*jacobi(y,n//p) for y in sites) for x in sites)
                return value(k, signs), weights

        # The remaining nonunit sites vanish at both primes. Fix r_t=1
        # and r_i=chi_p(site_i/site_t) at unit sites. Then M_ij=J(site_j)r_i*r_j.
        units = [i for i, site in enumerate(sites) if site]
        js = [jacobi(site, n) for site in sites]
        constant = 0
        for bits in product((-1, 1), repeat=len(units)-1):
            r = [0]*3
            r[units[0]] = 1
            for i, bit in zip(units[1:], bits):
                r[i] = bit
            signs = tuple(tuple(js[j]*r[i]*r[j] for j in range(3)) for i in range(3))
            share = value(k, signs) / (1 << len(bits))
            constant += share
            for i, j in pairs:
                weights[i, j] += share*r[i]*r[j]
        return constant, weights

    constant, weights = coefficients(rng.randrange(n))
    estimate = constant - sum(weights.values())
    for i, j in pairs:
        bit, root = rng.randrange(2), rng.randrange(n)
        x = pow(root, 2, n) * (d if bit else 1) % n
        x_gcd, gap_gcd = checked_gcd(x), checked_gcd(x-1)
        if x_gcd == 1 and gap_gcd == 1:
            k = ((anchors[i]-anchors[j])*pow(x-1, -1, n)-anchors[j]) % n
            _, weights = coefficients(k)
            estimate += weights[i, j]
    return estimate


class ThreeAnchorSampler:
    @classmethod
    def generate(cls, n, anchors, *, rng=None, stop_on_factor=False):
        shifts, coeff = geometry(n, anchors)
        rng = SystemRandom() if rng is None else rng
        setup = SpatialPairSampler.setup(n, coeff, rng=rng, stop_on_factor=stop_on_factor)
        return cls(n, shifts, setup.d, setup.e, setup._d_element, setup._e_element,
                   rng=rng, stop_on_factor=stop_on_factor)

    @classmethod
    def from_record(cls, record, *, rng=None, stop_on_factor=False):
        return cls(record["modulus"], record["anchors"], record["d"], record["e"],
                   record["d_element"], record["e_element"], rng=rng,
                   stop_on_factor=stop_on_factor)

    def __init__(self, n, anchors, d, e, d_element, e_element, *, rng=None,
                 stop_on_factor=False):
        self.anchors, self.coeff = geometry(n, anchors)
        self.n, self.d, self.e = n, d, e
        self.rng = SystemRandom() if rng is None else rng
        self.stop_on_factor = stop_on_factor
        self.masks = (1, d, e, d*e % n)
        self.elements = tuple(d_element), tuple(e_element)
        self.towers = Tower(n, (-1, *self.coeff)), Tower(n, (-1, *self.coeff, d))
        for tower, element, value, sign in zip(self.towers, self.elements, (d, e), (-1, 1)):
            if (len(element) != len(tower.products) or tower.norm(element) != (value,)
                    or jacobi(value, n) != sign):
                raise ValueError("Invalid saved norm or Jacobi sign.")
        self.chart_indices = [tuple(i for i in range(3) if i != t) for t in range(3)]
        self.transforms = self._compile_transforms()

    def record(self):
        return dict(modulus=self.n, anchors=self.anchors, d=self.d, e=self.e,
                    d_element=self.elements[0], e_element=self.elements[1])

    def estimate_score(self, score):
        """Use the existing naming unit, irrespective of the auxiliary setup mode."""
        return bounded_score_estimate(self.n, self.anchors, self.d, score, rng=self.rng,
                                      stop_on_factor=self.stop_on_factor)

    def _compile_transforms(self):
        """Precompute the two possible similitudes for every chart/mask pair."""
        n = self.n

        @lru_cache(maxsize=None)
        def norm_pair(stage, mask):
            return self.towers[stage].line_norm(self.elements[stage], mask)

        transforms = {}
        for t, (i, j) in enumerate(self.chart_indices):
            for mi in range(4):
                for mj in range(4):
                    indices = [0, 0, 0]
                    indices[i], indices[j] = mi, mj
                    coeff = list(self.coeff)
                    steps = []
                    for stage, sigma in enumerate((self.d, self.e)):
                        selected = [u for u in range(3) if indices[u] & (1 << stage)]
                        if not selected:
                            continue
                        both = len(selected) == 2
                        other = t if both else selected[0]
                        left, right = (u for u in range(3) if u != other)
                        # -b*c is a tower monomial times a known square.
                        mask = 1 | (1 << (left+1)) | (1 << (right+1))
                        d_power = ((indices[left] & 1) + (indices[right] & 1)) if stage else 0
                        if d_power == 1:
                            mask |= 1 << 4
                        r, v = norm_pair(stage, mask)
                        if d_power == 2:
                            v = v*pow(self.d, -1, n) % n
                        b, c = coeff[left], coeff[right]
                        if (r*r + b*c*v*v) % n != sigma:
                            raise ArithmeticError("Incorrect complementary norm certificate.")
                        steps.append(Twist(left, right, other, r, -c*v % n, b*v % n,
                                           sigma if both else 1))
                        for u in selected:
                            coeff[u] = coeff[u]*sigma % n
                    transforms[t, mi, mj] = tuple(steps)
        return transforms

    def _gcd(self, v):
        g = gcd(v, self.n)
        if self.stop_on_factor and 1 < g < self.n:
            raise VerifiedFactor(self.n, g)
        return g

    def _trial(self, t, mi, mj, u, v):
        n = self.n
        xyz = base_point(self.coeff, u, v, n)
        for step in self.transforms[t, mi, mj]:
            step.apply(xyz, n)
        # A nonprimitive direction cannot yield a unit denominator.
        if self._gcd(xyz[t]) != 1:
            return None
        i, j = self.chart_indices[t]
        inv = pow(xyz[t], -1, n)
        x = self.masks[mi] * pow(xyz[i]*inv, 2, n) % n
        if self._gcd(x-1) != 1:
            return None
        k = ((self.anchors[i]-self.anchors[t])*pow(x-1, -1, n)-self.anchors[t]) % n
        if any(self._gcd(k+self.anchors[l]) == 1 for l in range(t)):
            return None  # First globally unit denominator owns the bin.

        p_ratios, q_ratios = [1]*3, [1]*3
        for l, mask_index in ((i, mi), (j, mj)):
            ratio = self.masks[mask_index] * pow(xyz[l]*inv, 2, n) % n
            divisor = self._gcd(ratio)
            if divisor == n:
                p_ratios[l] = q_ratios[l] = 0
            elif divisor > 1:
                # In the continuing law a discovered divisor permits actual
                # local characters, including which of the two vanishes.
                p = divisor if jacobi(self.d, divisor) == 1 else n//divisor
                p_ratios[l], q_ratios[l] = jacobi(ratio, p), jacobi(ratio, n//p)
            else:
                p_ratios[l] = -1 if mask_index & 2 else 1
                q_ratios[l] = p_ratios[l]*jacobi(ratio, n)
        common = jacobi(k+self.anchors[t], n)
        signs = tuple(tuple(common*a*b for b in q_ratios) for a in p_ratios)
        return Reading(k, t, signs)

    def _raw_reading(self):
        return self._trial(self.rng.randrange(3), self.rng.randrange(4),
                           self.rng.randrange(4), self.rng.randrange(self.n),
                           self.rng.randrange(self.n))

    def draw(self, *, max_trials=1000):
        """Timeout is explicit. On a good setup it is (1-phi(N)/(3N))^max_trials."""
        if max_trials < 1:
            raise ValueError("max_trials must be positive.")
        for _ in range(max_trials):
            result = self._raw_reading()
            if result is not None:
                return result
        raise TimeoutError("No bin accepted within max_trials.")

    def _reference_proposal(self, reading, gap, gap_sign, b, c):
        k = gap*reading.bin % self.n
        shifted = (k+gap) % self.n
        signal = gap_sign*reading.signs[1][0]
        shifted_signal = gap_sign*reading.signs[2][1]
        weight = ((signal + b*jacobi(k, self.n)) *
                  (shifted_signal + c*jacobi(shifted, self.n)))**2
        return ReferencePair(k, shifted, b, c, self.d), weight

    def draw_reference_pair(self, gap, *, max_trials=1000):
        """Two matched reference-arm power labels on the common good setup.

        The capped units of work are raw conic trials. Given a signed record,
        mean acceptance is (q-2)(4p-7)/(16N). The returned law omits the
        filter powers S(k)S(k+gap); if S/(4N) is uniformly within epsilon
        of one, adding them changes TV by at most ((1+eps)/(1-eps))^2-1
        for eps < 1. The four individual filter indices are not sampled.
        """
        if self.anchors != (0, 1, 2):
            raise ValueError("The reference pair requires the ordered anchors (0,1,2).")
        if max_trials < 1:
            raise ValueError("max_trials must be positive.")
        g = gcd(gap, self.n)
        if 1 < g < self.n:
            raise VerifiedFactor(self.n, g)
        if g != 1:
            raise ValueError("The reference gap must be a unit.")
        gap %= self.n
        gap_sign = jacobi(gap, self.n)
        for _ in range(max_trials):
            reading = self._raw_reading()
            if reading is None:
                continue
            b, c = 2*self.rng.randrange(2)-1, 2*self.rng.randrange(2)-1
            pair, weight = self._reference_proposal(reading, gap, gap_sign, b, c)
            if self.rng.randrange(16) < weight:
                return pair
        raise TimeoutError("No reference pair accepted within max_trials.")


def self_test():
    rng = Random(14071)
    # Exact small-ring tests construct legitimate norm vectors directly,
    # since production setup would already report these trial divisors.
    n = 35
    checks = 0
    anchors, coeff = geometry(n, (0, 1, 2))

    def vector(tower, p, wanted):
        while True:
            element = tuple(rng.randrange(n) for _ in tower.products)
            value, = tower.norm(element)
            if (jacobi(value, p), jacobi(value, n//p)) == wanted:
                return value, element

    class Tape:
        def __init__(self, choices):
            self.choices = iter(choices)

        def randrange(self, limit):
            choice = next(self.choices)
            assert 0 <= choice < limit
            return choice

    def nonlinear(k, signs):
        joint = int(k % 3 == 1 and signs[1][0] > 0 and signs[2][1] < 0)
        zero = int(signs[0][2] == 0 or signs[2][0] == 0)
        return Fraction(2*(k % 3-1) + 2*joint - zero, 4)

    def verify_estimator(source, p):
        truth = 0
        for k in range(n):
            sites = [k+s for s in anchors]
            matrix = tuple(tuple(jacobi(x,p)*jacobi(y,n//p) for y in sites) for x in sites)
            truth += nonlinear(k, matrix)
        # The estimate is a sum of four single-arm contributions. Linearity
        # lets us enumerate each arm's entire marginal in only 2N tapes.
        total = 0
        for trial in range(2*n):
            choices = [trial % n]
            for offset in (0, 9, 31):
                choices.extend(divmod((trial+offset) % (2*n), n))
            source.rng = Tape(choices)
            estimate = source.estimate_score(nonlinear)
            assert -7 <= estimate <= 7
            total += estimate
        assert total/(2*n) == truth/n
        assert truth/n == {5: Fraction(-1, 7), 7: Fraction(-11, 70)}[p]

    for p in (5, 7):
        base = Tower(n, (-1, *coeff))
        d, de = vector(base, p, (1, -1))
        e, ee = vector(Tower(n, (*base.generators, d)), p, (-1, -1))
        sample = ThreeAnchorSampler(n, anchors, d, e, de, ee, rng=rng)
        counts = Counter()
        readings = {}
        # A single mask pair and chart must assign exactly ell-1 raw
        # directions to every projective point, including those at infinity.
        for ell in (5, 7):
            for (t, mi, mj), steps in sample.transforms.items():
                a = list(coeff)
                i, j = sample.chart_indices[t]
                a[i] *= sample.masks[mi]
                a[j] *= sample.masks[mj]
                projective = Counter()
                for u in range(ell):
                    for v in range(ell):
                        if u == v == 0:
                            continue
                        xyz = base_point(coeff, u, v, ell)
                        for step in steps:
                            step.apply(xyz, ell)
                        assert sum(c*x*x for c, x in zip(a, xyz)) % ell == 0
                        scale = pow(next(x for x in xyz if x), -1, ell)
                        projective[tuple(x*scale % ell for x in xyz)] += 1
                assert len(projective) == ell+1 and set(projective.values()) == {ell-1}
        for t in range(3):
            for mi in range(4):
                for mj in range(4):
                    for u in range(n):
                        for v in range(n):
                            result = sample._trial(t, mi, mj, u, v)
                            if result is None:
                                continue
                            k = result.bin
                            assert result.chart == next(i for i,s in enumerate(anchors)
                                                        if gcd(k+s,n) == 1)
                            expected = tuple(tuple(jacobi(k+s,p)*jacobi(k+w,n//p)
                                                   for w in anchors) for s in anchors)
                            assert result.signs == expected
                            readings[k] = result
                            counts[k] += 1
        assert counts == Counter({k: 16*24 for k in range(n)})
        checks += sum(counts.values())
        q = n//p
        for h in range(n):
            if gcd(h, n) != 1:
                continue
            mass = signed_mass = 0
            for k in range(n):
                reading = readings[k*pow(h, -1, n) % n]
                for b, c in product((-1, 1), repeat=2):
                    pair, weight = sample._reference_proposal(reading, h, jacobi(h,n), b, c)
                    assert pair == ReferencePair(k, (k+h) % n, b, c, d)
                    first = jacobi(k+h, p)*jacobi(k, q) + b*jacobi(k, n)
                    second = jacobi(k+2*h, p)*jacobi(k+h, q) + c*jacobi(k+h, n)
                    assert weight == (first*second)**2
                    mass += weight
                    signed_mass += b*c*weight
            assert mass == 4*(q-2)*(4*p-7)
            assert signed_mass == -16*(q-2)*(1+jacobi(-1, p))
        sample.rng = Tape([0, 0, 0, 0, 0])
        try:
            sample.draw_reference_pair(-1, max_trials=1)
        except TimeoutError:
            pass
        else:
            raise AssertionError("Reference draw failed to enforce its raw trial cap.")
        sample.stop_on_factor = True
        sample.rng = Tape([0, 0, 0, 0, 5])
        try:
            sample.draw_reference_pair(-1, max_trials=1)
        except VerifiedFactor as error:
            assert error.factor == 5
        else:
            raise AssertionError("Reference draw missed the raw proper gcd.")
        sample.stop_on_factor = False
        verify_estimator(sample, p)
        bad_e, bad_vector = vector(sample.towers[1], p, (1, 1))
        bad = ThreeAnchorSampler(n, anchors, d, bad_e, de, bad_vector, rng=rng)
        verify_estimator(bad, p)
        try:
            bounded_score_estimate(n, anchors, d, nonlinear, rng=Tape([5]), stop_on_factor=True)
        except VerifiedFactor as error:
            assert error.factor == 5
        else:
            raise AssertionError("Missing estimator factor exit.")
    n = 1009*1013
    original = ThreeAnchorSampler.generate(n, (-5, 7, 33), rng=rng)
    restored = ThreeAnchorSampler.from_record(json.loads(json.dumps(original.record())), rng=rng)
    for _ in range(100):
        args = (rng.randrange(3), rng.randrange(4), rng.randrange(4), rng.randrange(n), rng.randrange(n))
        assert original._trial(*args) == restored._trial(*args)
    try:
        ThreeAnchorSampler.generate(35, (0, 5, 6))
    except VerifiedFactor as error:
        assert error.factor == 5
    else:
        raise AssertionError("Missing factor exit.")
    print(f"PASS: 192 projective counts; {checks} accepted raw tapes at all 35 bins, both prime orientations; "
          "48 paired reference-arm normalizers and branch-product means; "
          "four exact nonlinear score expectations across good/bad setups; "
          "100 setup round-trip trials and verified factor exits.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("modulus", type=int, nargs="?")
    parser.add_argument("anchors", nargs="*", type=int)
    parser.add_argument("--save-setup", type=Path)
    parser.add_argument("--load-setup", type=Path)
    parser.add_argument("--draws", type=int, default=1)
    parser.add_argument("--reference-gap", type=int,
                        help="draw matched reference-arm labels with base anchors 0,1,2")
    parser.add_argument("--max-trials", type=int, default=1000)
    parser.add_argument("--stop-on-factor", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        return self_test()
    if args.draws < 1 or args.max_trials < 1:
        parser.error("draws and max-trials must be positive.")
    try:
        if args.load_setup:
            if args.modulus is not None or args.anchors:
                parser.error("A saved setup supplies its modulus and anchors.")
            sampler = ThreeAnchorSampler.from_record(json.loads(args.load_setup.read_text()),
                                                     stop_on_factor=args.stop_on_factor)
        else:
            if args.reference_gap is not None and not args.anchors:
                args.anchors = [0, 1, 2]
            if args.modulus is None or len(args.anchors) != 3:
                parser.error("Supply a modulus and three anchors, or --load-setup.")
            sampler = ThreeAnchorSampler.generate(args.modulus, args.anchors,
                                                 stop_on_factor=args.stop_on_factor)
        if args.reference_gap is not None and sampler.anchors != (0, 1, 2):
            parser.error("--reference-gap requires the ordered base anchors 0,1,2.")
        if args.reference_gap is not None and args.reference_gap % sampler.n == 0:
            parser.error("--reference-gap must be a unit modulo N.")
        if args.save_setup:
            args.save_setup.write_text(json.dumps(sampler.record()) + "\n")
        for _ in range(args.draws):
            if args.reference_gap is None:
                result = sampler.draw(max_trials=args.max_trials)
            else:
                result = sampler.draw_reference_pair(args.reference_gap, max_trials=args.max_trials)
            print(json.dumps(asdict(result)))
    except VerifiedFactor as error:
        print(json.dumps({"factor": error.factor, "modulus": error.modulus}))
    except TimeoutError:
        print(json.dumps({"timeout": args.max_trials}))


if __name__ == "__main__":
    main()
