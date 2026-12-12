"""Complete-period soft and hard Jacobi weights. Uses no integer factorization."""
from fractions import Fraction
from math import gcd, isqrt, lcm
from random import SystemRandom


def odd_part(n):
    return n // (n & -n)


def jacobi(a, n):
    if n <= 0 or n % 2 == 0:
        raise ValueError('the denominator must be odd and positive')
    sign = 1
    while n != 1:
        a %= n
        if a == 0:
            return 0
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n, a
    return sign


def coprime_base(values):
    parts = set(values) - {1}
    while True:
        values = sorted(parts)
        pair = next(((a, b, gcd(a, b)) for i, a in enumerate(values)
                     for b in values[:i] if gcd(a, b) > 1), None)
        if pair is None:
            return values
        a, b, d = pair
        parts.difference_update((a, b))
        parts.update({a // d, b // d, d} - {1})


def exponent(n, b):
    e = 0
    while n % b == 0:
        e += 1
        n //= b
    return e


def sign_bits(r):
    return int(r % 4 == 3) + 2 * int(r % 8 in (3, 5))


def linear_system(equations):
    pivots = {}
    for mask, rhs in equations:
        while mask:
            i = mask.bit_length() - 1
            if i not in pivots:
                pivots[i] = mask, rhs
                break
            previous, bit = pivots[i]
            mask ^= previous
            rhs ^= bit
        else:
            if rhs:
                return None
    return pivots


def binary_solution(pivots, variables, rng):
    bits = rng.randrange(1 << variables)
    for i, (mask, rhs) in sorted(pivots.items()):
        if (mask & bits).bit_count() % 2 != rhs:
            bits ^= 1 << i
    return bits


class Coset:
    """Odd canonical residues a+stride*k in one common period."""
    def __init__(self, rows, a=1, stride=1):
        self.rows = tuple(rows)
        if any(h <= 0 for h in self.rows):
            raise ValueError('rows must be positive')
        odds = [odd_part(h) for h in self.rows]
        self.period = 8 * lcm(1, *odds)
        g = gcd(stride, self.period)
        odd_g = odd_part(g)
        self.a, self.g = a, g
        allowed8 = [r for r in (1, 3, 5, 7) if (r-a) % (g // odd_g) == 0]
        self.empty = not allowed8
        if self.empty:
            return
        bits8 = [sign_bits(r) for r in allowed8]
        self.origin8 = bits8[0]
        self.vectors8 = []
        span = {0}
        for bit in bits8:
            diff = bit ^ self.origin8
            if diff not in span:
                self.vectors8.append(diff)
                span.update({x ^ diff for x in span})
        self.variables = len(self.vectors8)
        self.blocks = []
        # Each entry is a coprime base, its full power, fixed congruence,
        # and its optional free Jacobi-sign bit position.
        for b in coprime_base(odds + [odd_g]):
            mod = b ** max(exponent(o, b) for o in odds)
            fixed = b ** exponent(odd_g, b)
            index = None
            if fixed == 1 and isqrt(b)**2 != b:
                index = self.variables
                self.variables += 1
            self.blocks.append((b, mod, fixed, index))
        self.equations = []
        self.supports = []
        for h, o in zip(self.rows, odds):
            recip = ((o-1)//2 % 2) | (((h//o).bit_length()-1) % 2 << 1)
            rhs = (recip & self.origin8).bit_count() % 2
            mask = sum(((recip & v).bit_count() % 2) << i for i, v in enumerate(self.vectors8))
            support = set()
            for j, (b, mod, fixed, index) in enumerate(self.blocks):
                e = exponent(o, b)
                if e:
                    support.add(j)
                if e % 2 and fixed > 1 and gcd(a, b) == 1:
                    rhs ^= int(jacobi(a,b) == -1)
                elif e % 2 and index is not None:
                    mask ^= 1 << index
            self.equations.append((mask, rhs))
            self.supports.append(support)
        self.forced = {j for j,(b,mod,fixed,index) in enumerate(self.blocks)
                       if fixed > 1 and gcd(a,b)>1}

    def profile(self, negative, flags):
        active = [i for i,support in enumerate(self.supports) if support.isdisjoint(flags)]
        pivots = linear_system((self.equations[i][0], self.equations[i][1] ^ ((negative >> i) & 1))
                               for i in active)
        return active, pivots

    def flag_trial(self, negative, null0, rng):
        flags = set(self.forced)
        residues = {}
        for j,(b,mod,fixed,index) in enumerate(self.blocks):
            if fixed == 1:
                z = rng.randrange(mod)
                if gcd(z,b)>1:
                    flags.add(j)
                    residues[j] = z
        active, pivots = self.profile(negative, flags)
        assert pivots is not None
        lost = null0 - (len(active)-len(pivots))
        return rng.randrange(1 << lost) == 0, residues, pivots

    def estimate_mass(self, epsilon, delta, negative=0, soft=True, rng=None):
        """Return a relative estimate and its precomputed Bernoulli trial count."""
        eps = Fraction(str(epsilon))
        failure = Fraction(str(delta))
        if not 0 < eps <= 1 or not 0 < failure < 1:
            raise ValueError('require epsilon in (0,1] and delta in (0,1)')
        if self.empty:
            raise ValueError('empty odd progression')
        if not 0 <= negative < 1 << len(self.rows):
            raise ValueError('sign mask out of range')
        rng = SystemRandom() if rng is None else rng
        initial, pivots = self.profile(negative, self.forced)
        if not soft and (len(initial) != len(self.rows) or pivots is None):
            return Fraction(0), 0
        if pivots is None:
            raise ValueError('incompatible all-free-unit system')
        null0 = len(initial) - len(pivots)
        denominator = 1 << (len(self.rows) - null0 if soft else len(pivots))
        if soft and null0 == 0:
            return Fraction(1,denominator), 0
        q = 2 / failure
        bits = max(0, q.numerator.bit_length()-q.denominator.bit_length())
        bits += (q.denominator << bits) < q.numerator
        # ln(2/delta) <= ceil(log2(2/delta)). The unit lower bound is
        # at least 1/(1+bit_length(M)). Both bounds are rational here.
        requirement = 3 * (1+self.period.bit_length()) * bits / eps**2
        n = (requirement.numerator+requirement.denominator-1)//requirement.denominator
        if soft:
            good = sum(self.flag_trial(negative,null0,rng)[0] for _ in range(n))
        else:
            good = sum(all(gcd(rng.randrange(mod),b)==1 for b,mod,fixed,index in self.blocks
                           if fixed == 1) for _ in range(n))
        return Fraction(good,n*denominator), n

    def sample(self, negative=0, soft=True, rng=None):
        """Sample exactly, or report provably empty hard/odd support.

        Soft expected polynomial time assumes the initially active equations
        are consistent. Incompatible initial signs require a separate oracle.
        """
        if self.empty:
            raise ValueError('empty odd progression')
        if negative < 0 or negative >= 1 << len(self.rows):
            raise ValueError('sign mask out of range')
        if rng is None:
            rng = SystemRandom()
        initial, pivot0 = self.profile(negative, self.forced)
        if not soft and len(initial) != len(self.rows):
            raise ValueError('empty hard signs')
        if pivot0 is None:
            if soft:
                raise ValueError('incompatible all-free-unit system')
            raise ValueError('empty hard signs')
        null0 = len(initial) - len(pivot0)
        residues = {}
        pivots = pivot0
        if soft:
            while True:
                accepted, residues, pivots = self.flag_trial(negative,null0,rng)
                if accepted:
                    break
        bits = binary_solution(pivots,self.variables,rng)
        bit8 = self.origin8
        for i, v in enumerate(self.vectors8):
            if bits >> i & 1:
                bit8 ^= v
        x = next(r for r in (1,3,5,7) if sign_bits(r)==bit8)
        current_mod = 8
        for j,(b,mod,fixed,index) in enumerate(self.blocks):
            if fixed > 1:
                z = self.a % fixed + fixed*rng.randrange(mod//fixed)
            elif j in residues:
                z = residues[j]
            else:
                while True:
                    z = rng.randrange(mod)
                    if gcd(z,b)==1 and (index is None or (jacobi(z,b)==-1) == ((bits>>index)&1)):
                        break
            x += current_mod * (((z-x)*pow(current_mod,-1,mod)) % mod)
            current_mod *= mod
        assert current_mod == self.period
        return x
