"""Same-noise soft bits at different addresses. Requires python-flint."""
from fractions import Fraction
from math import gcd, isqrt
from random import SystemRandom
from flint import acb, arb, ctx, fmpq, fmpz


def fresh_prime(n, rng):
    base = n**3
    tries = 0
    while True:
        candidate = rng.randrange(base, 2*base+1)
        tries += 1
        if fmpz(candidate).is_prime():
            return candidate, tries


def circle(numerator, modulus):
    sine, cosine = arb.sin_cos_pi_fmpq(fmpq(2*(numerator % modulus), modulus))
    return acb(cosine, sine)


def compile_paths(C, carriers, report):
    """carriers(path) is precommitted; report(C,path) gives (address, sine?)."""
    paths = []
    def expand(path, terms):
        # Path coefficients are Gaussian dyadics with denominator 4**depth.
        # Keep merged coefficients exact before retaining them for later CDF refinements.
        ctx.prec = max(ctx.prec, 2 * (len(path) + 1) + 8)
        a = carriers(path)
        if a is None:
            paths.append((path, terms))
            return
        r, sine = report(C, path)
        for bit in (0, 1):
            scale = (acb(0,-1) if sine else acb(1)) * (1 if bit else -1) / 4
            new = {}
            for (A,B), c in terms.items():
                for key, multiplier in [((A,B), acb(1)/2),
                                        ((A+a,(B+a*r)%C), scale),
                                        ((A-a,(B-a*r)%C), scale.conjugate())]:
                    new[key] = new.get(key,acb(0)) + c * multiplier
            expand(path+(bit,), new)
    expand((), {(0,0):acb(1)})
    return paths


def split_modes(n, C, paths, D):
    inv = pow(n,-1,C)
    units = set()
    protected = set()
    for _, terms in paths:
        for A,B in terms:
            g = gcd(n,A)
            if g == 1:
                if abs(A)>n**5:
                    raise ValueError("unit carrier out of registered range")
                units.add(A)
            elif g != n:
                raise ValueError(f"intermediate gcd {g} is already a proper factor")
            else:
                gap = abs(2*A - n*C*round(Fraction(2*A,n*C)))
                v = (B*inv)%C
                half_gap = abs(2*v-C*round(Fraction(2*v,C)))
                if gap > D*C or n*half_gap > 2*D*C:
                    raise ValueError("unprotected nonunit character")
                protected.add((A,B))
    return sorted(units), len(protected)


def distribution(P, C, paths):
    inverse = pow(P, -1, C)
    s = (P-1)//2
    triangular = {}
    rotations = {}
    def get_moment(A,B):
        if A not in triangular:
            step = -2*A*inverse % C
            if step:
                den = 1 - circle(step,C)
                first = (1-circle((s-1)*step,C))/((s-1)*den)
                second = (1-circle(s*step,C))/(s*den)
                triangular[A] = first * second.conjugate()
            else:
                triangular[A] = acb(1)
        if B not in rotations:
            rotations[B] = circle(B*inverse,C)
        return triangular[A]*rotations[B]
    probs = []
    for _, terms in paths:
        probs.append(sum((c*get_moment(A,B) for (A,B),c in terms.items()),acb(0)).real)
    return probs


class Ticket:
    def __init__(self, rng, width):
        self.rng = rng
        self.bits = width
        self.k = rng.getrandbits(width)
    def interval(self):
        return (arb(fmpq(self.k,1<<self.bits)), arb(fmpq(self.k+1,1<<self.bits)))
    def refine(self):
        self.k = 2*self.k+self.rng.getrandbits(1)
        self.bits += 1


def locate(probabilities, ticket, guard):
    lo, hi = ticket.interval()
    total = arb(0)
    for j, mass in enumerate(probabilities[:-1]):
        total += mass
        if hi < total-guard:
            return j
        if not lo > total+guard:
            return None
    return len(probabilities)-1


def true_index(p, C, paths, ticket):
    while True:
        ctx.prec = max(ctx.prec, 2*C.bit_length()+ticket.bits+80)
        index = locate(distribution(p,C,paths),ticket,arb(0))
        if index is not None:
            return index
        ticket.refine()


def draw(n, carriers, report, D=1, rng=None):
    """Uniform prime pad and exact transcript. Inputs satisfy the manuscript's promises."""
    rng = SystemRandom() if rng is None else rng
    C, proposals = fresh_prime(n,rng)
    ctx.prec = 4*C.bit_length()+200
    paths = compile_paths(C,carriers,report)
    units, protected = split_modes(n,C,paths,D)
    counts = dict(proposals=proposals, unit_sums=len(units), protected_terms=protected,
                  divisions=0,gcds=0)
    ticket = Ticket(rng, 2*n.bit_length()+len(paths).bit_length()+22)
    reference = distribution(n,C,paths)
    last = 1
    def scan(stop):
        nonlocal last
        for k in range(last+1,stop+1):
            counts['divisions'] += 1
            if n % k == 0:
                last = k
                return k
        last = max(last,stop)
        return None
    def finish(p,branch,H):
        index = true_index(p,C,paths,ticket)
        return C, paths[index][0], dict(counts, branch=branch, height=H)
    H = 1
    while True:
        p = scan(min(max(2*D,2*H),isqrt(n)))
        if p is not None:
            return finish(p,"trial",H)
        failed = False
        for A in units:
            first = -((H*C-2*A)//C)
            final = (2*A+H*C)//C
            for z in range(first,final+1):
                counts['gcds'] += 1
                if gcd(n,C*z-2*A) > 1:
                    failed = True
                    break
            if failed:
                break
        if failed:
            p = scan(isqrt(n))
            if p is None:
                raise ValueError("input must be composite")
            return finish(p,"gcd_repair",H)
        cut_error = arb(fmpq(100*(D+1)*len(paths),H))
        index = locate(reference,ticket,cut_error)
        if index is not None:
            return C, paths[index][0], dict(counts, branch="public", height=H)
        H *= 2
