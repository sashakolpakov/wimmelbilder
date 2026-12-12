"""Coarse idempotent harmonic decoding. Public methods accept no prime factors."""
from collections import Counter
from fractions import Fraction
from math import gcd
import json
from flint import acb, arb, ctx, fmpz

ctx.prec = 320
NOISE = arb(1) / 1000


def phase(n, k):
    return acb(arb(2 * (k % n)) / n).exp_pi_i()


def midpoint(x):
    mantissa, exponent = map(int, x.mid().man_exp())
    y = Fraction(mantissa) * Fraction(2) ** exponent
    assert abs(x - x.mid()) < arb(2) ** -155
    return y


class Split(Exception):
    pass


def public_cosine(n, coeff, read, counters):
    frequency = (2 * coeff) % n
    g = gcd(frequency, n)
    if 1 < g < n:
        raise Split(g)
    if g == n:
        counters["zero_frequency"] += 1
        return arb(1)
    counters["oracle_calls"] += 1
    centered = (read(frequency) - 1 - phase(n, frequency)) / 2
    return (centered * phase(n, -coeff)).real


def recover(n, a, read):
    counters = Counter()
    estimates = []
    try:
        c0 = public_cosine(n, a, read, counters)
        assert abs(c0) < arb(55) / 100
        s0 = (1 - c0*c0).sqrt()
        lifts = 0
        previous = None
        J = (n-1).bit_length() + 1
        for j in range(J+1):
            d = 1 << j
            c = c0 if j == 0 else public_cosine(n, a*d, read, counters)
            adjacent = public_cosine(n, a*(d+1), read, counters)
            s = (c*c0 - adjacent) / s0
            angle = arb.atan2(s, c)/(2*arb.pi())
            turn = midpoint(angle) % 1
            if previous is not None:
                lifts = 2*lifts + round(2*previous - turn)
            previous = turn
            estimates.append(turn)
        z = round((lifts + previous)*n / (1 << J))
        assert 0 < z < n
        root = (pow(a, -1, n)*z) % n
        assert root*root % n == 1
        answers = [gcd(root-1, n), gcd(root+1, n)]
        assert all(1 < f < n and n % f == 0 for f in answers)
        return {"method":"decoded", "root":root, "gcds":answers}, counters, estimates
    except Split as e:
        g = e.args[0]
        assert 1 < g < n and n % g == 0
        return {"method":"nonunit", "factor":g}, counters, estimates


def physical_reader(p, q, profile):
    n = p*q
    u = p*pow(p, -1, q)
    roots = (0, 1, u, (1-u) % n)
    assert len(set(roots)) == 4
    def read(ell):
        exact = sum((phase(n, ell*r) for r in roots), acb(0))
        if profile == "fixed":
            return exact + NOISE
        if profile == "alternating":
            return exact + acb(0, NOISE if ell % 2 == 0 else -NOISE)
        return exact
    return read, (2*u-1) % n


def functional():
    p = (1 << 61)-1
    q = p-33
    q -= (q-7) % 8
    while not fmpz(q).is_prime():
        q -= 8
    assert fmpz(p).is_prime() and p%8 == q%8 == 7
    records, counts = [], Counter()
    for P, Q in [(3,5),(5,7),(7,11),(7,23),(p,q)]:
        n = P*Q
        for profile in ("exact","fixed","alternating"):
            read, ref = physical_reader(P,Q,profile)
            a = next(b for b in range(1,n) if gcd(b,n)==1 and
                     abs(public_cosine(n,b,read,Counter())) < arb(54)/100)
            for signed_a in (a,-a):
                result, c, phases = recover(n,signed_a,read)
                counts.update(c)
                counts[result["method"]+"_cases"] += 1
                expected = (signed_a*ref) % n
                orientation = 1 if 2*expected < n else -1
                target = (orientation*expected) % n
                errors = []
                for i,v in enumerate(phases):
                    t = abs((v-Fraction((target << i)%n,n)+Fraction(1,2))%1-Fraction(1,2))
                    assert t < Fraction(1,100)
                    errors.append(t)
                if result["method"]=="decoded":
                    assert result["root"] == (orientation*ref) % n
                    assert set(result["gcds"])=={P,Q}
                    result["orientation"]=orientation
                else:
                    assert result["factor"] in (P,Q)
                if n==p*q:
                    assert result["method"]=="decoded" and c["zero_frequency"]==0
                records.append(dict(n=n,a=signed_a,profile=profile,result=result,calls=c["oracle_calls"],
                                    max_phase_error_nano=round(max(errors,default=Fraction(0))*10**9)))
    read,_=physical_reader(3,11,"exact")
    c=Counter()
    assert public_cosine(33,33,read,c)==1 and c["zero_frequency"]==1 and c["oracle_calls"]==0
    nonunit, c1, _=recover(77,7,lambda _: (_ for _ in ()).throw(AssertionError()),)
    assert nonunit["factor"]==7 and c1["oracle_calls"]==0
    return {"large_primes":[p,q],"totals":dict(counts),"cases":records,"zero_frequency_guard":dict(c),
            "initial_nonunit_guard":nonunit}


def harmonic_identities():
    stats=Counter()
    for n in range(3,194,2):
        phases=[phase(n,j) for j in range(n)]
        roots=[x for x in range(n) if x*(x-1)%n==0]
        B=len(roots)
        for y,count in Counter(x*(x-1)%n for x in range(n)).items():
            if y:
                ys = y if 2*y<n else y-n
                assert count**2<=B**2*gcd(4*ys+1,n)
                stats["nonzero_fibers"]+=1
        inv4=pow(4,-1,n)
        for ell in sorted({1,2,n-1,5}):
            if gcd(ell,n)!=1:
                continue
            terms=[int(fmpz(h).jacobi(n))*phases[-inv4*(h+ell*ell*pow(h,-1,n))%n]
                   for h in range(1,n) if gcd(h,n)==1]
            S=sum(terms,acb(0))*phases[ell*pow(2,-1,n)%n]/arb(n).sqrt()
            if n%4==3:S*=acb(0,1)
            reference=sum((phases[ell*x%n] for x in roots),acb(0))
            assert abs(S-reference)<arb(2)**-270
            stats["unit_frequencies"]+=1
        stats["odd_moduli"]+=1
    return dict(stats)


if __name__=="__main__":
    print(json.dumps({"coarse":functional(),"complete":harmonic_identities()},indent=2,sort_keys=True))
