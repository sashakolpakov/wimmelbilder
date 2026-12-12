"""Run one split-prime-square and one uniform-class test in all preassigned fields."""
import argparse
import hashlib
import json
import math
import random
import sys
from pathlib import Path

from sympy import isprime, sqrt_mod


def prime_sample(n, ell, disc):
    limit = math.isqrt(math.isqrt((abs(disc) - 1) // 4))
    seed = int.from_bytes(hashlib.sha256(f'prime-square-ideal-panel-v1|{n}|{ell}'.encode()).digest(), 'big')
    rng = random.Random(seed)
    probes, cuts = [], []
    for _ in range(256):
        candidate = 3 + 2*rng.randrange((limit-1)//2)
        divisor = math.gcd(n, candidate)
        if 1 < divisor < n:
            cuts.append(divisor)
        if not isprime(candidate):
            probes.append([candidate, 'composite'])
        elif disc % candidate == 0:
            probes.append([candidate, 'ramified'])
        elif pow(disc % candidate, (candidate-1)//2, candidate) != 1:
            probes.append([candidate, 'inert'])
        else:
            p = candidate
            probes.append([p, 'split'])
            roots = sorted(map(int, sqrt_mod(disc, p, all_roots=True)))
            assert len(roots) == 2
            orientation = rng.getrandbits(1)
            b = roots[orientation]
            if (b-disc) % 2:
                b -= p
            form = [p, b, (b*b-disc)//(4*p)]
            assert b*b - 4*p*form[2] == disc and 4*p**4 < abs(disc)
            return dict(limit=limit, probes=probes, direct_candidate_gcds=cuts, orientation=orientation, form=form)
    return dict(limit=limit, probes=probes, direct_candidate_gcds=cuts, orientation=None, form=None)


def marks(n, disc, initial, exponent, compose, power, square_times):
    form = tuple(initial)
    one = (1, disc % 2, ((disc % 2)-disc)//4)
    bits = 2*abs(disc).bit_length() + 8
    square = compose(form, form, disc)
    projected = square_times(form, bits, disc)
    v = power(form, exponent, disc, one)
    direct = compose(v, v, disc)
    image, terminal, height = v, one, 0
    for _ in range(bits):
        if image == one:
            break
        terminal = image
        image = compose(image, image, disc)
        height += 1
    if image != one:
        terminal, height = None, None

    def observe(key, test, final, e):
        cuts = []
        if final is not None and final != one:
            assert compose(final, final, disc) == one
            a,b,c = final
            if b == 0:
                sides = [a, c]
            elif abs(b) == a:
                sides = [a, 4*c-a]
            else:
                assert a == c
                sides = [2*a-b, 2*a+b]
            cuts = sorted({math.gcd(n, side) for side in sides} - {1, n})
        return dict(key=key, image=test, relation=test==one, height=e, terminal=final, cuts=cuts)

    return dict(form=form, E_power=v,
                direct=observe(square, direct, v if direct==one else None, int(v!=one) if direct==one else None),
                projected=observe(projected, image, terminal, height))


def run(base):
    sys.path.insert(0, str(base))
    from original_verifier import compose, power, square_times
    exponent = math.lcm(*range(1,1001))
    exponent //= exponent & -exponent
    rows = []
    for lock in json.loads((base/'primary/lock.json').read_text()):
        raw = (base/'primary'/lock['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest() == lock['sha256']
        data = json.loads(raw)
        n = data['N']
        for field in data['fields']:
            ell, disc, old = field['ell'], field['D'], field['draw']
            acquired = prime_sample(n, ell, disc)
            prime = None
            if acquired['form']:
                prime = marks(n, disc, acquired['form'], exponent, compose, power, square_times)
                assert prime['direct']['key'][0] == acquired['form'][0]**2
            uniform = marks(n, disc, old['form'], exponent, compose, power, square_times)
            pv = uniform['projected']
            assert (list(pv['key']), list(pv['image']), pv['relation'], pv['cuts']) == (old['key'], old['identity_test'], bool(old['relation']), old['factors'])
            if pv['relation']:
                assert list(pv['terminal']) == old['terminal'] and pv['height'] == old['e']
            rows.append(dict(N=n, ell=ell, D=disc, prime_acquisition=acquired, uniform_proposals=old['proposals'], prime=prime, uniform=uniform))
    assert len(rows) == 144
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spread', type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.spread.resolve()), indent=2))
