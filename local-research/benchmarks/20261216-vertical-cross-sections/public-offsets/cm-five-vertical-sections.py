"""End-to-end, modulus-only vertical five-kernel sections. Run with a decimal modulus."""
import argparse
import json
from math import gcd, lcm
from time import process_time

from flint import fmpz_mod_poly_ctx


def search(n):
    begin = process_time()
    if n < 3 or n % 2 == 0:
        raise ValueError("an odd composite modulus is required")
    ctx = fmpz_mod_poly_ctx(n)
    x = ctx.gen()
    clock = lcm(*range(1, 257))
    extension_clock = n**4 - 1
    hits = []
    counts = {}
    traces = {}

    def check(stage, value, **address):
        counts[stage] = counts.get(stage, 0) + 1
        factor = gcd(n, value)
        if 1 < factor < n:
            assert n % factor == 0
            hits.append(dict(stage=stage, factor=str(factor), **address))
        return factor

    for scale in (1, 3):
        modulus = x**4 - 20*scale*x**2 - 80*scale**2
        by_clock = {"smooth": {}, "lifted": {}}
        for center in range(1, 9):
            denominator = center**4 - 20*scale*center**2 - 80*scale**2
            if check("setup", denominator, scale=scale, center=center) != 1:
                continue
            unit = ((center+x)**2 * (center**2+x**2-20*scale) *
                    pow(denominator, -1, n)) % modulus
            first = pow(unit, clock, modulus)
            second = pow(first, extension_clock, modulus)
            for name, power in (("smooth", first), ("lifted", second)):
                even = (2*int(power[0])+20*scale*int(power[2])) % n
                odd = (12*scale*int(power[2])) % n
                by_clock[name][center] = (even, odd)
        for name, entries in by_clock.items():
            for center, (a, b) in entries.items():
                for target in (-2, 2):
                    check("one_trace", (a-target)**2-5*b*b, scale=scale,
                          clock=name, center=center, target=target)
            for first_center, (a, b) in entries.items():
                for second_center, (c, d) in entries.items():
                    if first_center <= second_center:
                        check("two_traces", (a-c)**2-5*(b+d)**2, scale=scale,
                              clock=name, first=first_center, second=second_center)
        traces[str(scale)] = by_clock
    return dict(n=str(n), hits=hits, comparisons=counts, traces=traces,
                cpu_seconds=process_time()-begin)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    args = parser.parse_args()
    print(json.dumps(search(args.n), separators=(",", ":")))
