"""Test the nonconstant Fourier support of two real elliptic tensors on a decimal N."""
import json
import math
from pathlib import Path
from runpy import run_path
import sys
from time import monotonic, process_time

from flint import fmpz, fmpz_mod_poly_ctx

HERE = Path(__file__).resolve().parent
GROUP = run_path(str(HERE / "bielliptic-prescribed-bsgs.py"))
ARITIES = (2, 4, 8, 16, 24)
CLOCK = math.lcm(*range(1, 257))


def contracted(coefficient, n):
    disc = math.gcd(2*(4*coefficient**3 + 27), int(n))
    if disc != 1:
        raise GROUP["Guard"](disc)
    curve = tuple(map(fmpz, (0, coefficient, 1)))
    point = GROUP["scale"]((fmpz(0), fmpz(1)), CLOCK, curve, n)
    return curve, point


def elliptic_slots(n, family):
    modulus = fmpz(n)
    slots = []
    curve, base = contracted(1, modulus)
    point = base
    for index in range(1, max(ARITIES)+1):
        if family == "curve_power":
            if index > 1:
                point = GROUP["add"](point, base, curve, modulus)
            a = 1
        else:
            a = index
            if index > 1:
                curve, point = contracted(a, modulus)
        if point is None:
            return slots, index
        x, y = map(int, point)
        assert (y*y-x*x*x-a*x-1) % n == 0
        slots.append(x)
    return slots, None


def signed_sums(start, coefficients, n):
    sums = [start]
    for c in coefficients:
        sums = [(v+c)%n for v in sums] + [(v-c)%n for v in sums]
    return sums


def spectral_screen(n, slots):
    length = len(slots)
    mid = length//2
    # Global negation gives the same gcd, so fix the first sign to +.
    left = signed_sums(slots[0], slots[1:mid], n)
    right = signed_sums(0, slots[mid:], n)
    ring = fmpz_mod_poly_ctx(n)
    poly = GROUP["product"]([ring([v, 1]) for v in left])
    values = poly.multipoint_evaluate(right)
    prod = fmpz(1)
    mod = fmpz(n)
    for x in values:
        prod = (prod*int(x)) % mod
    g = math.gcd(n, int(prod))
    hits = []
    zero_count = 0
    if g > 1:
        for j,z in enumerate(values):
            if math.gcd(int(z), n) == 1:
                continue
            for i,v in enumerate(left):
                h = (v+right[j])%n
                factor = math.gcd(h, n)
                if factor == n:
                    zero_count += 1
                elif factor > 1:
                    assert n%factor == 0
                    hits.append(dict(left_index=i, right_index=j, frequency=str(h),
                                     factor=str(factor), cofactor=str(n//factor)))
    assert (len(left)*len(right)) == (1<<(length-1))
    return dict(arity=length, folded_sign_choices=len(left)*len(right),
                product_residue=str(prod), product_gcd=str(g), dc_choices=zero_count,
                proper_frequency_witnesses=hits)


def solve(n):
    if n < 3 or n%2 == 0:
        raise ValueError("expected odd hard-control decimal")
    started, cpu = monotonic(), process_time()
    out = dict(n=str(n), stage1=256, families={})
    factors = set()
    for name in ("curve_power","external_product"):
        try:
            slots, missing = elliptic_slots(n,name)
        except GROUP["Guard"] as exc:
            g=math.gcd(int(exc.args[0]),n)
            assert g>1
            if g<n:
                factors.add(g)
            out["families"][name]=dict(setup_gcd=str(g))
            continue
        row = dict(slots=list(map(str,slots)), first_identity=missing, screens=[])
        if name == "curve_power" and slots:
            # On the exact diagonal all frequencies are integer multiples of the first.
            row["diagonal_gcds"] = [str(math.gcd(k*slots[0],n)) for k in range(1,max(ARITIES)+1)]
            factors.update(int(v) for v in row["diagonal_gcds"] if 1<int(v)<n)
        for k in ARITIES:
            if k>len(slots):
                break
            check=spectral_screen(n, slots[:k])
            row["screens"].append(check)
            factors.update(int(hit["factor"]) for hit in check["proper_frequency_witnesses"])
        out["families"][name]=row
    out["proper_divisors"]=[str(g) for g in sorted(factors)]
    out.update(wall_seconds=monotonic()-started, cpu_seconds=process_time()-cpu)
    return out


if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(solve(int(line)),separators=(",",":")), flush=True)
