"""Exact signed-order product on a unit geometric progression, using convolution."""

import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time

from flint import fmpz_mod_poly_ctx


HERE = Path(__file__).resolve().parent
INPUT_SHA = "a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489"
RESIDUES = (1, 7, 11, 13, 17, 19, 23, 29)


def scale_roots(poly, scale, ring, n):
    """Monic polynomial with each root multiplied by the unit scale."""
    coefficients = [int(c) for c in poly.coeffs()]
    power = 1
    for j in range(len(coefficients) - 1, -1, -1):
        coefficients[j] = coefficients[j] * power % n
        power = power * scale % n
    return ring(coefficients)


def signed_wheel(n, x, babies):
    if babies < 8 or babies & (babies - 1):
        raise ValueError("baby count must be a power of two at least 8")
    s = babies // 8
    ring = fmpz_mod_poly_ctx(n)
    poly = ring([-1, 1])
    ratio = pow(x, 30, n)
    length = 1
    while length < 2 * s:
        poly = poly * scale_roots(poly, ratio, ring, n)
        ratio = ratio * ratio % n
        length *= 2
    bands = [scale_roots(poly, pow(x, r - 30 * s, n), ring, n) for r in RESIDUES]
    while len(bands) > 1:
        bands = [bands[i] * bands[i + 1] for i in range(0, len(bands), 2)]
    return [int(c) for c in bands[0].coeffs()]


def triangle_powers(q, count, n):
    power = step = 1
    for _ in range(count):
        yield power
        power = power * step % n
        step = step * q % n


class GeometricEvaluation:
    def __init__(self, coefficients, q, count, n):
        self.ring = fmpz_mod_poly_ctx(n)
        self.q = q
        self.n = n
        self.count = count
        self.degree = len(coefficients) - 1
        inverse = pow(q, -1, n)
        inv_chirp = list(triangle_powers(inverse, max(len(coefficients), count), n))
        self.weighted = [c * inv_chirp[j] % n for j, c in enumerate(coefficients)]
        self.kernel = self.ring(list(triangle_powers(q, self.degree + count, n)))
        self.undo = inv_chirp[:count]

    def block(self, start):
        power = pow(self.q, start, self.n)
        step = 1
        if start:
            weighted = []
            for c in self.weighted:
                weighted.append(c * step % self.n)
                step = step * power % self.n
        else:
            weighted = self.weighted
        convolution = self.ring(weighted[::-1]) * self.kernel
        return [int(convolution[self.degree + i]) * w % self.n
                for i, w in enumerate(self.undo)]


def check(n, x, babies, count, batch, emit):
    setup = gcd(x, n)
    if setup != 1:
        raise ValueError(f"base is not a unit; gcd={setup}")
    if gcd(x - 1, n) != 1:
        raise ValueError("identity setup must be handled separately")
    if batch < 1 or count < 1 or count % batch:
        raise ValueError("use a positive batch size dividing the giant count")
    stride = 60 * (babies // 8)
    q = pow(x, stride, n)
    cpu, wall = process_time(), monotonic()
    coefficients = signed_wheel(n, x, babies)
    evaluator = GeometricEvaluation(coefficients, q, batch, n)
    total = 1
    for start in range(0, count, batch):
        values = evaluator.block(start)
        product = 1
        for value in values:
            product = product * value % n
        last = start + batch
        sum_indices = batch * (start + last - 1) // 2
        product = product * pow(q, -babies * sum_indices, n) % n
        total = total * product % n
        common = gcd(product, n)
        emit(dict(giants_done=last, batch_gcd=str(common), cpu_s=round(process_time()-cpu, 4)))
        if common != 1:
            for i, value in enumerate(values, start):
                part = gcd(value, n)
                if part == 1:
                    continue
                if part < n:
                    return dict(divisor=str(part), cofactor=str(n//part), giant_index=i,
                                cpu_s=round(process_time()-cpu, 4))
                center = i * stride
                for u in range(1, stride // 2):
                    if gcd(u, 30) != 1:
                        continue
                    for multiple in (center + u, abs(center - u)):
                        factor = gcd(n, pow(x, multiple, n) - 1)
                        if 1 < factor < n:
                            return dict(divisor=str(factor), cofactor=str(n//factor), multiple=multiple,
                                        cpu_s=round(process_time()-cpu, 4))
    return dict(product_hex=hex(total), product_gcd=str(gcd(total, n)),
                signed_interval_end=stride*count-stride//2, cpu_s=round(process_time()-cpu, 4),
                wall_s=round(monotonic()-wall, 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=range(28))
    parser.add_argument("--babies", type=int, required=True)
    parser.add_argument("--giants", type=int, required=True)
    parser.add_argument("--batch", type=int, required=True)
    parser.add_argument("--smooth", type=int, required=True)
    args = parser.parse_args()
    path = HERE / "user-rsa-28-decimals.tsv"
    assert sha256(path.read_bytes()).hexdigest() == INPUT_SHA
    idx, digits = path.read_text().splitlines()[args.index].split()
    assert int(idx) == args.index
    n = int(digits)
    begin = process_time()
    lcm_prefix = run_path(str(HERE / "segmented-rsa-order-search.py"))["lcm_prefix"]
    E = (n-1)*lcm_prefix(args.smooth)*30**n.bit_length()
    x = pow(3, E, n)
    def emit(row):
        print(json.dumps(dict(index=args.index, **row)), flush=True)
    emit(dict(n_sha256=sha256(digits.encode()).hexdigest(), smooth=args.smooth,
              babies=args.babies, giants=args.giants, batch=args.batch))
    for value in (3, x-1):
        g = gcd(value, n)
        if g != 1:
            emit(dict(setup_gcd=str(g), proper=g<n))
            return
    result = check(n, x, args.babies, args.giants, args.batch, emit)
    result["end_to_end_cpu_s"] = round(process_time()-begin, 4)
    emit(result)


if __name__ == "__main__":
    main()
